library(optparse)
# Create an option parser
option_parser <- OptionParser(usage = "Usage: %prog --arg1 <value1> --arg2 <value2>")

# Define the options
option_parser <- add_option(option_parser, "--analysis_dir", type = "character", default = NULL,
                            help = "Current workding dir")
option_parser <- add_option(option_parser, "--species", type = "character", default = NULL,
                            help = "species")
option_parser <- add_option(option_parser, "--npcs", type = "integer", default = 30,
                            help = "Number of pcs")
option_parser <- add_option(option_parser, "--threads", type = "integer", default = 8,
                            help = "Number of threads")
option_parser <- add_option(option_parser, "--res", type = "numeric", default = 0.8,
                            help = "Selection of resolution for UMAP")
option_parser <- add_option(option_parser, "--kanchor", type = "integer", default = 5,
                            help = "GEX kanchor used for FindIntegrationAnchors")
option_parser <- add_option(option_parser, "--kfilter", type = "integer", default = 200,
                            help = "GEX kfilter used for FindIntegrationAnchors")
option_parser <- add_option(option_parser, "--kweight", type = "integer", default = 100,
                            help = "GEX kweight used for IntegrateEmbeddings")
opt <- parse_args(option_parser)



working_dir = opt$analysis_dir
species= opt$species
npcs_val = opt$npcs
threads = opt$threads
resolution = opt$res
kanchor = opt$kanchor
kfilter = opt$kfilter
kweight = opt$kweight
#working_dir = "/data/CCRCCDI/analysis/ccrccdi4/Analysis_filtGEXATAC"
#input_path = "/data/CCRCCDI/analysis/ccrccdi4/02_PrimaryAnalysisOutput"
#species= "hg38"
#npcs_val = 50

cat(working_dir,"\n",species,"\n",npcs_val,"\n",threads,"\n")
cat(species,npcs_val,"\n"," kanchor:",kanchor," kfilter:",kfilter," kweight:",kweight,"----\n")
cat(working_dir,"----\n")
setwd(working_dir)
source('scripts/R/main/load_packages.R')
library(gridExtra)
library(cowplot)
library(Orthology.eg.db)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(scuttle)
plan('multicore', workers=threads)
options(future.globals.maxSize=100 * 1000 * 1024^2)
options(future.rng.onMisuse="ignore")

output_path = paste0(working_dir,"/result_wSoupX")
plot_path = paste0(output_path,"/qc_result_plot")
integration_path = paste0(output_path,"/integration")
integration_plot_path = paste0(output_path,"/integration_plot")
sampleSheet = "assets/input_manifest_cellranger.csv"
sampleInfo = read.csv(paste0(working_dir,"/",sampleSheet))
samplelist = as.list(sampleInfo$uniqueID)
names(samplelist) = samplelist

#object.list <- readRDS("/data/CCRCCDI/analysis/ccrccdi4/03_Secondary_analysis/Multiome_analysis_Rproject/New_code2/result_sodo/3.object_list_filtGEXATAC_consnsus.rds")
object.list <- readRDS(paste0(output_path,"/seurat/3.object_list_filtGEXATAC_consnsus.rds"))

noise <- c('percent.mt', 'percent.rb', 'nFeature_RNA', 'nCount_RNA', 'doublet_scores', 'G2M.Score', 'S.Score')

convertHumanGeneList <- function(gns){
  egs <- mapIds(org.Hs.eg.db, gns, "ENTREZID","SYMBOL")
  mapped <- AnnotationDbi::select(Orthology.eg.db, egs, "Mus.musculus","Homo.sapiens")
  mapped$MUS <- mapIds(org.Mm.eg.db, as.character(mapped$Mus.musculus), "SYMBOL", "ENTREZID")
  return(as.character(unlist(mapped$MUS )))
}

if(species=="hg38" || species == "hg19"){
  print("--proccesing human data")
  s.genes <- cc.genes$s.genes
  g2m.genes <- cc.genes$g2m.genes
} else if(species=="mm10"){
  print("--proccesing mouse data")
  s.genes <- convertHumanGeneList(cc.genes$s.genes)
  g2m.genes <- convertHumanGeneList(cc.genes$g2m.genes)
}

s.genes
g2m.genes

object.list <- sapply(object.list, function(object) {
  DefaultAssay(object) <- 'RNA'
  genes <- rownames(object)
  
  object %>% 
    NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000, assay = "RNA") %>%
    CleanVarGenes(nHVG=5000)  %>% 
    ScaleData(features=genes,verbose=FALSE) %>%
    CellCycleScoring(s.features = s.genes, g2m.features = g2m.genes,  set.ident = TRUE) %>%
    SCTransform(vars.to.regress=noise)
  
}, simplify=FALSE)

object.list <- lapply(object.list, function(object) {
  DefaultAssay(object) = "RNA"
  return(object)
})


for (s in samplelist){
  object_now = object.list[[s]]
  object.list[[s]]$Sample = sampleInfo$uniqueID[sampleInfo$uniqueID==s]
  obj_name = paste0(s,"_filtGEXATAC_preprocess_addcellcycle.rds")
  file_name = paste0(output_path,"/seurat/preprocessed/",obj_name)
  saveRDS(object_now, file_name)
}

saveRDS(object.list, paste0(output_path,"/seurat/4.object_list_filtGEXATAC_preprocess_addcellcycle.rds"))

#object.list = readRDS(paste0(output_path,"/seurat/4.object_list_filtGEXATAC_preprocess_addcellcycle.rds"))
features <- object.list %>% SelectIntegrationFeatures(nfeatures=2000)
writeLines(features, paste0(plot_path,"/selected_variable_features_2000_for_integration.txt"))

object.list <- sapply(object.list, function(object) {
  DefaultAssay(object) <- 'RNA'
  object %>% 
    ScaleData(features=features, vars.to.regress=noise, verbose=FALSE) %>%
    RunPCA(features=features, verbose=FALSE)
})


RUN_SINGLEr <- function(obj, refFile, fineORmain) {
       obj <- DietSeurat(obj, graphs = "umap")
       sce <- as.SingleCellExperiment(obj, assay = "SCT")
       ref <- refFile
       s <- SingleR(test = sce, ref = ref, labels = ref[[fineORmain]])
        return(s$pruned.labels)
}

resolution_list = c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1)
object.list_final = list()

for (s in samplelist){
  object_now = object.list[[s]]
  so = object_now
  so <- FindNeighbors(so, dims = 1:npcs_val)
  for (res in resolution_list){
    so <- FindClusters(so,resolution = res, algorithm = 3,cluster.name=paste0("sample_rna_clusters_res",res))
  }
  so <- FindClusters(so,resolution = 0.8, algorithm = 3,cluster.name="sample_rna_clusters_res0.8")
  so <- RunUMAP(so, dims = 1:npcs_val, n.components = 3)
  Idents(so) <- 'sample_rna_clusters_res0.8'
  if (species == "hg38" || species == "hg19") {
      so$HPCA_main <- RUN_SINGLEr(so, celldex::HumanPrimaryCellAtlasData(), "label.main")
      so$HPCA <- RUN_SINGLEr(so, celldex::HumanPrimaryCellAtlasData(), "label.fine")
      so$BP_encode_main <- RUN_SINGLEr(so, celldex::BlueprintEncodeData(), "label.main")
      so$BP_encode <- RUN_SINGLEr(so, celldex::BlueprintEncodeData(), "label.fine")
      so$monaco_main <- RUN_SINGLEr(so, celldex::MonacoImmuneData(), "label.main")
      so$monaco <- RUN_SINGLEr(so, celldex::MonacoImmuneData(), "label.fine")
      so$immu_cell_exp_main <- RUN_SINGLEr(so, celldex::DatabaseImmuneCellExpressionData(),"label.main")
      so$immu_cell_exp <- RUN_SINGLEr(so, celldex::DatabaseImmuneCellExpressionData(),"label.fine")
      so$annot <- so$HPCA_main
  } else if (species == "mm10") {
      so$immgen_main <- RUN_SINGLEr(so, celldex::ImmGenData(), "label.main")
      so$immgen <- RUN_SINGLEr(so, celldex::ImmGenData(), "label.fine")
      so$mouseRNAseq_main <- RUN_SINGLEr(so, celldex::MouseRNAseqData(), "label.main")
      so$mouseRNAseq <- RUN_SINGLEr(so, celldex::MouseRNAseqData(), "label.fine")
      so$annot <- so$immgen_main
  }

  object.list_final[[s]] <- so

  obj_name = paste0(s,"_filtGEXATAC_preprocess_PCA.rds")
  file_name = paste0(output_path,"/seurat/preprocessed/",obj_name)
  saveRDS(object_now, file_name)
}

saveRDS(object.list_final, paste0(output_path,"/seurat/4.object_list_filtGEXATAC_preprocess_PCA.rds"))
#anchors <- object.list %>% FindIntegrationAnchors(anchor.features=features, reduction='rpca', k.anchor=7, scale=FALSE, dims=1:50)

anchors <- object.list %>% FindIntegrationAnchors(anchor.features=features, reduction='rpca', k.anchor=kanchor, scale=FALSE, dims=1:npcs_val)
object <- IntegrateData(anchorset=anchors, new.assay.name='integratedrna', k.weight=kweight, dims=1:npcs_val)
saveRDS(object, paste0(integration_path,"/5.integrated_SeuratObj_RPCA.rds"))

