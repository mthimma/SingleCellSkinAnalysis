# Setup -------------------------------------------------------------------

pacman::p_load(tidyverse, janitor, patchwork, Seurat, UCell)
setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())

# Download data, rename and organize into folders -------------------------

# Data download from https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE162054&format=file

fns <- list.files("data/GSE162054/rawdata/", full.names = TRUE, pattern = ".gz")

for(fn in fns){
  
  new.fn <- sapply( strsplit(fn, split = "_"), function(x) paste0("data/GSE162054/rawdata/", x[2], "/", x[3]) )  
  
  dir.create( dirname(new.fn), recursive = TRUE, showWarnings = FALSE )
  
  file.rename(fn, new.fn)
  
}
rm(fn, fns)

# Read in -----------------------------------------------------------------
#dirs <- list.files("data/GSE162054/rawdata/", full.names = TRUE)
#names(dirs) <- basename(dirs)
dirs = c(
  GSM4932358 = "data/GSE162054/rawdata/AD20",
  GSM4932359 = "data/GSE162054/rawdata/AD21",
  GSM4932360 = "data/GSE162054/rawdata/AD24",
  GSM4932361 = "data/GSE162054/rawdata/AD25"
)

counts <- Read10X(dirs, strip.suffix = TRUE)
dim(counts)  # 33538  3598

raw <- CreateSeuratObject(counts       = counts,
                          min.cells    = 3,
                          min.features = 200)

raw         ## 18403 features across 2637 samples within 1 assay 
rm(counts, dirs)

## Add in meta data ----
md <- readxl::read_excel("./sample_metadata.xlsx",sheet = "sample level") |>
  clean_names() |> 
  dplyr::rename(orig.ident = geo_accession) |> 
  select(-order, -notes)

setdiff( raw$orig.ident, md$orig.ident )

raw@meta.data <- raw@meta.data |> 
  rownames_to_column("barcode") |> 
  left_join(md) |> 
  column_to_rownames("barcode") 

table(raw$orig.ident)

table(raw$study_patient)

# Rindler_AD20 Rindler_AD21 Rindler_AD24 Rindler_AD25 
# 900          594          601          542 

table(raw$patient_status)
#AD spontaneously healed 
#2637 

## Add in mitochondrial read ----
grep("^MT-", rownames(raw), value = TRUE)  # mitochondrial genes

raw <- PercentageFeatureSet(raw,
                            pattern  = "^Mt-|^mt-|^MT-",
                            col.name = "percent.mt")
#save raw study data
#saveRDS(raw, file = "data/Rindler_2021_seuratobj.rds", compress = T)

png("./results/Rindler_2021/GSE162054_ViolinPlotFeatures.png", width=480*2, height = 480*2 )
VlnPlot(raw,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size  = 0, ncol     = 1) &
  labs(x = NULL)
dev.off()

# Standard pipeline -------------------------------------------------------
norm <- raw %>%
  NormalizeData(verbose = FALSE) %>%
  FindVariableFeatures(verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(verbose = FALSE) |> 
  FindNeighbors(verbose = FALSE)

norm@assays$RNA@layers$scale.data <- NULL
## Determine the dimensionality of the data
## Determine the dimensionality of the data
png("./results/Rindler_2021/GSE162054_Elbowplot.png", width=480*2, height = 480*2 )
ElbowPlot(norm, ndims = 50, reduction = "pca")
dev.off()

nPCs <- 30

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",   #  input embedding name
                reduction.name = "umap")  # output embedding name


rm(raw, nPCs); gc()

# Color the UMAP by sample and status
png("./results/Rindler_2021//GSE162054_umapFeatures.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("sample", "patient_status", "sample_type"), reduction = "umap",label = TRUE)
# Color the UMAP by the nFeature_RNA
FeaturePlot(norm, c("nFeature_RNA", "percent.mt"), reduction = "umap") &
  theme_bw() &
  NoGrid()
dev.off()


norm <- FindClusters(norm, resolution = 0.05) #c(0.05, 0.1, 0.2, 0.3))

png("./results/Rindler_2021/GSE162054_umapcluster.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("RNA_snn_res.0.05", "patient_status"), label = TRUE)
dev.off()

#Annotate the clusters----------------
source("./scripts/CellTypeAnnotation.R")
norm <- GetCelltypeScore(norm)

cts <- grep("_UCell", colnames(norm@meta.data), v = TRUE)
cts

png("./results/Rindler_2021/GSE162054_ModScore_UMAP.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = cts)
dev.off()

png("./results/Rindler_2021/GSE162054_ModScore_VlnPlot.png", width=480*2, height = 480*2 )
VlnPlot(norm, cts, pt.size = 0)
dev.off()

png("./results/Rindler_2021/GSE162054_ModScore_DotPlot.png", width=480*2, height = 480*2 )
DotPlot(norm, features = list(
  Keratinocytes = c("KRT5", "KRT14", "KRT1", "KRT10"),
  T_cells = c("CD3D", "CD3E", "TRAC"),
  NK_cells = c("NKG7", "GNLY", "KLRD1"),
  Langerhans = c("CD207", "CD1A"),
  DC = c("CD1C", "FCER1A", "HLA-DRA"),
  Macrophages = c("CD68", "CD163", "C1QA"),
  Melanocytes = c("PMEL", "MLANA", "TYR", "DCT"),
  Schwann = c("MPZ", "PLP1"),
  Mast_cells = c("TPSAB1", "TPSB2", "CPA3"),
  B_cells = c("MS4A1", "CD79A"),
  Plasma_cells = c("MZB1", "JCHAIN")
)) + RotatedAxis()
dev.off()

# Assign cell type --------------------------------------------------------
norm@meta.data |> 
  tabyl(RNA_snn_res.0.05, patient_status) |> 
  knitr::kable()

# |RNA_snn_res.0.05 | AD spontaneously healed|
#   |:----------------|-----------------------:|
#   |0                |                    1179|
#   |1                |                     632|
#   |2                |                     341|
#   |3                |                     218|
#   |4                |                     155|
#   |5                |                     112|

library(presto)
res <- FindMarkers(norm, ident.1 = "5", group.by = "RNA_snn_res.0.05",
                   only.pos = TRUE) |> 
  filter(p_val_adj < 0.05) |> 
  arrange(desc(avg_log2FC))

head(res, 20)

norm$celltype <- dplyr::recode(
  as.character(Idents(norm)),
  "0" = "Keratinocytes",
  "1" = "T/NK",
  "2" = "Myeloid",
  "3" = "Melanocytes",
  "4" = "T/NK",
  "5" = "T/NK"
)
  
# markers <- readxl::read_excel("data/Lineage_Manager_summary_keep_duplicates.xlsx") |> 
#   separate_longer_delim(Markers, delim = ", ") |> 
#   select(major = Sheet_Name, Markers) |> 
#   distinct()
# 
# markers <- split(markers$Markers, markers$major)
norm@meta.data |> 
  tabyl(celltype, patient_status) |> 
  knitr::kable()
# |celltype      | AD spontaneously healed|
#   |:-------------|-----------------------:|
#   |Keratinocytes |                    1179|
#   |Melanocytes   |                     218|
#   |Myeloid       |                     341|
#   |T/NK          |                     899|

# Write to file
saveRDS(norm, file = "data/Rindler_2021_seuratobj.rds", compress = T)

