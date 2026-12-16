# Setup -------------------------------------------------------------------

pacman::p_load(tidyverse, janitor,  patchwork, Seurat, UCell)
setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())

# Download data, rename and organize into folders -------------------------

# Data download from https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE180885&format=file

fns <- list.files("data/GSE180885/", full.names = TRUE, pattern = ".gz")

for(fn in fns){

  new.fn <- sapply( strsplit(fn, split = "_"), function(x) paste0("../data/GSE180885/", x[2], "/", x[3]) )  
  
  dir.create( dirname(new.fn), recursive = TRUE, showWarnings = FALSE )
  
  file.rename(fn, new.fn)
  
}
rm(fn, fns)

# Read in -----------------------------------------------------------------
# dirs <- list.files("data/GSE180885/", full.names = TRUE)
# names(dirs) <- basename(dirs)

dirs = c(
  GSM5474336 = "data/GSE180885/AD2",
  GSM5474337 = "data/GSE180885/AD3",
  GSM5474338 = "data/GSE180885/AD4",
  GSM5474339 = "data/GSE180885/AD5",
  GSM5474333 = "data/GSE180885/NHS1",
  GSM5474334 = "data/GSE180885/NHS2",
  GSM5474335 = "data/GSE180885/NHS3"
)

counts <- Read10X(dirs, strip.suffix = TRUE)
dim(counts)  # 33538 26278

raw <- CreateSeuratObject(counts       = counts,
                          min.cells    = 3,
                          min.features = 200)

raw         # 19195 features across 25034 samples within 1 assay 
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

table(raw$study_patient)
# Alkon_AD2  Alkon_AD3  Alkon_AD4  Alkon_AD5 Alkon_NHS1 Alkon_NHS2 Alkon_NHS3 
# 3802       4084       3719       2254       3663       2859       4653 
table(raw$sample_type)
# Healthy Lesional 
# 11175    13859
table(raw$patient_status)
# AD Healthy 
# 13859   11175

## Add in mitochondrial read ----
grep("^MT-", rownames(raw), value = TRUE)  # mitochondrial genes

raw <- PercentageFeatureSet(raw,
                            pattern  = "^Mt-|^mt-|^MT-",
                            col.name = "percent.mt")

png("./results/Alkon_2022/GSE180885_ViolinPlotFeatures.png", width=480*2, height = 480*2 )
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
png("./results/Alkon_2022/GSE180885_Elbowplot.png", width=480*2, height = 480*2 )
ElbowPlot(norm, ndims = 50, reduction = "pca")
dev.off()

nPCs <- 30

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",   #  input embedding name
                reduction.name = "umap")  # output embedding name


rm(raw, nPCs); gc()

# Color the UMAP by sample and status
png("./results/Alkon_2022/GSE180885_umapFeatures.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("orig.ident", "study_patient", "patient_status", "sample_type"), reduction = "umap",label = TRUE)
# Color the UMAP by the nFeature_RNA, percent.mt, nCount
FeaturePlot(norm, c("nFeature_RNA", "percent.mt", "nCount_RNA"), reduction = "umap") &
  theme_bw() &
  NoGrid()
dev.off()


norm <- FindClusters(norm, resolution = 0.05) # c(0.05, 0.1, 0.2, 0.3))

png("./results/Alkon_2022/GSE180885_umapcluster.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by= c("seurat_clusters", "patient_status", "sample_type"),, label = TRUE)
dev.off()


#Annotate the clusters----------------
source("./scripts/CellTypeAnnotation.R")
norm <- GetCelltypeScore(norm)

# markers <- readxl::read_excel("data/Lineage_Manager_summary_keep_duplicates.xlsx") |> 
#   separate_longer_delim(Markers, delim = ", ") |> 
#   select(major = Sheet_Name, Markers) |> 
#   distinct()
# 
# markers <- split(markers$Markers, markers$major)

cts <- grep("_UCell", colnames(norm@meta.data), v = TRUE)
cts

png("./results/Alkon_2022/GSE180885_FeaturePlotMarker.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = cts)
dev.off()

png("./results/Alkon_2022/GSE180885_ModScore_VlnPlot.png", width=480*2, height = 480*2 )
VlnPlot(norm, cts, pt.size = 0)
dev.off()

png("./results/Alkon_2022/GSE180885_ModScore_DotPlot.png", width=480*2, height = 480*2 )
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

library(presto)
res <- FindMarkers(norm, ident.1 = "0", group.by = "seurat_clusters",
                   #group.by = "RNA_snn_res.0.1",
                   only.pos = TRUE) |> 
  filter(p_val_adj < 0.05) |> 
  arrange(desc(avg_log2FC)) |> 
  knitr::kable()

head(res, 20)

norm$celltype <- dplyr::recode(
  as.character(Idents(norm)),
  "0" = "Keratinocytes",
  "1" = "T/NK",
  "2" = "T/NK",
  "3" = "Keratinocytes",
  "4" = "Fibroblasts",
  "5" = "Unknown",
  "6" = "Endothelial",
  "7" = "SMC",
  "8" = "Melanocytes"
)


norm@meta.data |> 
  tabyl(celltype, sample_type) |> 
  knitr::kable()
# |celltype      | Healthy| Lesional|
#   |:-------------|-------:|--------:|
#   |Endothelial   |       3|      334|
#   |Fibroblasts   |       3|      784|
#   |Keratinocytes |    2000|    10448|
#   |Melanocytes   |       5|       71|
#   |SMC           |       1|      284|
#   |T/NK          |    8837|     1835|
#   |Unknown       |     326|      103|

norm@meta.data |> 
  tabyl(celltype, patient_status) |> 
  knitr::kable()
# celltype      |    AD| Healthy|
#   |:-------------|-----:|-------:|
#   |Endothelial   |   334|       3|
#   |Fibroblasts   |   784|       3|
#   |Keratinocytes | 10448|    2000|
#   |Melanocytes   |    71|       5|
#   |SMC           |   284|       1|
#   |T/NK          |  1835|    8837|
#   |Unknown       |   103|     326|

saveRDS(norm, file = "data/Alkon_2022_seuratobj.rds", compress = T) 
