# Setup -------------------------------------------------------------------

pacman::p_load(tidyverse, janitor,  patchwork, Seurat, UCell)
setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())

# Download data, rename and organize into folders -------------------------

# Data download from https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE158432&format=file

fns <- list.files("data/GSE158432/", full.names = TRUE, pattern = ".gz")

for(fn in fns){
  
  new.fn <- sapply( strsplit(fn, split = "_"), function(x) paste0("data/GSE158432/", x[2], "/", x[3]) )  
  
  dir.create( dirname(new.fn), recursive = TRUE, showWarnings = FALSE )
  
  file.rename(fn, new.fn)
  
}
rm(fn, fns)
# dirs <- list.files("data/GSE158432/", full.names = TRUE)
# names(dirs) <- basename(dirs)

# Read in -----------------------------------------------------------------
dirs <- c(
  GSM4800170 = "data/GSE158432//AD10",
  GSM4800171 = "data/GSE158432//AD11",
  GSM4800172 = "data/GSE158432//AD12",
  GSM4800173 = "data/GSE158432//AD13",
  GSM4800174 = "data/GSE158432//AD14",
  GSM4800175 = "data/GSE158432//AD15",
  GSM4800176 = "data/GSE158432//AD16",
  GSM4800177 = "data/GSE158432//AD17",
  GSM4800178 = "data/GSE158432//AD18",
  GSM4800179 = "data/GSE158432//AD19"
)

counts <- Read10X(dirs, strip.suffix = TRUE)
dim(counts)  # 33538 26635

raw <- CreateSeuratObject(counts       = counts,
                          min.cells    = 3,
                          min.features = 200)

raw         ## 22176 features across 19379 samples within 1 assay 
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
# GSM4800170 GSM4800171 GSM4800172 GSM4800173 GSM4800174 GSM4800175 
# 1054       1499       1570       4562       2976        489 
# GSM4800176 GSM4800177 GSM4800178 GSM4800179 
# 1866       2478       1942        943 
table(raw$study_patient)
# Bangert_AD10 Bangert_AD11 Bangert_AD12 Bangert_AD13 Bangert_AD14 Bangert_AD15 Bangert_AD16 Bangert_AD17 
# 1054         1499         1570         4562         2976          489         1866         2478 
# Bangert_AD18 Bangert_AD19 
# 1942          943 
table(raw$patient_status)
# AD AD with treatment 
# 4562             14817 

## Add in mitochondrial read ----
grep("^MT-", rownames(raw), value = TRUE)  # mitochondrial genes

raw <- PercentageFeatureSet(raw,
                            pattern  = "^Mt-|^mt-|^MT-",
                            col.name = "percent.mt")

png("./results/Bangert_2021/GSE158432_ViolinPlotFeatures.png", width=480*2, height = 480*2 )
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
png("./results/Bangert_2021//GSE158432_Elbowplot.png", width=480*2, height = 480*2 )
ElbowPlot(norm, ndims = 50, reduction = "pca")
dev.off()

nPCs <- 30

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",   #  input embedding name
                reduction.name = "umap")  # output embedding name


rm(raw, nPCs); gc()

# Color the UMAP by sample and status
png("./results/Bangert_2021//GSE158432_umapFeatures.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("sample", "patient_status", "sample_type"), reduction = "umap",label = TRUE)
# Color the UMAP by the nFeature_RNA, percent.mt, nCount
FeaturePlot(norm, c("nFeature_RNA", "percent.mt", "nCount_RNA"), reduction = "umap") &
  theme_bw() &
  NoGrid()
dev.off()


norm <- FindClusters(norm, resolution = 0.1) #c(0.05, 0.1, 0.2, 0.3))

png("./results/Bangert_2021/GSE158432_umapcluster.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("seurat_clusters", "patient_status", "sample_type"), label = TRUE)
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

png("./results/Bangert_2021/GSE158432_FeaturePlotMarker.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = cts)
dev.off()

png("./results/Bangert_2021/GSE158432_ModScore_VlnPlot.png", width=480*2, height = 480*2 )
VlnPlot(norm, cts, pt.size = 0)
dev.off()

png("./results/Bangert_2021/GSE158432_ModScore_DotPlot.png", width=480*2, height = 480*2 )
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

#Get number of cells for each cluster grouped by sample and condition
# Assign each cell to the highest-scoring UCell cell type
#norm$celltype <- sub("_UCell$", "", cts[max.col(norm@meta.data[, cts], ties.method = "first")])
library(presto)
res <- FindMarkers(norm, ident.1 = "0", group.by = "seurat_clusters",
                   #group.by = "RNA_snn_res.0.1",
                   only.pos = TRUE) |> 
  filter(p_val_adj < 0.05) |> 
  arrange(desc(avg_log2FC)) |> 
  knitr::kable()

head(res, 20)
#Top 20 markers of Cluster 0
# |           | p_val| avg_log2FC| pct.1| pct.2| p_val_adj|
#   |:----------|-----:|----------:|-----:|-----:|---------:|
#   |TRAV16     |     0|   7.590836| 0.010| 0.000|         0|
#   |TRAV12-3   |     0|   6.946339| 0.013| 0.000|         0|
#   |TRAV17     |     0|   6.232942| 0.025| 0.001|         0|
#   |TTC39C-AS1 |     0|   5.958851| 0.026| 0.001|         0|
#   |TRAV8-2    |     0|   5.820113| 0.010| 0.000|         0|
#   |PTGDR2     |     0|   5.746710| 0.126| 0.004|         0|
#   |GZMK       |     0|   5.721776| 0.043| 0.002|         0|
#   |LINC02195  |     0|   5.563263| 0.276| 0.009|         0|
  
norm$celltype <- dplyr::recode(
  as.character(Idents(norm)),
  "0" = "T/NK",
  "1" = "Keratinocytes",
  "2" = "Myeloid",
  "3" = "Keratinocytes",
  "4" = "Melanocytes",
  "5" = "Unknown",
  "6" = "T/NK",
  "7" = "T/NK",
  "8" = "Myeloid"
)

norm@meta.data |> 
  tabyl(celltype, sample_type) |> 
  knitr::kable()
# |celltype      | Lesional| treated skin 16w| treated skin 1yr|
#   |:-------------|--------:|----------------:|----------------:|
#   |Keratinocytes |      862|             3541|             2115|
#   |Melanocytes   |      199|             1243|              388|
#   |Myeloid       |     1290|              763|              461|
#   |T/NK          |     2081|             2712|             2989|
#   |Unknown       |      130|              284|              321|
norm@meta.data |> 
  tabyl(celltype, patient_status) |> 
  knitr::kable()
# |celltype      |   AD| AD with treatment|
#   |:-------------|----:|-----------------:|
#   |Keratinocytes |  862|              5656|
#   |Melanocytes   |  199|              1631|
#   |Myeloid       | 1290|              1224|
#   |T/NK          | 2081|              5701|
#   |Unknown       |  130|               605|
# 
# Write to file
# write.table( mat, file = "results/GSE158432_NumofCellsByCelltypeSampleCondition.tsv", sep = "\t",
#              quote = FALSE, row.names = TRUE, col.names = TRUE)

saveRDS(norm, file = "data/Bangert_2021_seuratobj.rds", compress = T)


