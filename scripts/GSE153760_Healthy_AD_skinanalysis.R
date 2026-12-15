# Setup -------------------------------------------------------------------
pacman::p_load(tidyverse, janitor, patchwork,
               Seurat, UCell)
setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())


# Download data, rename and organize into folders -------------------------

# Data download from https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE153760&format=file

fns <- list.files("./data/GSE153760//rawdata/", full.names = TRUE, pattern = ".gz")

for(fn in fns){
  
  new.fn <- sapply( strsplit(fn, split = "_"), function(x) paste0("data/GSE153760/rawdata/", x[2], "/", x[3]) )  
  
  dir.create( dirname(new.fn), recursive = TRUE, showWarnings = FALSE )
  
  file.rename(fn, new.fn)
  
}
rm(fn, fns)

# Read in -----------------------------------------------------------------
dirs <- c(
  GSM4653855= "data/GSE153760/rawdata/AD1", 
  GSM4653856= "data/GSE153760/rawdata/AD2", 
  GSM4653857= "data/GSE153760/rawdata/AD3", 
  GSM4653858= "data/GSE153760/rawdata/AD4", 
  GSM4653859= "data/GSE153760/rawdata/AD5", 
  GSM4653860= "data/GSE153760/rawdata/AD6", 
  GSM4653861= "data/GSE153760/rawdata/AD7", 
  GSM4653862= "data/GSE153760/rawdata/AD8", 
  GSM4653863= "data/GSE153760/rawdata/HC1", 
  GSM4653864= "data/GSE153760/rawdata/HC2", 
  GSM4653865= "data/GSE153760/rawdata/HC3", 
  GSM4653866= "data/GSE153760/rawdata/HC4", 
  GSM4653867= "data/GSE153760/rawdata/HC5", 
  GSM4653868= "data/GSE153760/rawdata/HC6", 
  GSM4653869= "data/GSE153760/rawdata/HC7"
)
dirs

counts <- Read10X(dirs, strip.suffix = TRUE)
dim(counts)  # 33538 60584

raw <- CreateSeuratObject(counts       = counts,
                          min.cells    = 3,
                          min.features = 200)

raw         ## 24221 features across 57607 samples within 1 assay 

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
# AD1  AD2  AD3  AD4  AD5  AD6  AD7  AD8  HC1  HC2  HC3  HC4  HC5  HC6  HC7 
# 4846 3803 1819 3222 5628 5104 6246 5555   87  672 2662 2103  668 5455 9737

## Add in mitochondrial read ----
grep("^MT-", rownames(raw), value = TRUE)  # mitochondrial genes

raw <- PercentageFeatureSet(raw,
                            pattern  = "^Mt-|^mt-|^MT-",
                            col.name = "percent.mt")
#save raw study data
#saveRDS(raw, file = "data/Rojahn_2020_seuratobj.rds", compress = T)
#raw <- readRDS("data/Rojahn_2020_seuratobj.rds")

# Plot the QC metrics
png("./results/Rojahn_2020/GSE153760_ViolinPlotofFeatures.png", width=480*2, height = 480*2 )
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
ElbowPlot(norm, ndims = 50, reduction = "pca")

nPCs <- 30

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",   #  input embedding name
                reduction.name = "umap")  # output embedding name

rm(raw, nPCs); gc()

DimPlot(norm, group.by = c("orig.ident", "patient_status", "sample_type"),
        reduction = "umap", label = TRUE)


# Color the UMAP by sample and status
png("./results/Rojahn_2020/GSE153760_umapcluster_bysamplecondn.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("orig.ident", "patient_status", "seurat_clusters"),
        reduction = "umap", label = TRUE)
dev.off()

# Color the UMAP by the nFeature_RNA and percent.mt
FeaturePlot(norm, c("nFeature_RNA", "percent.mt"), reduction = "umap", order = TRUE) &
  theme_bw() &
  NoGrid()

norm <- FindClusters(norm, resolution = 0.1) #c(0.05, 0.1, 0.2, 0.3))

png("./results/Rojahn_2020/GSE153760_umapcluster.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("RNA_snn_res.0.1"), label = TRUE, shuffle = TRUE) + NoLegend()
dev.off()


#Annotate the clusters----------------
# markers <- readxl::read_excel("data/Lineage_Manager_summary_keep_duplicates.xlsx") |> 
#   separate_longer_delim(Markers, delim = ", ") |> 
#   select(major = Sheet_Name, Markers) |> 
#   distinct()
# 
# markers <- split(markers$Markers, markers$major)
source("./scripts/CellTypeAnnotation.R")
norm <- GetCelltypeScore(norm)

cts <- grep("_UCell", colnames(norm@meta.data), v = TRUE)
cts

png("./results/Rojahn_2020/GSE153760_ModScore_UMAP.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = cts, order = TRUE)
dev.off()

png("./results/Rojahn_2020/GSE153760_ModScore_VlnPlot.png", width=480*2, height = 480*2 )
VlnPlot(norm, cts, pt.size = 0)
dev.off()

# Assign cell type --------------------------------------------------------
norm@meta.data |> 
  tabyl(RNA_snn_res.0.1, patient_status) |> 
  knitr::kable()

library(presto)
res <- FindMarkers(norm, ident.1 = "7", group.by = "RNA_snn_res.0.1",
                   only.pos = TRUE) |> 
  filter(p_val_adj < 0.05) |> 
  arrange(desc(avg_log2FC))

head(res, 20)

#   |RNA_snn_res.0.1 |    AD| Healthy|
#   |:---------------|-----:|-------:|
#   |0               |  9835|    3058| Keratinocytes
#   |1               | 10276|    2524| DC/LC/Macro
#   |2               |  6584|    4193| T/NK
#   |3               |  3414|    5138| Keratinocytes
#   |4               |   886|    2811| Fibroblasts
#   |5               |  1480|     776| Keratinocytes
#   |6               |   951|     916| Melanocytes
#   |7               |   730|    1012| EC
#   |8               |  1367|     309| Mast cells
#   |9               |   700|     647| SMC



norm$celltype <- dplyr::recode(
  as.character(norm$RNA_snn_res.0.1),
  "0" = "Keratinocytes",
  "1" = "Myeloid",
  "2" = "T/NK",
  "3" = "Keratinocytes",
  "4" = "Fibroblasts",
  "5" = "Keratinocytes",
  "6" = "Melanocytes",
  "7" = "EC",
  "8" = "Mast cells",
  "9" = "SMC"
)

norm@meta.data |> 
  tabyl(celltype, patient_status)
#      celltype     AD    Healthy
#        EC          730    1012
#   Fibroblasts      886    2811
#   Keratinocytes  14729    8972
#     Mast cells    1367     309
#   Melanocytes      951     916
#   Myeloid        10276    2524
#      SMC           700     647
#    T/NK           6584    4193


saveRDS(norm, file = "data/Rojahn_2020_seuratobj.rds", compress = T)

