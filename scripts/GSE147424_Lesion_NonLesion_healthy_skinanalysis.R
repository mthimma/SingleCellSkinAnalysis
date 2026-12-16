# Setup -------------------------------------------------------------------
pacman::p_load(tidyverse, janitor, patchwork, Seurat, UCell)
setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())


# Download data, rename and organize into folders -------------------------

# Data download from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147424

mapping_file <- "data/GSE147424/samples_mapping.txt"
map_df <- read.delim(mapping_file, skip =2, header = FALSE, stringsAsFactors = FALSE) |> 
  setNames( c("gsm", "sample_condition") ) |> 
  separate(sample_condition, c("sample", "condition")) |> 
  column_to_rownames("gsm")

read_count_matrix <- function(file) {
  x <- data.table::fread(file, data.table = FALSE) |> 
    column_to_rownames("V1") |> 
    as.matrix()
}

fns <- list.files("data/GSE147424/", full.names = TRUE, pattern = ".txt.gz$")

seurat_list <- map(fns, function(f) {
  
  fname <- basename(f)
  gsm_id <- str_extract(basename(f), "^GSM\\d+")
  cat(gsm_id, "\n")
  
  if (!gsm_id %in% rownames(map_df)) {
    stop("GSM ID not found in mapping file: ", gsm_id)
  }
  
  obj <- CreateSeuratObject(
    counts = read_count_matrix(f),
    project = gsm_id,
    assay = "RNA",
    min.cells = 3,
    min.features = 200
  )
  obj$orig.ident <- gsm_id
  
  return(obj)
})

sapply(seurat_list, dim)

raw <- Reduce(function(x, y) merge(x, y), seurat_list)
raw <- JoinLayers(raw)
rm(seurat_list, fns, read_count_matrix, map_df, mapping_file); gc()

raw # 18,433 genes x 39600 cells
raw$orig.ident |> unique()

## Add in meta data ----
md <- readxl::read_excel("./sample_metadata.xlsx",sheet = "sample level") |>
  clean_names() |> 
  mutate(across(where(is.character), str_squish)) |>
  dplyr::rename(orig.ident = geo_accession) |> 
  select(-order, -notes)

setdiff( raw$orig.ident, md$orig.ident )

raw@meta.data <- raw@meta.data |> 
  rownames_to_column("barcode") |> 
  left_join(md) |> 
  column_to_rownames("barcode")

table(raw$orig.ident)
# GSM4430459 GSM4430460 GSM4430461 GSM4430462 GSM4430463 GSM4430464 GSM4430465 GSM4430466 GSM4430467 
# 3904       1836       2084       4745       2328       3320       1546       4431       6355 
# GSM4430468 GSM4430469 GSM4430470 GSM4430471 GSM4430472 GSM4430473 GSM4430474 GSM4430475 
# 1032       2680       2409        258        815        473        107       1277 

table(raw$study_patient)

## Add in mitochondrial read ----
grep("^MT-", rownames(raw), value = TRUE)  # mitochondrial genes
# No mitochondrial genes found
#save raw study data
#saveRDS(raw, file = "data/He_2020_seuratobj.rds", compress = T) 
# Plot the QC metrics
png("./results/He_2020/GSE147424_ViolinPlotFeatures.png", width=480*2, height = 480*2 )
VlnPlot(raw,
        features = c("nFeature_RNA", "nCount_RNA"),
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
norm

rm(raw)
gc()

## Determine the dimensionality of the data
png("./results/He_2020/GSE147424_Elbowplot.png", width=480*2, height = 480*2 )
ElbowPlot(norm, ndims = 50, reduction = "pca")
dev.off()

nPCs <- 40

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",   #  input embedding name
                reduction.name = "umap")  # output embedding name

# Color the UMAP by sample and status
png("./results/He_2020/GSE147424_umapcluster.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("sample", "patient_status", "sample_type"), reduction = "umap",label = TRUE)
# Color the UMAP by the nFeature_RNA
FeaturePlot(norm, c("nFeature_RNA"), reduction = "umap") &
  theme_bw() &
  NoGrid()
dev.off()


norm <- FindClusters(norm, resolution = 0.2)

png("./results/He_2020/GSE147424_umapclusterbycondition.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("RNA_snn_res.0.2", "patient_status"), label = TRUE)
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

# norm@meta.data <- norm@meta.data |> 
#   select(-ends_with("UCell"))
# 
# norm <- AddModuleScore_UCell(norm, markers)

cts <- grep("_UCell", colnames(norm@meta.data), v = TRUE)
cts

png("./results/He_2020/GSE147424__ModScore_UMAP.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = cts)
dev.off()

png("./results/He_2020//GSE147424_ModScore_VlnPlot.png", width=480*2, height = 480*2 )
VlnPlot(norm, cts, pt.size = 0)
dev.off()


# Assign cell type --------------------------------------------------------
norm@meta.data |> 
  tabyl(RNA_snn_res.0.2, patient_status) |> 
  knitr::kable()

library(presto)
res <- FindMarkers(norm, ident.1 = "7", group.by = "RNA_snn_res.0.2",
                   only.pos = TRUE) |> 
  filter(p_val_adj < 0.05) |> 
  arrange(desc(avg_log2FC))

head(res, 20)
# 
# 
# |RNA_snn_res.0.2 |   AD| Healthy|
#   |:---------------|----:|-------:|
#   |0               | 4420|    5577|
#   |1               | 4378|    4615|
#   |2               |  635|    4051|
#   |3               |  709|    3821|
#   |4               | 2215|    1691|
#   |5               | 1234|    2065|
#   |6               | 1481|     557|
#   |7               |  374|     574|
#   |8               |  212|     383|
#   |9               |   73|     474|
#   |10              |   42|      19|

norm$celltype <- dplyr::recode(
  as.character(norm$RNA_snn_res.0.2),
  "0" = "Endothelial",
  "1" = "Fibroblasts",
  "2" = "Keratinocytes",
  "3" = "Keratinocytes",
  "4" = "T/B Cells",
  "5" = "Pericytes/SMC",
  "6" = "DC/LC/Macro",
  "7" = "Endothelial/Lymphatic",
  "8" = "Mast/Melanocytes/Schwann cells",
  "9" = "Plasma",
  "10" = "Fibro/T/B/Plasma Cells"
)
norm@meta.data |> 
  tabyl(celltype, patient_status) |> 
  knitr::kable()
# celltype                         AD    Healthy
# DC/LC/Macro                     1481     557
# Endothelial                     4420    5577
# Endothelial/Lymphatic            374     574
# Fibro/T/B/Plasma Cells            42     19
# Fibroblasts                     4378    4615
# Keratinocytes                   1344    7872
# Mast/Melanocytes/Schwann cells   212     383
# Pericytes/SMC                   1234    2065
# Plasma                            73     474
# T/B Cells                       2215    1691
saveRDS(norm, file = "data/He_2020_seuratobj.rds", compress = T)
