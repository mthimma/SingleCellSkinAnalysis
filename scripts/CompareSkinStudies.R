pacman::p_load(tidyverse, janitor, patchwork, readxl, Seurat, UCell, UpSetR, scib)
rm(list=ls())

setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")


# Load individual datasets ------------------------------------------------
seu_list <- list(
  He_2020       = readRDS('./data/He_2020_seuratobj.rds'),
  Rojahn_2020   = readRDS('./data/Rojahn_2020_seuratobj.rds'),
  Rindler_2021  = readRDS('./data/Rindler_2021_seuratobj.rds'),
  Bangert_2021  = readRDS('./data/Bangert_2021_seuratobj.rds'),
  Alkon_2022    = readRDS('./data/Alkon_2022_seuratobj.rds')
)

sapply(seu_list, dim)  # number of cells in each study
#          He_2020 Rojahn_2020 Rindler_2021 Bangert_2021 Alkon_2022
# #genes   18433       24221        18403        22176      22108
# #cells   39600       57607         2637        19379      25034


# Merge individual datasets and filter genes ------------------------------

#To get studies with overlapping genes and expressed in atleast 4/5 studies ----
# Overlap of genes expressed in at least 1% of the cells -------------------
lapply(seu_list, rownames) |> unlist() |> unique() |> length()  # 26,933

expressed <- lapply(seu_list, 
                    function(obj) which( rowMeans( GetAssayData(obj, layer = "counts") > 0 ) > 0.01 ) |> names())

sapply(expressed, length)
# Rojahn_2020  He_2020 Rindler_2021   Alkon_2022 Bangert_2021 
# 12396        11572        13378        12149        13359 

expressed |> unlist() |> unique() |> length() #15,055

png("./results/GeneSelectionFreqPlot.png", width=480*2, height = 480*2 )
fromList(expressed) |> upset(order.by = "freq")
dev.off()

tb <- expressed |> unlist() |> table()

keep <- which(tb >= 4)  |> names() #  9949 + (1490 +209+55+33+11 = 1798) = 11747
length(keep)#[1] 11747

seu_list_filt <- lapply(seu_list, function(obj) obj[keep,])

rm(expressed, seu_list, keep, tb)

sapply(seu_list_filt, dim) # He et all is missing some genes. This will be treated as 0 after merge
#      He_2020 Rojahn_2020 Rindler_2021 Bangert_2021 Alkon_2022
# [genes,]   10944       11747        11747        11747      11746
# [cells,]   39600       57607         2637        19379      25034

combined <- merge(
  x = seu_list_filt[[1]],
  y = seu_list_filt[-1],
  add.cell.ids = names(seu_list_filt)
)
#Faced error while merging
# Merging: Rojahn_2020
# Error in `.rowNamesDF<-`(x, value = value) : invalid 'row.names' length


#xxxxxx
rm(seu_list_filt)

Layers(combined)

table(combined$study)
# Alkon_2022 Bangert_2021      He_2020 Rindler_2021  Rojahn_2020 
#      25034        19379        39600         2637        57607

length(unique(combined$orig.ident)) #53 samples

table(combined$orig.ident)


# Standard processing on the combined data --------------------------------

source("/Users/manjulat/Projects/Araichi/scripts/IntegrateLayers2_mod.R")
# source("/Users/manjulat/Projects/Araichi/scripts/evaluation_metrics_local.R")

norm <- combined %>%
  NormalizeData(verbose = FALSE) %>%
  FindVariableFeatures(verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(verbose = FALSE) 

norm@assays$RNA@layers$scale.data <- NULL
norm

## Determine the dimensionality of the data
ElbowPlot(norm, ndims = 50, reduction = "pca")

nPCs <- 30

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",                #  input embedding name
                reduction.name = "umap.unintegrated")  # output embedding name

# Integrate with harmony --------------------------------------------------
norm <- IntegrateLayers2(norm,
                         "HarmonyIntegration",
                         normalization.method = "LogNormalize",
                         orig.reduction = "pca",
                         new.reduction  = "harmony",
                         verbose        = FALSE,
                         resolution     = NULL,
                         ndims          = NULL,
                         conda_env      = NULL)

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "harmony",       #  input embedding name
                reduction.name = "umap.harmony")  # output embedding name

# SCMC --------------------------------------------------------------------






# Save --------------------------------------------------------------------
save(norm, nPCs, file = "./data/norm_5studies_integrated.rda")



# Visualize ---------------------------------------------------------------
#load("./data/norm_5studies_integrated.rda")
head(norm@meta.data)


DimPlot(norm, group.by )

# Add module scores -------------------------------------------------------
markers <- list(
  
  Keratinocytes = c(
    "KRT14", "KRT5", "KRT1", "KRT10",
    "KRT16", "KRT17", "FLG", "LOR"
  ),
  
  Fibroblasts = c(
    "COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"
  ),
  
  Endothelial = c("PECAM1", "VWF", "EMCN", "CDH5", "KDR"),
  
  Lymphatic_Endothelial = c(
    "LYVE1", "PDPN", "FLT4", "CCL21"
  ),
  
  Pericytes = c(
    "RGS5", "CSPG4", "PDGFRB", "MCAM"
  ),
  
  Smooth_Muscle = c(
    "ACTA2", "TAGLN", "MYH11"
  ),
  
  Melanocytes = c(
    "PMEL", "MLANA", "TYR", "DCT", "SOX10"
  ),
  
  Schwann_Cells = c(
    "S100B", "PLP1", "MPZ", "SOX10"
  ),
  
  T_Cells = c(
    "CD3D", "CD3E", "TRBC1", "IL7R"
  ),
  
  NK_Cells = c(
    "NKG7", "GNLY", "PRF1", "KLRD1"
  ),
  
  B_Cells = c(
    "MS4A1", "CD79A", "CD74"
  ),
  
  Plasma_Cells = c(
    "MZB1", "JCHAIN", "XBP1"
  ),
  
  Monocytes = c(
    "LST1", "FCN1", "S100A8", "S100A9"
  ),
  
  Macrophages = c(
    "CD68", "C1QA", "C1QB", "APOE"
  ),
  
  Dendritic_Cells = c(
    "FCER1A", "CD1C", "CLEC10A"
  ),
  
  Langerhans_Cells = c(
    "CD207", "CD1A", "CD74"
  ),
  
  Mast_Cells = c(
    "KIT", "TPSAB1", "CPA3", "HDC"
  )
)

norm <- AddModuleScore_UCell(norm, markers)

cts <- grep("_UCell", colnames(norm@meta.data), v = TRUE)
cts

pdf(file = "lala.pdf", compress = TRUE, height = 8, width = 16)

p1 <- DimPlot(norm, group.by = "study", reduction = "umap")         + labs(title = "Unintegrated")
p2 <- DimPlot(norm, group.by = "study", reduction = "umap.harmony") + labs(title = "Harmony integrated")
p <- (p1 | p2) + plot_annotation(title = "Study") + plot_layout(guides = "collect")
print(p)

for(ct in cts){
  p1 <- FeaturePlot(norm, features = ct, reduction = "umap")         + labs(title = "Unintegrated")
  p2 <- FeaturePlot(norm, features = ct, reduction = "umap.harmony") + labs(title = "Harmony integrated")
  
  p <- (p1 | p2) + plot_annotation(title = ct)
  print(p)
  
  rm(ct, p1, p2, p)
}

dev.off()

#png("./results/GSE153760_FeaturePlotOfMarker.png", width=480*2, height = 480*2 )
FeaturePlot(norm, features = c("Keratinocytes_UCell", "T_Cells_UCell"))
#dev.off()

#Get number of cells for each cluster grouped by sample and condition
# Assign each cell to the highest-scoring UCell cell type
norm$celltype <- sub("_UCell$", "", cts[max.col(norm@meta.data[, cts], ties.method = "first")])

tab <- norm@meta.data |> 
  dplyr::count(celltype, seurat_clusters, orig.ident, condition) |> 
  unite(group, seurat_clusters, orig.ident, condition, sep = "_") |> 
  pivot_wider(
    names_from = group,
    values_from = n,
    values_fill = 0
  ) 

# Convert numeric part to matrix
mat <- as.matrix(tab[, -1])
rownames(mat) <- tab$celltype
# Add row and column totals
mat <- addmargins(mat)


norm@meta.data |> 
  tabyl(celltype, condition) |> 
  knitr::kable()


# Harmony at Study Level --------------------------------------------------



#xxxx

#for thesis writing compare gene content, experimental conditions


# Subset to healthy and non-lesional
# standard preprocessing ( logNorm, hvg, scaledata, runpca; elboxplot; runumap)
# 
# color code by dataset, disease, collection, sex, celltype module score
# 
# Run harmony
#  repeat standard processing, color code on umap
#
# Run fastmnn

