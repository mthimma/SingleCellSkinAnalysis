pacman::p_load(tidyverse, janitor, patchwork, readxl, Seurat, UCell, UpSetR)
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


drop_empty_scaledata <- function(obj) {
  fs <- slot(obj[["RNA"]], "features")
  if ("scale.data" %in% colnames(fs) && !"scale.data" %in% Layers(obj)) {
    fs[, "scale.data"] <- FALSE
    slot(obj[["RNA"]], "features") <- droplevels(fs)
  }
  obj
}

seu_list <- lapply(seu_list, drop_empty_scaledata)

seu_list_filt <- lapply(seu_list, function(obj) {
  obj[rownames(obj) %in% keep, ]
})

seu_list_filt[[3]]

# seu_list_filt <- lapply(seu_list, function(obj){
#   obj <- subset(obj, features = intersect(rownames(obj), keep))
#   return(obj)
# })
# 
# obj <- seu_list[[1]]
# table(rownames(obj) %in% keep)

sapply(seu_list_filt, nrow)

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
rm(combined)

## Determine the dimensionality of the data
png("./results/ElbowPlot_allstudies.png", width=480*2, height = 480*2 )
ElbowPlot(norm, ndims = 50, reduction = "pca")
dev.off()

nPCs <- 25

norm <- RunUMAP(norm,
                dims           = 1:nPCs,
                reduction      = "pca",                #  input embedding name
                reduction.name = "umap.unintegrated")  # output embedding name


# # Integrate with CCA --------------------------------------------------
# Needs scale data in norm
# norm <- IntegrateLayers2(norm,
#                          "CCAIntegration",
#                          normalization.method = "LogNormalize",
#                          orig.reduction = "pca",
#                          new.reduction  = "cca",
#                          verbose        = FALSE,
#                          resolution     = NULL,
#                          ndims          = NULL,
#                          conda_env      = NULL)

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

norm@meta.data <- norm@meta.data |> 
  select(-starts_with("RNA_snn"), -seurat_clusters, -ends_with("_UCell"))

save(norm, nPCs, file = "./data/norm_5studies_integrated.rda")


# Visualize ---------------------------------------------------------------
#load("./data/norm_5studies_integrated.rda")

## Clustering and metrics on the unintegrated --- 
norm <- FindNeighbors(norm, dims = 1:25, reduction = "pca", graph.name = "graph.unintegrated")
norm <- FindClusters(norm, resolution = 0.1, cluster.name = "res_0.1.unintegrated", graph.name = "graph.unintegrated")

dp1 <- DimPlot(norm, group.by=c("study", "celltype"), reduction = "umap.unintegrated" )
dp2 <- DimPlot(norm, group.by=c("res_0.1.unintegrated"), reduction = "umap.unintegrated", label = TRUE) + NoLegend()

png("./results/Allstudies_UMAP_Unintegrated.png", width=480*2, height = 480*2 )
(dp1 + dp2) +
  plot_layout(widths = c(2, 1))
dev.off()

norm@meta.data |> 
  tabyl(res_0.1.unintegrated, celltype) |> 
  knitr::kable()

## Clustering and metrics on the Harmony integrated --- 
norm <- FindNeighbors(norm, dims = 1:25, reduction = "harmony", graph.name = "graph.harmony")
norm <- FindClusters(norm, resolution = 0.1, cluster.name = "res_0.1.harmony", graph.name = "graph.harmony")

dp1 <- DimPlot(norm, group.by=c("study", "celltype"), reduction = "umap.harmony" )
dp2 <- DimPlot(norm, group.by=c("res_0.1.harmony"), reduction = "umap.harmony", label = TRUE) + NoLegend()

png("./results/Allstudies_UMAP_Harmonyintegrated.png", width=480*2, height = 480*2 )
(dp1 + dp2) +
  plot_layout(widths = c(2, 1))
dev.off()

norm@meta.data |> 
  tabyl(res_0.1.harmony, celltype)|> 
  knitr::kable()

# evaluate clustering -----------------------------------------------------
evaluate_clustering <- function(truth, pred, embedding, seed = 123) {
  
  # Check input dimensions
  stopifnot(
    length(truth) == length(pred),
    length(pred) == nrow(embedding)
  )
  
  # Remove missing values
  truth <- factor(truth)
  pred <- factor(pred)
  embedding <- as.matrix(embedding)
  
  # Adjusted Rand Index
  ari <- mclust::adjustedRandIndex(truth, pred)
  
  # Normalized Mutual Information
  nmi <- aricode::NMI(truth, pred)
  
  # Purity
  tab <- table(pred, truth)
  purity <- sum(apply(tab, 1, max)) / sum(tab)
  
  # # Predicted cluster ASW
  # sil <- cluster::silhouette(
  #     as.integer(pred),
  #     dist(embedding)
  #   )
  #   
  # asw <- mean(sil[, "sil_width"])
  #   
  # Compile results
  results <- data.frame(
    ARI = ari,
    NMI = nmi,
    Purity = purity
    #ASW = asw
  )
  
  print(results, digits = 4)
  
  invisible(results)
}

evaluate_clustering(truth = norm$celltype, 
                    pred  = norm$res_0.1.unintegrated, 
                    embedding = Embeddings(norm, "pca"))
# ARI   NMI Purity
# 1 0.8628 0.821 0.9049
evaluate_clustering(truth = norm$celltype, 
                    pred  = norm$res_0.1.harmony, 
                    embedding = Embeddings(norm, "harmony"))

# ARI    NMI Purity
# 1 0.9132 0.8209 0.9046  





#xxxxx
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

