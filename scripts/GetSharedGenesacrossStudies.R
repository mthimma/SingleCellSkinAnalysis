# Find genes shared in all four studies of Skin analysis

pacman::p_load(tidyverse, janitor, patchwork, readxl, Seurat, UCell, UpSetR)

setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())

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

# Overlap of genes expressed in at least 1% of the cells -------------------
lapply(seu_list, rownames) |> unlist() |> unique() |> length()  # 26,933

expressed <- lapply(seu_list, 
                    function(obj) which( rowMeans( GetAssayData(obj, layer = "data") > 0 ) > 0.01 ) |> names())

sapply(expressed, length)
# Rojahn_2020      He_2020 Rindler_2021   Alkon_2022 Bangert_2021 
# 12396        11572        13378        12149        13359 

expressed |> unlist() |> unique() |> length() #15,055

fromList(expressed) |> upset(order.by = "freq")

tb <- expressed |> unlist() |> table()

keep <- which(tb >= 4)  |> names() #  9949 + (1490 +209+55+33+11 = 1798) = 11747

seu_list_filt <- lapply(seu_list, function(obj) obj[keep,])

rm(expressed, seu_list, keep, tb)
sapply(seu_list_filt, dim)
#xxxxx
combined <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = names(seu_list)
)
table(combined$study)
# Alkon_2022 Bangert_2021      He_2020 Rindler_2021  Rojahn_2020 
# 25034        19379        39600         2637        57607
length(unique(combined$orig.ident)) #53
table(combined$orig.ident)
Layers(combined[["RNA"]])

VlnPlot(combined,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        pt.size  = 0, ncol     = 1) &
  labs(x = NULL)

norm <- combined %>%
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

rm(combined, seu_list, nPCs); gc()

png("./results/Merged_umapcluster_bypatientstatus.png", width=480*2, height = 480*2 )
DimPlot(norm, group.by = c("patient_status"), reduction = "umap", label = TRUE)
dev.off()



#xxxx
x <- merge(seu_list_filt[[1]], seu_list_filt[[2]])

seu <- Reduce(merge, seu_list_filt)

#for thesis writing compare gene content, experimental conditions
#Merge al five seuratl datasets
# add in sample-level sheeinto metadata

#Prepre meta data
md <- readxl::read_excel(
  "./sample_metadata.xlsx",
  sheet = "sample level"
) 
%>%
  clean_names() %>%
 mutate(
    dplyr::across(where(is.character), trimws),
    gsm_id = geo_accession,
    sample_id = sub("^[^_]+_(S[0-9]+)_.*$", "\\1", study_patient)
  )  %>%
  dplyr::select(
    gsm_id, study, gse, study_patient, sample_id,
    age, sex, patient_status, sample_type,
    treatment, tissue_collection, chemistry, easi_score
  )

#Add metadata per study
md_rojahn <- md %>%
  filter(study == "Rojahn_2020") %>%
  mutate(orig.ident = sub("^Rojahn_", "", study_patient))

seu_list_filt[["Rojahn_2020"]]@meta.data <- seu_list_filt[["Rojahn_2020"]]@meta.data %>%
  left_join(md_rojahn, by = "orig.ident")

##----------------------------------------------------------
## Add metadata to each Seurat object
##----------------------------------------------------------
seurat_list_new <- map(seu_list_filt, \(obj){
  
  gsm <- unique(obj$gsm_id)
  
  stopifnot(length(gsm) == 1)
  
  m <- filter(md, gsm_id == gsm)
  
  if (nrow(m) != 1)
    stop("Metadata not found for ", gsm)
  
  ## Keep existing gsm_id but avoid duplicate columns
  add <- m %>%
    select(-any_of(setdiff(intersect(names(m), colnames(obj[[]])), "gsm_id"))) %>%
    slice(rep(1, ncol(obj)))
  
  rownames(add) <- colnames(obj)
  
  obj[[]] <- bind_cols(obj[[]], add)
  
  obj
})


# Merge all filtered, added metadata objects

merged <- reduce(seurat_list, merge)
#xxxxxxx

# Subset to healthy and non-lesional
# standard preprocessing ( logNorm, hvg, scaledata, runpca; elboxplot; runumap)
# 
# color code by dataset, disease, collection, sex, celltype module score
# 
# Run harmony
#  repeat standard processing, color code on umap
#
# Run fastmnn

