# Find genes shared in all four studies of Skin analysis

pacman::p_load(tidyverse, janitor, scDblFinder, patchwork,readxl, purrr,
               Seurat, UCell, scDblFinder, UpSetR, GEOquery)

setwd("/Users/manjulat/Projects/Araichi/SkinDataAnalysis")
rm(list=ls())

seu_list <- list(
  Rojahn_2020   = readRDS('./data/GSE153760_seuratobj.rds'),
  He_2020       = readRDS('./data/GSE147424_seuratobj.rds'),
  Rindler_2021  = readRDS('./data/GSE162054_seuratobj.rds'),
  Alkon_2022    = readRDS('./data/GSE180885_seuratobj.rds'),
  Bangert_2021  = readRDS('./data/GSE158432_seuratobj.rds')
)


sapply(seu_list, ncol)  # number of cells in each study
# Rojahn_2020      He_2020 Rindler_2021   Alkon_2022 Bangert_2021 
# 57607        39600         2637        25034        19379 

sapply(seu_list, nrow)  # number of genes in each study
# Rojahn_2020      He_2020 Rindler_2021   Alkon_2022 Bangert_2021 
# 24221        18433        18403        22108        22176 

seu_list$Rojahn_2020@meta.data |> 
  dplyr::count(orig.ident) |> 
  arrange(orig.ident) 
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

seu_list_filt <- lapply(seu_list, function(obj) subset(obj, features = keep))

rm(expressed, seu_list, kepp, tb)
#for thesis writing compare gene content, experimental conditions
#Merge al five seuratl datasets
# add in sample-level sheeinto metadata

#rename studies 
seu_list_filt[[1]]$study <- "Rojahn_2020"
seu_list_filt[[2]]$study <- "He_2020"
seu_list_filt[[3]]$study <- "Rindler_2021"
seu_list_filt[[4]]$study <- "Alkon_2022"
seu_list_filt[[5]]$study <- "Bangert_2021"

#Prepre meta data
md <- readxl::read_excel(
  "./sample_metadata.xlsx",
  sheet = "sample level"
) %>%
  janitor::clean_names() %>%
  dplyr::mutate(
    dplyr::across(where(is.character), trimws),
    gsm_id = geo_accession,
    sample_id = sub("^[^_]+_(S[0-9]+)_.*$", "\\1", study_patient)
  )  %>%
  dplyr::select(
    gsm_id, study, gse, study_patient, sample_id,
    age, sex, patient_status, sample_type,
    treatment, tissue_collection, chemistry, easi_score
  )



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

