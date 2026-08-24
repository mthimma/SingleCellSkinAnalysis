library(GEOquery)

studies <- c("GSE147424", "GSE180885", "GSE162054", "GSE153760", "GSE158432")

meta_list <- lapply(studies,
                    function(x){
                      getGEO(x, getGPL = FALSE)[[1]] |> 
                        pData() |> 
                        select(title, geo_accession, ends_with(":ch1")) |>
                        rename_with(~ str_replace(., ":ch1", ""))
                    }
)

names(meta_list) <- studies

bind_rows(meta_list, .id = "study") |> 
  openxlsx::write.xlsx("sample_metadata_tmp.xlsx")

