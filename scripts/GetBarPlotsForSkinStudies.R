#Bar plots for categorical data
library(ggplot2)
library(dplyr)
library(purrr)
library(patchwork)

meta <- norm@meta.data

groups <- c(
  "study",
  "gse",
  "study_patient",
  "sex",
  "patient_status",
  "sample_type",
  "treatment",
  "tissue_collection",
  "chemistry",
  "celltype",
  "res_0.1.unintegrated",
  "res_0.1.harmony"
)

plots <- map(groups, function(group) {
  
  meta |>
    count(.data[[group]], name = "n") |>
    ggplot(aes(
      x = reorder(as.factor(.data[[group]]), n),
      y = n
    )) +
    geom_col(fill = "steelblue", width = 0.8) +
    coord_flip() +
    scale_y_continuous(labels = scales::comma) +
    labs(
      title = group,
      x = NULL,
      y = "Number of cells"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )
})

names(plots) <- groups

wrap_plots(plots, ncol = 3)

png("./results/StudiesVsNumCells.png", width=480*2, height = 480*2 )
plots$study
dev.off()
png("./results/StudiesNumCellsincelltypes.png", width=480*2, height = 480*2 )
plots$celltype
dev.off()
plots$chemistry
plots$study_patient
