source("scripts/DEA_limma.R")
library(yaml)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_expr.rds"))

group <- factor(
  if_else(
    as.numeric(str_sub(colnames(mat_tcga_expr), 14, 15)) < 10,
    "Tumor",
    "Normal"
  )
)

draw_dea_volcano(
  mat_tcga_expr,
  group,
  cohort_type = "TCGA",
  comparison = "NvsT",
  limit_x = 5,
  limit_y = 100,
  fc_threshold = 1
)
