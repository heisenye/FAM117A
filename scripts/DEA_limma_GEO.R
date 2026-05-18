source("scripts/DEA_limma.R")
library(yaml)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

mat_geo_expr <- readRDS(glue("{processed_data_dir}/geo_luad_expr.rds"))
df_geo_meta <- readRDS(glue("{processed_data_dir}/geo_luad_meta.rds"))

group <- factor(df_geo_meta$State)

draw_dea_volcano(
  mat_geo_expr,
  group,
  cohort_type = "GEO",
  comparison = "NvsT",
  limit_x = 5,
  limit_y = 100,
  fc_threshold = 1
)
