source("scripts/DEA_limma.R")
library(yaml)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))

df_tcga_stage <- df_tcga_ready |>
  filter(
    Stage %in% c("Stage I", "Stage III")
  )
mat_tcga_stage <- df_tcga_ready |>
  filter(
    Stage %in% c("Stage I", "Stage III")
  ) |>
  dplyr::select(
    -all_of(
      c(
        "OS", "OS.time", "Age", "Gender", "Stage", "_PATIENT"
      )
    ),
    sample,
    where(is.numeric)
  ) |>
  column_to_rownames(var = "sample") |>
  t()

group <- factor(df_tcga_stage$Stage, levels = c("Stage I", "Stage III"))

draw_dea_volcano(
  mat_tcga_stage,
  group,
  cohort_type = "TCGA",
  comparison = "S1vsS3",
  limit_x = 2,
  limit_y = 4,
  fc_threshold = 0.5
)