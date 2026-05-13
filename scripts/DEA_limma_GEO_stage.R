source("scripts/clinical_violin.R")
source("scripts/DEA_limma.R")
library(yaml)
library(patchwork)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

mat_geo_expr <- readRDS(glue("{processed_data_dir}/geo_luad_expr.rds"))
df_geo_meta <- readRDS(glue("{processed_data_dir}/geo_luad_meta.rds"))

df_geo_stage <- df_geo_meta |>
  filter(
    Stage %in% c("Stage I", "Stage III")
  )
selected_samples <- df_geo_stage$sample
mat_geo_stage <- mat_geo_expr[, selected_samples]

group <- factor(df_geo_stage$Stage, levels = c("Stage I", "Stage III"))

p_limma_geo <- draw_dea_volcano(
  mat_geo_stage,
  group,
  cohort_type = "GEO",
  comparison = "S1vsS3",
  limit_x = 2,
  limit_y = 4,
  fc_threshold = 0.5,
  title = "GSE68465: Stage III vs. I" 
)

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

p_limma_tcga <- draw_dea_volcano(
  mat_tcga_stage,
  group,
  cohort_type = "TCGA",
  comparison = "S1vsS3",
  limit_x = 2,
  limit_y = 4,
  fc_threshold = 0.5,
  title = "TCGA-LUAD: Stage III vs. I"
)

p_stage_tcga <- draw_clinical_plot(
  df_tcga_ready,
  "Stage",
  cfg = list(title = "TCGA-LUAD")
)

p_stage_geo <- draw_clinical_plot(
  df_geo_ready,
  "Stage",
  cfg = list(title= "GSE68465")
)

p_combined <-
  (
    p_limma_tcga | p_limma_geo
  ) /
  (
    p_stage_tcga | p_stage_geo
  ) +
  plot_layout(
    heights = c(1.2, 1.1)
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 9, family = "Arial", face = "bold")
  )

save_plot(
  p_combined,
  "Figure_22.pdf",
  width = 160,
  height = 140,
  units = "mm"
)
