source("scripts/clinical_violin.R")
source("scripts/DEA_limma.R")
library(yaml)
library(patchwork)
library(tidyverse)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

mat_geo_expr <- readRDS(glue("{processed_data_dir}/geo_luad_tumor_expr.rds"))
df_geo_meta <- readRDS(glue("{processed_data_dir}/geo_luad_meta.rds"))

df_geo_stage <- df_geo_meta |>
  filter(
    Stage %in% c("Stage I", "Stage III")
  )
selected_samples <- df_geo_stage$sample
mat_geo_stage <- mat_geo_expr[, selected_samples]

df_geo_expr_t <- mat_geo_expr |>
  t() |>
  as.data.frame() |>
  rownames_to_column("sample") |>
  inner_join(
    df_geo_meta |>
      dplyr::select(sample, Stage),
    by = "sample"
  )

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
mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))
df_tcga_meta <- readRDS(glue("{processed_data_dir}/tcga_luad_meta.rds"))

df_tcga_stage <- df_tcga_meta |>
  filter(
    Stage %in% c("Stage I", "Stage III")
  )
selected_tcga_samples <- intersect(
  colnames(mat_tcga_expr),
  df_tcga_stage$sample
)

df_tcga_stage_ready <- df_tcga_stage |>
  filter(sample %in% selected_tcga_samples) |>
  arrange(match(sample, selected_tcga_samples))

mat_tcga_stage <- mat_tcga_expr[, df_tcga_stage_ready$sample, drop = FALSE]

group_tcga <- factor(
  df_tcga_stage_ready$Stage,
  levels = c("Stage I", "Stage III")
)

df_tcga_expr_t <- mat_tcga_expr |>
  t() |>
  as.data.frame() |>
  rownames_to_column("sample") |>
  inner_join(
    df_tcga_meta |>
      dplyr::select(sample, Stage),
    by = "sample"
  )


p_limma_tcga <- draw_dea_volcano(
  mat_tcga_stage,
  group_tcga,
  cohort_type = "TCGA",
  comparison = "S1vsS3",
  limit_x = 2,
  limit_y = 4,
  fc_threshold = 0.5,
  title = "TCGA-LUAD: Stage III vs. I"
)

p_stage_tcga <- draw_clinical_plot(
  df_tcga_expr_t,
  "Stage",
  cfg = list(title = "TCGA-LUAD")
)

p_stage_geo <- draw_clinical_plot(
  df_geo_expr_t,
  "Stage",
  cfg = list(title= "GSE68465")
)

p_cptac_icpc <- draw_group_violin_plot(
  df_icpc_fam117a,
  x_var = "Group",
  y_var = "protein",
  cfg = list(
    title = "CPTAC-ICPC-LUAD",
    y_title = "*FAM117A* protein abundance<br>(TMT log<sub>2</sub> ratio)",
    x_title = NULL,
    color_palette = c(
      "Normal" = "#0072B2",
      "Tumor" = "#D55E00"
    ),
    stat_method = "wilcox.test",
    show_n = TRUE,
    p_y_mult = 1.05
  )
)

# p_combined <-
#   (
#     p_limma_tcga | p_limma_geo
#   ) /
#   (
#     p_stage_tcga | p_stage_geo
#   ) +
#   patchwork::free(p_cptac_icpc, side = "l") +
#   plot_layout(
#     heights = c(1.2, 1.1,1.1)
#   ) +
#   plot_annotation(
#     tag_levels = "A"
#   ) &
#   theme(
#     plot.tag = element_text(size = 9, family = "Arial", face = "bold")
#   )

row1 <- p_limma_tcga | p_limma_geo
row2 <- p_stage_tcga | p_stage_geo

row3 <- plot_spacer() | p_cptac_icpc | plot_spacer()
row3 <- row3 + plot_layout(widths = c(0.5, 1, 0.5))

p_combined <- row1 / row2 / row3 +
  plot_layout(
    heights = c(1, 1.05, 0.8)
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(
      size = 9,
      family = "Arial",
      face = "bold"
    )
  )

save_plot(
  p_combined,
  "Figure_22.pdf",
  width = 160,
  height = 185,
  units = "mm"
)
