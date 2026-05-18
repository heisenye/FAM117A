library(yaml)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)
library(glue)
source("scripts/utils.R")
source("scripts/plot_style.R")
source("scripts/KM.R")

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))
cli_alert_success("Data loaded successfully. Total sample count: {.val {nrow(df_tcga_ready)}}")

df_geo_ready <- readRDS(glue("{processed_data_dir}/geo_luad_ready.rds"))
cli_alert_success("Data loaded successfully. Total sample count: {.val {nrow(df_geo_ready)}}")

df_tcga_stage <- df_tcga_ready |>
  mutate(
    StageGroup = case_when(
      str_detect(Stage, "IV|III") ~ "Advanced",
      str_detect(Stage, "II|I") ~ "Early",
      TRUE ~ NA_character_
    ),
    StageGroup = factor(StageGroup, levels = c("Early", "Advanced"))
  )

df_geo_stage <- df_geo_ready |>
  mutate(
    StageGroup = case_when(
      str_detect(Stage, "IV|III") ~ "Advanced",
      str_detect(Stage, "II|I") ~ "Early",
      TRUE ~ NA_character_
    ),
    StageGroup = factor(StageGroup, levels = c("Early", "Advanced"))
  )

# p_tcga_early <- draw_km_plot(
#   df_tcga_stage |> filter(StageGroup == "Early"),
#   cfg = list(
#     title = "TCGA-LUAD Early",
#     is_gene = TRUE,
#     cutpoint = "median"
#   )
# )

# p_tcga_early <- p_tcga_early$plot / p_tcga_early$table + plot_layout(heights = c(3, 1))

# p_tcga_advanced <- draw_km_plot(
#   df_tcga_stage |> filter(StageGroup == "Advanced"),
#   cfg = list(
#     title = "TCGA-LUAD Advanced",
#     is_gene = TRUE,
#     cutpoint = "median"
#   )
# )

# p_tcga_advanced <- p_tcga_advanced$plot / p_tcga_advanced$table + plot_layout(heights = c(3, 1))

# save_plot(
#   p_tcga_early, 
#   "_Figure_KM_Stage_Early.pdf", 
#   width = 80, 
#   height = 80,
#   units = "mm"
# )

# save_plot(
#   p_tcga_advanced, 
#   "_Figure_KM_Stage_Advanced.pdf", 
#   width = 80, 
#   height = 80,
#   units = "mm"
# )

p_geo_early <- draw_km_plot(
  df_geo_stage |> filter(StageGroup == "Early"),
  cfg = list(
    title = "GSE68465 Early",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_geo_early <- p_geo_early$plot / p_geo_early$table + plot_layout(heights = c(3, 1))

p_geo_advanced <- draw_km_plot(
  df_geo_stage |> filter(StageGroup == "Advanced"),
  cfg = list(
    title = "GSE68465 Advanced",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_geo_advanced <- p_geo_advanced$plot / p_geo_advanced$table + plot_layout(heights = c(3, 1))

save_plot(
  p_geo_early, 
  "_Figure_KM_GEO_Early.pdf", 
  width = 80, 
  height = 80,
  units = "mm"
)

save_plot(
  p_geo_advanced, 
  "_Figure_KM_Stage_GEO_Advanced.pdf", 
  width = 80, 
  height = 80,
  units = "mm"
)
