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

p_tcga_early <- draw_km_plot(
  df_tcga_stage |> filter(StageGroup == "Early"),
  cfg = list(
    title = "TCGA-LUAD Stage I-II",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_tcga_early <- p_tcga_early$plot

p_tcga_advanced <- draw_km_plot(
  df_tcga_stage |> filter(StageGroup == "Advanced"),
  cfg = list(
    title = "TCGA-LUAD Stage III-IV",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_tcga_advanced <- p_tcga_advanced$plot

p_geo_early <- draw_km_plot(
  df_geo_stage |> filter(StageGroup == "Early"),
  cfg = list(
    title = "GSE68465 Stage I-II",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_geo_early <- p_geo_early$plot

p_geo_advanced <- draw_km_plot(
  df_geo_stage |> filter(StageGroup == "Advanced"),
  cfg = list(
    title = "GSE68465 Stage III",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_geo_advanced <- p_geo_advanced$plot

p_tcga <- draw_km_plot(
  df_tcga_ready, 
  cfg = list(
    title = "TCGA-LUAD",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_geo <- draw_km_plot(
  df_geo_ready, 
  cfg = list(
    title = "GSE68465",
    is_gene = TRUE,
    cutpoint = "median"
  )
)

p_tcga$plot <- p_tcga$plot + labs(tag = "A")
p_geo$plot  <- p_geo$plot  + labs(tag = "B")

p_km_tcga_full <- p_tcga$plot / p_tcga$table + plot_layout(heights = c(3, 1))
p_km_geo_full  <- p_geo$plot  / p_geo$table  + plot_layout(heights = c(3, 1))

p_tcga_early <- p_tcga_early + labs(tag = "C")
p_geo_early <- p_geo_early + labs(tag = "D")
p_tcga_advanced <- p_tcga_advanced + labs(tag = "E")
p_geo_advanced <- p_geo_advanced + labs(tag = "F")

p_figure_1 <- (p_km_tcga_full | p_km_geo_full) / (p_tcga_early | p_geo_early) / (p_tcga_advanced | p_geo_advanced) +
  plot_layout(heights = c(8, 4, 4)) &
  theme(plot.tag = element_markdown(size = 9, family = "Arial", face = "bold"))

save_plot(
  p_figure_1, 
  "_Figure_KM_stage.pdf", 
  width = 160, 
  height = 150,
  units = "mm"
)