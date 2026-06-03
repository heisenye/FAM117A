library(yaml)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)
library(glue)
source("scripts/utils.R")
source("scripts/plot_style.R")
source("scripts/KM.R")
source("scripts/ROC.R")

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))
cli_alert_success("Data loaded successfully. Total sample count: {.val {nrow(df_tcga_ready)}}")

df_geo_ready <- readRDS(glue("{processed_data_dir}/geo_luad_ready.rds"))
cli_alert_success("Data loaded successfully. Total sample count: {.val {nrow(df_geo_ready)}}")


roc_tcga <- draw_model_timeROC(
  data = df_tcga_ready,
  model_list = list(
    Surv(OS.time, OS) ~ FAM117A,
    Surv(OS.time, OS) ~ Age + Gender + Stage,
    Surv(OS.time, OS) ~ Age + Gender + Stage + FAM117A
  ),
  model_names = c(
    "<i>FAM117A</i>",
    "Clinical",
    "Clinical + <i>FAM117A</i>"
  ),
  cfg = list(
    title = "TCGA-LUAD"
  )
)

roc_geo <- draw_model_timeROC(
  data = df_geo_ready,
  model_list = list(
    Surv(OS.time, OS) ~ FAM117A,
    Surv(OS.time, OS) ~ Age + Gender + Stage,
    Surv(OS.time, OS) ~ Age + Gender + Stage + FAM117A
  ),
  model_names = c(
    "<i>FAM117A</i>",
    "Clinical",
    "Clinical + <i>FAM117A</i>"
  ),
  cfg = list(
    title = "GSE68465"
  )
)

p_roc_tcga <- roc_tcga$plot
df_auc_tcga <- roc_tcga$auc

p_roc_geo <- roc_geo$plot
df_auc_geo <- roc_geo$auc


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

# p_roc_tcga <- p_roc_tcga + labs(tag = "C")
# p_roc_geo  <- p_roc_geo  + labs(tag = "D")

p_km_tcga_full <- p_tcga$plot / p_tcga$table + plot_layout(heights = c(3, 1))
p_km_geo_full  <- p_geo$plot  / p_geo$table  + plot_layout(heights = c(3, 1))

p_figure_1 <- (p_km_tcga_full | p_km_geo_full) &
  theme(plot.tag = element_markdown(size = 9, family = "Arial", face = "bold"))

save_plot(
  p_figure_1, 
  "_Figure_KM_ROC.pdf", 
  width = 160, 
  height = 80,
  units = "mm"
)
# p_roc_tcga <- draw_roc_plot(
#   df_tcga_ready,
#   cfg = list(title = "TCGA-LUAD")
# )
# p_roc_geo  <- draw_roc_plot(
#   df_geo_ready,
#   cfg = list(title = "GSE68465")
# )

# p_tcga$plot <- p_tcga$plot + labs(tag = "A")
# p_geo$plot  <- p_geo$plot  + labs(tag = "B")

# p_roc_tcga <- p_roc_tcga + labs(tag = "C")
# p_roc_geo  <- p_roc_geo  + labs(tag = "D")

# p_km_tcga_full <- p_tcga$plot / p_tcga$table + plot_layout(heights = c(3, 1))
# p_km_geo_full  <- p_geo$plot  / p_geo$table  + plot_layout(heights = c(3, 1))

# p_figure_1 <- (p_km_tcga_full | p_km_geo_full) / (p_roc_tcga | p_roc_geo) +
#   plot_layout(
#     heights = c(1.2, 1),
#   ) &
#   theme(
#     plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
#   )

p_roc <- p_roc_tcga / p_roc_geo +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
  )
save_plot(
  p_roc, 
  "_Figure_ROC.pdf", 
  width = 160, 
  height = 100,
  units = "mm"
)
# save_plot(
#   p_roc_tcga, 
#   "_Figure_ROC_TCGA.pdf", 
#   width = 160, 
#   height = 60,
#   units = "mm"
# )

# save_plot(
#   p_roc_geo, 
#   "_Figure_ROC_GEO.pdf", 
#   width = 160, 
#   height = 60,
#   units = "mm"
# )

# save_plot(
#   p_figure_1, 
#   "_Figure_KM_ROC.pdf", 
#   width = 160, 
#   height = 145,
#   units = "mm"
# )
