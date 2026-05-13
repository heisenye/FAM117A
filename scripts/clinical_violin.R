source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)

draw_clinical_plot <- function(data, clinical_var, cfg = list()) {
  gene_var <- select_it(data)
  
  default_cfg <- list(
    title = "TCGA-LUAD",
    color_palette = c("#0072B2", "#D55E00", "#009E73", "#F0E442"),
    font_family = "times",

    size_stat = 3,
    size_axis_text = 9,
    size_axis_title = 9,
    size_plot_title = 9,

    violin_fill = "white",
    violin_alpha = 0.5,
    p_y_mult = 1.1,

    width = 85,
    height = 90,
    save_file = FALSE
  )

  cfg <- modifyList(default_cfg, cfg)
  
  plot_data <- data |>
    filter(!is.na(!!sym(clinical_var))) |>
    filter(!!sym(clinical_var) != "") |>
    mutate(!!sym(clinical_var) := as.factor(!!sym(clinical_var)))
  max_y <- max(plot_data[[gene_var]], na.rm = TRUE)

  p <- ggboxplot(
    plot_data, 
    x = clinical_var, 
    y = gene_var,
    fill = clinical_var,
    palette = cfg$color_palette,
    add = "violin",
    add.params = list(fill = cfg$violin_fill, alpha = cfg$violin_alpha),
    trim = TRUE
  ) +
  stat_compare_means(
    label.y = max_y * cfg$p_y_mult,
    size = cfg$size_stat,       
    family = cfg$font_family    
  ) + 
  labs(
    title = cfg$title,
    y = glue("*{gene_var}* Expression"),
    x = clinical_var
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times"),
    plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
    axis.text = element_text(color = "black", size = cfg$size_axis_text),
    
    axis.title.x = element_markdown(color = "black", size = cfg$size_axis_title),
    axis.title.y = element_markdown(color = "black", size = cfg$size_axis_title),
    
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10) 
  )
  
  if (cfg$save_file) {
    save_plot(
      p, 
      glue("__Clinical_{clinical_var}_{gene_var}.pdf"), 
      width = cfg$width, 
      height = cfg$height,
      units = "mm"
    )
  }
  
  return(p)
}
