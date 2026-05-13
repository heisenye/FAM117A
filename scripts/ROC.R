source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(rlang)
library(tidyverse, quietly = TRUE)
library(ggplot2)
library(ggtext)
library(glue)
library(timeROC)

draw_roc_plot <- function(
  data, 
  cfg = list()
) {
  default_cfg <- list(
    title = NULL,
    cohort_type = "Cohort",
    time_type = "months",
    times = c(12, 36, 60),
    time_labels = c("1-Year", "3-Year", "5-Year"),
    
    size_plot_title = 9,
    size_axis_title = 9,
    size_axis_text  = 9,
    size_legend_text = 9,
    line_width = 0.8,
    
    color_palette = c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00")
  )
  
  cfg <- modifyList(default_cfg, cfg)
  var <- select_it(data)
  
  plot_data <- data[!is.na(data[[var]]) & !is.na(data$OS.time) & !is.na(data$OS), ]
  
  if (cfg$time_type == "days") {
    plot_data$OS.time <- plot_data$OS.time / 30.4375
  }
  
  res_roc <- timeROC(
    T = plot_data$OS.time,
    delta = plot_data$OS,
    marker = -plot_data[[var]], 
    cause = 1,
    weighting = "marginal", 
    times = cfg$times,  
    iid = TRUE
  )
  
  plot_list <- lapply(seq_along(cfg$times), function(i) {
    auc_val <- sprintf('%.2f', res_roc$AUC[i]) 
    
    data.frame(
      FP = res_roc$FP[, i],
      TP = res_roc$TP[, i],
      Time = paste0(cfg$time_labels[i], " (AUC = ", auc_val, ")")
    )
  })
  df_roc <- do.call(rbind, plot_list)
  
  p <- ggplot(df_roc, aes(x = FP, y = TP, color = Time)) +
    geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dashed", linewidth = 0.5) +
    geom_line(linewidth = cfg$line_width) +
    scale_color_manual(values = cfg$color_palette) +
    labs(
      title = cfg$title,
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    theme_classic() +
    theme(
      text = element_text(family = "times"),
      plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
      axis.title.x = element_text(size = cfg$size_axis_title),
      axis.title.y = element_text(size = cfg$size_axis_title),
      axis.text = element_text(color = "black", size = cfg$size_axis_text),
      
      legend.title = element_blank(),
      legend.text = element_text(size = cfg$size_legend_text),
   
      legend.position = c(0.65, 0.20), 
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      legend.key.size = unit(0.5, "cm")
    )
  
  return(p)
}