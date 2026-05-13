source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)

draw_forest_plot <- function(data, cfg = list()) {
  default_cfg <- list(
    title = NULL,
    color = "#D55E00",
    font_family = "times",

    size_text = 3,
    size_header = 3,
    size_axis_text = 9,
    size_axis_title = 9,
    size_plot_title = 9,
    size_point = 3,
    x_limit = c(0.01, 200),
    hr_pos = 20,
    p_pos = 120
  )
  
  cfg <- modifyList(default_cfg, cfg)
  
  if (cfg$color == "red")  cfg$color <- "#D55E00"
  if (cfg$color == "blue") cfg$color <- "#0072B2"

  plot_data <- data |>
    mutate(
      term_label = case_when(
        str_detect(term, "FAM117A") ~ "<i>FAM117A</i> (High vs. Low)",
        str_detect(term, "KRAS")    ~ "<i>KRAS</i> (Mut vs. WT)",
        str_detect(term, "EGFR")    ~ "<i>EGFR</i> (Mut vs. WT)",
        str_detect(term, "TP53")    ~ "<i>TP53</i> (Mut vs. WT)",
        str_detect(term, "Gender")  ~ "Gender (Female vs. Male)",
        str_detect(term, "Stage IV")| str_detect(term, "StageIV") ~ "Stage IV (vs. I)",
        str_detect(term, "Stage III")| str_detect(term, "StageIII")~ "Stage III (vs. I)",
        str_detect(term, "Stage II") | str_detect(term, "StageII") ~ "Stage II (vs. I)",
        term == "Age" ~ "Age (per year)",
        TRUE ~ term
      ),
      sort_priority = case_when(
        str_detect(term, "FAM117A") ~ 1,
        str_detect(term, "KRAS") ~ 2,
        str_detect(term, "EGFR") ~ 3,
        str_detect(term, "TP53") ~ 4,
        str_detect(term, "Age") ~ 5,
        str_detect(term, "Gender") ~ 6,
        str_detect(term, "Stage II$") ~ 7, 
        str_detect(term, "Stage III$") ~ 8,
        str_detect(term, "Stage IV$") ~ 9,
        TRUE ~ 10
      ),
      hr_ci = sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high),
      p_val = ifelse(p.value < 0.001, "< 0.001", sprintf("%.3f", p.value))
    ) |>
    arrange(desc(sort_priority)) |>
    mutate(y_idx = row_number())

  p <- ggplot(plot_data, aes(y = y_idx)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "#999999") +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), 
      height = 0.2, color = cfg$color, linewidth = 0.6) +
    geom_point(aes(x = estimate), shape = 18, size = cfg$size_point, color = cfg$color) +
    
    geom_richtext(aes(x = 0.01, label = term_label), 
      hjust = 0, family = cfg$font_family, size = cfg$size_text,
      fill = NA, label.color = NA, label.padding = unit(c(0, 0, 0, 0), "pt")) +
    geom_text(aes(x = cfg$hr_pos, label = hr_ci), hjust = 0.5, family = cfg$font_family, size = cfg$size_text) +
    geom_text(aes(x = cfg$p_pos, label = p_val), hjust = 0.5, family = cfg$font_family, size = cfg$size_text) +
    
    annotate("text", x = 0.01, y = max(plot_data$y_idx) + 1, label = "Variable", 
      hjust = 0, family = cfg$font_family, size = cfg$size_header) +
    annotate("text", x = cfg$hr_pos, y = max(plot_data$y_idx) + 1, label = "HR (95% CI)", 
      hjust = 0.5, family = cfg$font_family, size = cfg$size_header) +
    annotate("text", x = cfg$p_pos, y = max(plot_data$y_idx) + 1, label = "P Value", 
      hjust = 0.5, family = cfg$font_family, size = cfg$size_header) +

    scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 4, 8), labels = c("0.1", "0.2", "0.5", "1", "2", "4", "8"), limits = cfg$x_limit) +
    scale_y_continuous(limits = c(0.5, max(plot_data$y_idx) + 1.5)) +
    labs(x = "Hazard Ratio (Log Scale)", title = cfg$title) +
    theme_classic() +
    theme(
      text = element_text(family = "times", size = 9),
      axis.text.x = element_text(color = "black", size = cfg$size_axis_text),
      axis.text.y = element_blank(),
      axis.title.x = element_text(color = "black", size = cfg$size_axis_title),
      axis.title.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
    )
  # save_plot(
  #   p, 
  #   glue("__Cox_Forest_{paste(vars_selected, collapse = '_')}.pdf"), 
  #   width = 170, 
  #   height = 120,
  #   units = "mm"
  # )
  return(p)
}