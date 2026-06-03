source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(rlang)
library(tidyverse, quietly = TRUE)
library(ggplot2)
library(ggtext)
library(glue)
library(timeROC)

draw_model_timeROC <- function(
  data,
  model_list,
  model_names,
  cfg = list()
) {

  default_cfg <- list(
    title = NULL,
    time_type = "months",
    times = c(12, 36, 60),
    time_labels = c("1-Year", "3-Year", "5-Year"),
    line_width = 0.5,
    size_plot_title = 9,
    size_axis_title = 9,
    size_axis_text = 9,
    size_legend_text = 9,
    color_palette = c("#D55E00", "#0072B2", "#009E73", "#CC79A7")
  )

  cfg <- modifyList(default_cfg, cfg)

  if (length(model_list) != length(model_names)) {
    stop("model_list 和 model_names 长度必须一致")
  }

  plot_data <- data

  if (cfg$time_type == "days") {
    plot_data$OS.time <- plot_data$OS.time / 30.4375
  }

  roc_data_list <- list()
  auc_list <- list()

  for (i in seq_along(model_list)) {
    formula_i <- model_list[[i]]
    model_name_i <- model_names[i]

    vars_i <- all.vars(formula_i)

    model_df <- plot_data |>
      dplyr::select(all_of(vars_i)) |>
      tidyr::drop_na()

    fit_i <- survival::coxph(formula_i, data = model_df)

    model_df$risk_score <- predict(fit_i, type = "lp")

    roc_i <- timeROC(
      T = model_df$OS.time,
      delta = model_df$OS,
      marker = model_df$risk_score,
      cause = 1,
      weighting = "marginal",
      times = cfg$times,
      iid = TRUE
    )

    auc_i <- tibble(
      Model = model_name_i,
      Time = cfg$time_labels,
      AUC = as.numeric(roc_i$AUC),
      N = nrow(model_df)
    )

    auc_list[[i]] <- auc_i

    roc_data_i <- purrr::map_dfr(seq_along(cfg$times), function(j) {
      tibble(
        FP = roc_i$FP[, j],
        TP = roc_i$TP[, j],
        Time = cfg$time_labels[j],
        Model = model_name_i,
        AUC = roc_i$AUC[j],
        Legend = paste0(model_name_i, " (AUC=", sprintf("%.2f", roc_i$AUC[j]), ")")
      )
    })

    roc_data_list[[i]] <- roc_data_i
  }

df_roc <- bind_rows(roc_data_list)
df_auc <- bind_rows(auc_list)

df_label <- df_auc |>
  group_by(Time) |>
  arrange(Model, .by_group = TRUE) |>
  mutate(
    label = paste0(Model, ": AUC=", sprintf("%.2f", AUC)),
    x = 0.28,
    y = 0.22 - 0.1 * (row_number() - 1)
  ) |>
  ungroup()

p <- ggplot(df_roc, aes(x = FP, y = TP, color = Model)) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = "grey60",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_line(linewidth = cfg$line_width) +
  facet_wrap(~ Time, nrow = 1) +
  ggtext::geom_richtext(
    data = df_label,
    aes(x = x, y = y, label = label, color = Model),
    inherit.aes = FALSE,
    hjust = 0,
    size = 2.1,
    family = "times",
    fill = NA,
    label.color = NA,
    label.padding = grid::unit(c(0, 0, 0, 0), "pt")
  ) +
  scale_color_manual(
    values = cfg$color_palette[seq_along(unique(df_roc$Model))]
  ) +
  labs(
    title = cfg$title,
    x = "1 - Specificity",
    y = "Sensitivity"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times"),
    plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
    axis.title = element_text(size = cfg$size_axis_title),
    axis.text = element_text(color = "black", size = cfg$size_axis_text),
    strip.background = element_blank(),
    strip.text = element_text(size = cfg$size_axis_text),
    legend.title = element_blank(),
    legend.text = element_text(size = cfg$size_legend_text),
    legend.position = "none",
  )

return(list(
  plot = p,
  auc = df_auc
))
}

# draw_roc_plot <- function(
#   data, 
#   cfg = list()
# ) {
#   default_cfg <- list(
#     title = NULL,
#     cohort_type = "Cohort",
#     time_type = "months",
#     times = c(12, 36, 60),
#     time_labels = c("1-Year", "3-Year", "5-Year"),
    
#     size_plot_title = 9,
#     size_axis_title = 9,
#     size_axis_text  = 9,
#     size_legend_text = 9,
#     line_width = 0.8,
    
#     color_palette = c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00")
#   )
  
#   cfg <- modifyList(default_cfg, cfg)
#   var <- select_it(data)
  
#   plot_data <- data[!is.na(data[[var]]) & !is.na(data$OS.time) & !is.na(data$OS), ]
  
#   if (cfg$time_type == "days") {
#     plot_data$OS.time <- plot_data$OS.time / 30.4375
#   }
  
#   res_roc <- timeROC(
#     T = plot_data$OS.time,
#     delta = plot_data$OS,
#     marker = -plot_data[[var]], 
#     cause = 1,
#     weighting = "marginal", 
#     times = cfg$times,  
#     iid = TRUE
#   )
  
#   plot_list <- lapply(seq_along(cfg$times), function(i) {
#     auc_val <- sprintf('%.2f', res_roc$AUC[i]) 
    
#     data.frame(
#       FP = res_roc$FP[, i],
#       TP = res_roc$TP[, i],
#       Time = paste0(cfg$time_labels[i], " (AUC = ", auc_val, ")")
#     )
#   })
#   df_roc <- do.call(rbind, plot_list)
  
#   p <- ggplot(df_roc, aes(x = FP, y = TP, color = Time)) +
#     geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dashed", linewidth = 0.5) +
#     geom_line(linewidth = cfg$line_width) +
#     scale_color_manual(values = cfg$color_palette) +
#     labs(
#       title = cfg$title,
#       x = "1 - Specificity (False Positive Rate)",
#       y = "Sensitivity (True Positive Rate)"
#     ) +
#     theme_classic() +
#     theme(
#       text = element_text(family = "times"),
#       plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
#       axis.title.x = element_text(size = cfg$size_axis_title),
#       axis.title.y = element_text(size = cfg$size_axis_title),
#       axis.text = element_text(color = "black", size = cfg$size_axis_text),
      
#       legend.title = element_blank(),
#       legend.text = element_text(size = cfg$size_legend_text),
   
#       legend.position = c(0.65, 0.20), 
#       legend.background = element_rect(fill = "transparent", color = NA),
#       legend.key = element_rect(fill = "transparent", color = NA),
#       legend.key.size = unit(0.5, "cm")
#     )
  
#   return(p)
# }