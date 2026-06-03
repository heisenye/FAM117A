source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(rlang)
library(tidyverse, quietly = TRUE)
library(ggplot2)
library(ggtext)
library(patchwork)
library(survminer)
library(survival)
library(broom)
library(glue)
library(ggpubr)

draw_km_plot <- function(
  data,
  cfg = list()
) {
  defalut_cfg <- list(
    title = NULL,
    time_type = "months",
    cutpoint = "median",
    is_gene = FALSE,

    size_plot_title = 9,
    size_axis_title = 9,
    size_axis_text = 9,
    size_legend_title = 9,
    size_legend_text = 9,

    size_risk_table = 3,
    size_pval_text = 3,
    size_censor_dot = 3,
    size_curve = 0.8
  )
  update_geom_defaults("text", list(family = "times", size = 3))

  cfg <- modifyList(defalut_cfg, cfg)
  var <- select_it(data)
  var_values <- data[[var]]
  if (cfg$is_gene) {
    var_name <- glue("*{var}*")
  } else {
    var_name <- var
  }
  if (is.numeric(var_values)) {
    if (cfg$cutpoint == "best") {
      cut <- surv_cutpoint(
        data,
        time = "OS.time",
        event = "OS",
        variables = var
      )
      plot_data <- surv_categorize(cut)
      plot_data[[var]] <- factor(plot_data[[var]], levels = c("low", "high"))
    } else if (cfg$cutpoint == "median") {
      plot_data <- data |>
        dplyr::mutate(
          !!sym(var) := ifelse(
            !!sym(var) < median(!!sym(var), na.rm = TRUE),
            "Low",
            "High"
          ),
          !!sym(var) := factor(!!sym(var), levels = c("Low", "High"))
        ) |>
        dplyr::select(tidyselect::all_of(var), "OS.time", "OS")
    }
  } else {
    plot_data <- data
    plot_data[[var]] <- as.factor(plot_data[[var]])
  }

  if (cfg$time_type == "days") {
    plot_data$OS.time <- plot_data$OS.time / 30.4375
  }

  formula_km <- as.formula(paste("Surv(OS.time, OS) ~", var))

  fit_km <- surv_fit(formula_km, data = plot_data)
  sd <- survdiff(formula_km, data = plot_data)
  p_val <- round(1 - pchisq(sd$chisq, length(sd$n) - 1), 3)
  p_text <- ifelse(
    p_val < 0.001, "P < 0.001", glue("P = {p_val}")
  )

  fit_cox <- coxph(formula_km, data = plot_data)
  fit_cox_df <- tidy(fit_cox, exponentiate = TRUE, conf.int = TRUE)

  hr_val <- round(fit_cox_df$estimate[1], 2)
  ci_low <- round(fit_cox_df$conf.low[1], 2)
  ci_high <- round(fit_cox_df$conf.high[1], 2)
  hr_text <- glue(
    "HR = {hr_val} ({ci_low} - {ci_high})"
  )
  combined_text <- glue("{p_text}\n{hr_text}")

  p <- ggsurvplot(
    fit_km,
    data = plot_data,
    size = cfg$size_curve,
    legend.title = var_name,
    legend.labs = sub("^[^=]*=", "", names(fit_km$strata)),
    title = cfg$title,
    xlab = "Time (months)",
    ylab = "Survival Probability",

    font.family = "times",
    pval = combined_text,
    pval.size = cfg$size_pval_text,
    pval.coord = c(0, 0.2),
    conf.int = FALSE,
    censor = TRUE,
    censor.size = cfg$size_censor_dot,

    risk.table = TRUE,
    risk.table.height = 0.25,
    risk.table.title = "",
    risk.table.y.text = TRUE,
    risk.table.y.text.col = TRUE,
    risk.table.col = "strata",
    fontsize = cfg$size_risk_table,

    palette = c("#0072B2", "#D55E00"),
    ggtheme = theme_classic() +
      theme(
        text = element_text(family = "times", color = "black"),
        axis.title = element_text(size = cfg$size_axis_title),
        axis.text = element_text(size = cfg$size_axis_text),
        plot.title = element_markdown(
          hjust = 0.5,
          size = cfg$size_plot_title,
          margin = margin(b = 0, unit = "pt")
        ),
        legend.position = "top",
        legend.title = element_markdown(size = cfg$size_legend_title),
        legend.text = element_text(size = cfg$size_legend_text),

        legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
        legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
        legend.box.spacing = unit(0, "pt"),
        legend.spacing.y = unit(0, "pt"),
        plot.tag = element_markdown(),
      )
  )

  p$table <- p$table + theme(
    axis.title.x = element_text(color = "transparent"),
    axis.title.y = element_text(color = "transparent"),
    axis.text.x = element_blank(),
    legend.position = "none"
  )
  p$table$theme$axis.text.y <- element_text(color = "transparent")
  return(p)
}
