source("scripts/utils.R")
source("scripts/plot_style.R")
library(yaml)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)

format_p_plot <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", sprintf("%.3f", p))
  )
}

get_group_p <- function(data, x_var, y_var, method = NULL) {
  data <- data |>
    dplyr::filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]]))

  n_group <- dplyr::n_distinct(data[[x_var]])

  if (is.null(method)) {
    method <- ifelse(n_group == 2, "wilcox.test", "kruskal.test")
  }

  test_formula <- stats::reformulate(x_var, response = y_var)

  if (method == "wilcox.test") {
    p_value <- wilcox.test(
      test_formula,
      data = data,
      exact = FALSE
    )$p.value
  } else if (method == "kruskal.test") {
    p_value <- kruskal.test(
      test_formula,
      data = data
    )$p.value
  } else {
    stop("stat_method must be 'wilcox.test' or 'kruskal.test'")
  }

  list(
    p_value = p_value,
    p_label = format_p_plot(p_value),
    method = method
  )
}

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
    p_y_mult = 1.08,

    width = 85,
    height = 90,
    save_file = FALSE,

    show_n = TRUE,
    stat_method = NULL
  )

  cfg <- modifyList(default_cfg, cfg)
  
  plot_data <- data |>
    filter(!is.na(.data[[clinical_var]])) |>
    filter(.data[[clinical_var]] != "") |>
    mutate(
      !!sym(clinical_var) := as.factor(.data[[clinical_var]])
    )

  n_group <- dplyr::n_distinct(plot_data[[clinical_var]])

  stat_method <- cfg$stat_method
  if (is.null(stat_method)) {
    stat_method <- ifelse(n_group == 2, "wilcox.test", "kruskal.test")
  }

  test_res <- get_group_p(
    plot_data,
    x_var = clinical_var,
    y_var = gene_var,
    method = stat_method
  )
  
  y_max <- max(plot_data[[gene_var]], na.rm = TRUE)
  y_min <- min(plot_data[[gene_var]], na.rm = TRUE)
  y_pos <- y_min + cfg$p_y_mult * (y_max - y_min)

  x_labels <- plot_data |>
    count(.data[[clinical_var]], name = "n") |>
    mutate(
      group = as.character(.data[[clinical_var]]),
      label = if (isTRUE(cfg$show_n)) {
        glue("{group}\n(n={n})")
      } else {
        group
      }
    ) |>
    dplyr::select(group, label) |>
    deframe()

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
    annotate(
      "text",
      x = (n_group + 1) / 2,
      y = y_pos,
      label = test_res$p_label,
      size = cfg$size_stat,
      family = cfg$font_family
    ) +
    scale_x_discrete(labels = x_labels) +
    labs(
      title = cfg$title,
      y = glue("*{gene_var}* Expression (log<sub>2</sub>)"),
      x = NULL
    ) +
    theme_classic() +
    theme(
      text = element_text(family = cfg$font_family),
      plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
      axis.text = element_text(color = "black", size = cfg$size_axis_text),
      axis.title.x = element_markdown(color = "black", size = cfg$size_axis_title),
      axis.title.y = element_markdown(color = "black", size = cfg$size_axis_title),
      legend.position = "none",
      plot.margin = margin(10, 10, 10, 10)
    )

  return(p)
}

draw_group_violin_plot <- function(
  data,
  x_var,
  y_var,
  cfg = list()
) {
  default_cfg <- list(
    title = NULL,
    y_title = NULL,
    x_title = NULL,
    color_palette = c("#0072B2", "#D55E00", "#009E73", "#F0E442"),
    font_family = "times",

    size_stat = 3,
    size_axis_text = 9,
    size_axis_title = 9,
    size_plot_title = 9,

    violin_fill = "white",
    violin_alpha = 0.5,
    p_y_mult = 1.08,
    show_n = TRUE,

    stat_method = NULL
  )

  cfg <- modifyList(default_cfg, cfg)

  plot_data <- data |>
    dplyr::filter(!is.na(.data[[x_var]]), !is.na(.data[[y_var]])) |>
    dplyr::mutate(
      !!rlang::sym(x_var) := as.factor(.data[[x_var]])
    )

  n_group <- dplyr::n_distinct(plot_data[[x_var]])

  stat_method <- cfg$stat_method
  if (is.null(stat_method)) {
    stat_method <- ifelse(n_group == 2, "wilcox.test", "kruskal.test")
  }

  test_res <- get_group_p(
    plot_data,
    x_var = x_var,
    y_var = y_var,
    method = stat_method
  )

  y_max <- max(plot_data[[y_var]], na.rm = TRUE)
  y_min <- min(plot_data[[y_var]], na.rm = TRUE)
  y_pos <- y_min + cfg$p_y_mult * (y_max - y_min)

  x_labels <- plot_data |>
    dplyr::count(.data[[x_var]], name = "n") |>
    dplyr::mutate(
      group = as.character(.data[[x_var]]),
      label = if (isTRUE(cfg$show_n)) {
        glue::glue("{group}\n(n={n})")
      } else {
        group
      }
    ) |>
    dplyr::select(group, label) |>
    tibble::deframe()

  p <- ggpubr::ggboxplot(
    plot_data,
    x = x_var,
    y = y_var,
    fill = x_var,
    palette = cfg$color_palette,
    add = "violin",
    add.params = list(
      fill = cfg$violin_fill,
      alpha = cfg$violin_alpha
    ),
    trim = TRUE
  ) +
    annotate(
      "text",
      x = (n_group + 1) / 2,
      y = y_pos,
      label = test_res$p_label,
      size = cfg$size_stat,
      family = cfg$font_family
    ) +
    scale_x_discrete(labels = x_labels) +
    labs(
      title = cfg$title,
      x = cfg$x_title,
      y = cfg$y_title
    ) +
    theme_classic() +
    theme(
      text = element_text(family = cfg$font_family, color = "black"),
      plot.title = element_text(hjust = 0.5, size = cfg$size_plot_title),
      axis.text = element_text(color = "black", size = cfg$size_axis_text),
      axis.title.x = element_markdown(color = "black", size = cfg$size_axis_title),
      axis.title.y = element_markdown(color = "black", size = cfg$size_axis_title),
      legend.position = "none",
      plot.margin = margin(10, 10, 10, 10)
    )

  return(p)
}

