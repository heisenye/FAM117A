source("scripts/utils.R")
source("scripts/plot_style.R")
source("scripts/Cox.R")
source("scripts/clinical_violin.R")
library(yaml)
library(cli)
library(tidyverse)
library(ggplot2)
library(ggtext)
library(ggpubr)
library(survival)
library(survminer)
library(broom)
library(patchwork)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path
target_genes <- config$target_genes
target_genes_mut <- config$target_genes_mut

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))
df_tcga_mut <- readRDS(glue("{processed_data_dir}/tcga_luad_mut.rds"))
cli_alert_success("Data loaded successfully. Total sample count: {.val {nrow(df_tcga_ready)}}")

df_geo_ready <- readRDS(glue("{processed_data_dir}/geo_luad_ready.rds"))

target_gene = select_it(target_genes)

# ============================================================
# 1. Define model variables
# ============================================================

clinical_vars <- c("Age", "Gender", "Stage")

tcga_model_vars <- c(
  target_gene,
  target_genes_mut,
  clinical_vars
)

geo_model_vars <- c(
  target_gene,
  clinical_vars
)

tcga_gene_group_method <- "median"
geo_gene_group_method  <- "median"


# ============================================================
# 2. Helper functions
# ============================================================

standardize_clinical_vars <- function(df, mutation_vars = NULL) {
  df <- as.data.frame(df)

  if (!is.null(mutation_vars)) {
    mutation_vars <- intersect(mutation_vars, colnames(df))

    for (m in mutation_vars) {
      df[[m]] <- factor(df[[m]])

      if ("WT" %in% levels(df[[m]])) {
        df[[m]] <- relevel(df[[m]], ref = "WT")
      }
    }
  }

  df
}


make_gene_group <- function(df, genes, method = c("surv_cutpoint", "median")) {
  method <- match.arg(method)
  genes <- intersect(genes, colnames(df))

  if (length(genes) == 0) {
    return(df)
  }

  df_out <- as.data.frame(df)

  if (method == "surv_cutpoint") {
    cut_df <- df_out |>
      dplyr::select(OS.time, OS, all_of(genes)) |>
      tidyr::drop_na()

    gene_cut <- surv_cutpoint(
      cut_df,
      time = "OS.time",
      event = "OS",
      variables = genes
    )

    cut_tbl <- gene_cut$cutpoint |>
      tibble::rownames_to_column("gene")

    for (g in genes) {
      cp <- cut_tbl |>
        dplyr::filter(gene == g) |>
        dplyr::pull(cutpoint)

      df_out[[g]] <- ifelse(
        df_out[[g]] < cp,
        "Low",
        "High"
      )

      df_out[[g]] <- factor(df_out[[g]], levels = c("Low", "High"))
    }
  }

  if (method == "median") {
    for (g in genes) {
      cp <- median(df_out[[g]], na.rm = TRUE)

      df_out[[g]] <- ifelse(
        df_out[[g]] < cp,
        "Low",
        "High"
      )

      df_out[[g]] <- factor(df_out[[g]], levels = c("Low", "High"))
    }
  }

  df_out
}


fit_cox_and_draw <- function(df, vars, cohort_name, uni_color = "#0072B2", multi_color = "#D55E00") {
  vars <- intersect(vars, colnames(df))

  if (length(vars) == 0) {
    cli_abort("{cohort_name}: no available variables for Cox model.")
  }

  model_df <- df |>
    dplyr::select(OS.time, OS, all_of(vars)) |>
    tidyr::drop_na()

  cli_alert_info("{cohort_name}: Cox model sample count = {.val {nrow(model_df)}}")
  cli_alert_info("{cohort_name}: Cox variables = {.val {paste(vars, collapse = ', ')}}")

  # Multivariate Cox
  multi_formula <- reformulate(
    termlabels = vars,
    response = "Surv(OS.time, OS)"
  )

  multi_fit <- coxph(multi_formula, data = model_df)

  stats_multi <- broom::tidy(
    multi_fit,
    exponentiate = TRUE,
    conf.int = TRUE
  )

  # Univariate Cox
  stats_uni <- purrr::map_dfr(vars, function(var) {
    uni_formula <- reformulate(
      termlabels = var,
      response = "Surv(OS.time, OS)"
    )

    uni_fit <- coxph(uni_formula, data = model_df)

    broom::tidy(
      uni_fit,
      exponentiate = TRUE,
      conf.int = TRUE
    )
  })

  p_uni <- draw_forest_plot(
    stats_uni,
    cfg = list(
      title = paste0(cohort_name, " Univariate Cox"),
      color = uni_color
    )
  )

  p_multi <- draw_forest_plot(
    stats_multi,
    cfg = list(
      title = paste0(cohort_name, " Multivariate Cox"),
      color = multi_color
    )
  )

  list(
    stats_uni = stats_uni,
    stats_multi = stats_multi,
    p_uni = p_uni,
    p_multi = p_multi,
    model_df = model_df
  )
}


# ============================================================
# 3. Prepare TCGA Cox data
# ============================================================

df_tcga_cox <- df_tcga_ready |>
  inner_join(
    df_tcga_mut,
    by = "sample"
  ) |>
  dplyr::select(
    any_of(c(
      "sample",
      target_gene,
      target_genes_mut,
      "OS.time",
      "OS",
      clinical_vars
    ))
  ) |>
  standardize_clinical_vars(
    mutation_vars = target_genes_mut
  )

df_tcga_cat <- make_gene_group(
  df_tcga_cox,
  genes = target_gene,
  method = tcga_gene_group_method
)


# ============================================================
# 4. Prepare GEO Cox data
# ============================================================

df_geo_cox <- df_geo_ready |>
  dplyr::select(
    any_of(c(
      "sample",
      target_gene,
      "OS.time",
      "OS",
      clinical_vars
    ))
  ) |>
  standardize_clinical_vars(
    mutation_vars = NULL
  ) |>
  drop_na(
    OS,
    OS.time
  )

df_geo_cat <- make_gene_group(
  df_geo_cox,
  genes = target_gene,
  method = geo_gene_group_method
)


# ============================================================
# 5. Fit Cox models
# ============================================================

tcga_res <- fit_cox_and_draw(
  df = df_tcga_cat,
  vars = tcga_model_vars,
  cohort_name = "TCGA-LUAD",
  uni_color = "#0072B2",
  multi_color = "#D55E00"
)

geo_res <- fit_cox_and_draw(
  df = df_geo_cat,
  vars = geo_model_vars,
  cohort_name = "GSE68465",
  uni_color = "#0072B2",
  multi_color = "#D55E00"
)

p_tcga_uni <- tcga_res$p_uni
p_tcga_multi <- tcga_res$p_multi

p_geo_uni <- geo_res$p_uni
p_geo_multi <- geo_res$p_multi

# p_tcga <- p_tcga_uni / p_tcga_multi +
#   plot_annotation(
#     tag_levels = "A"
#   ) &
#   theme(
#     plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
#   )

# p_geo <- p_geo_uni / p_geo_multi +
#   plot_annotation(
#     tag_levels = "A"
#   ) &
#   theme(
#     plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
#   )
row1 <- plot_spacer() |( p_tcga_uni / p_tcga_multi) | plot_spacer()
row2 <- plot_spacer() | (p_geo_uni / p_geo_multi) | plot_spacer()

row1 <- row1 + plot_layout(widths = c(0.15, 1, 0.15))
row2 <- row2 + plot_layout(widths = c(0.15, 1, 0.15))

p_combined_cox <- row1 / row2 +
  plot_annotation(
    tag_levels = "A"
  ) + 
  plot_layout(heights = c(10, 6.5)) &
  theme(
    plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
  )

# p_combined_cox <- (p_tcga_uni | p_tcga_multi) / (p_geo_uni | p_geo_multi) +
#   plot_annotation(
#     tag_levels = "A"
#   ) + 
#   plot_layout(heights = c(10, 6)) &
#   theme(
#     plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
#   )

save_plot(
  p_combined_cox,
  "Figure_2C.pdf",
  width = 160,
  height = 200,
  units = "mm"
)

# save_plot(
#   p_tcga,
#   "Figure_2A.pdf",
#   width = 160,
#   height = 105,
#   units = "mm"
# )

# save_plot(
#   p_geo,
#   "Figure_2B.pdf",
#   width = 160,
#   height = 75,
#   units = "mm"
# )

# ============================================================
# 6. Clinical violin plots
# ============================================================

# p_stage_tcga <- draw_clinical_plot(
#   df_tcga_ready,
#   "Stage",
#   cfg = list(cohort_type = "TCGA-LUAD")
# )

# p_stage_geo <- draw_clinical_plot(
#   df_geo_ready,
#   "Stage",
#   cfg = list(cohort_type = "GEO")
# )

# save_plot(
#   p_geo_multi,
#   "Figure_2A.pdf",
#   width = 80,
#   height = 80,
#   units = "mm"
# )
# ============================================================
# 7. Combine plots
# ============================================================

# p_combined <-
#   (
#     (p_tcga_uni / p_tcga_multi) |
#       (p_geo_uni / p_geo_multi)
#   ) /
#   (
#     p_stage_tcga | p_stage_geo
#   ) +
#   plot_layout(
#     heights = c(2.4, 1.05)
#   ) +
#   plot_annotation(
#     tag_levels = "a",
#     tag_prefix = "(",
#     tag_suffix = ")"
#   ) &
#   theme(
#     plot.tag = element_text(size = 9, family = "times")
#   )


# save_plot(
#   p_combined,
#   "Figure_Clinical_and_Forest_TCGA_GEO.pdf",
#   width = 220,
#   height = 220,
#   units = "mm"
# )