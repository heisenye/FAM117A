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

df_tcga_cox <- df_tcga_ready |>
  inner_join(
    df_tcga_mut,
    by = "sample"
  ) |>
  dplyr::select(
    all_of(target_genes),
    all_of(target_genes_mut),
    OS.time,
    OS,
    Age,
    Gender,
    Stage,
  )

tcga_cut <- surv_cutpoint(
  df_tcga_cox,
  time = "OS.time",
  event = "OS",
  variables = target_genes
)

df_tcga_cat <- df_tcga_cox |>
  mutate(
    across(
      all_of(target_genes),
      \(x) {
        res <- ifelse(
          x < tcga_cut$cutpoint[cur_column(), "cutpoint"],
          "Low",
          "High"
        )
        factor(res, levels = c("Low", "High"))
      }
    )
  ) |>
  as.data.frame()

# df_geo_cox <- df_geo_ready |>
#   dplyr::select(
#     all_of(target_genes),
#     OS.time,
#     OS,
#     Age,
#     Gender,
#     Stage
#   )

# geo_cut <- surv_cutpoint(
#   df_geo_cox,
#   time = "OS.time",
#   event = "OS",
#   variables = target_genes
# )

# df_geo_cat <- df_geo_cox |>
#   mutate(
#     across(
#       all_of(target_genes),
#       \(x) {
#         res <- ifelse(
#           x < geo_cut$cutpoint[cur_column(), "cutpoint"],
#           "Low",
#           "High"
#         )
#         factor(res, levels = c("Low", "High"))
#       }
#     )
#   ) |>
#   as.data.frame()

# geo_vars_candidate <- setdiff(
#   colnames(df_geo_cat),
#   c("OS", "OS.time", "sample")
# )

# geo_vars_selected <- select.list(
#   choices = geo_vars_candidate,
#   preselect = NULL,
#   multiple = TRUE,
#   title = "Select variables for the Cox model"
# )

vars_candidate <- setdiff(
  colnames(df_tcga_cat),
  c("OS", "OS.time", "sample")
)

vars_selected <- select.list(
  choices = vars_candidate,
  preselect = NULL,
  multiple = TRUE,
  title = "Select variables for the Cox model"
)

if (length(vars_selected) == 0) {
  cli_abort("No variables selected. Please select at least one variable.")
}

tcga_cox_multi_formula <- as.formula(
  paste("Surv(OS.time, OS) ~", paste(vars_selected, collapse = " +"))
)

tcga_cox_multi_fit <- coxph(tcga_cox_multi_formula, data = df_tcga_cat)


stats_raw <- tidy(tcga_cox_multi_fit, exponentiate = TRUE, conf.int = TRUE)
stats_raw_uni <- map_dfr(vars_selected, function(var) {
  formula_uni <- as.formula(paste("Surv(OS.time, OS) ~", var))
  fit_uni <- coxph(formula_uni, data = df_tcga_cat)
  tidy(fit_uni, exponentiate = TRUE, conf.int = TRUE)
})

p_tcga_multi <- draw_forest_plot(
  stats_raw,
  cfg = list(
    title = "TCGA-LUAD Multivariate Cox"
  )
)

p_tcga_uni <- draw_forest_plot(
  stats_raw_uni,
  cfg = list(
    title = "TCGA-LUAD Univariate Cox",
    color = "#0072B2"
  )
)

p_stage_tcga <- draw_clinical_plot(
  df_tcga_ready, 
  "Stage", 
  cfg = list(cohort_type = "TCGA-LUAD")
)

p_stage_geo <- draw_clinical_plot(
  df_geo_ready, 
  "Stage", 
  cfg = list(cohort_type = "GEO")
)

p_combined <- p_tcga_uni / p_tcga_multi / (p_stage_tcga | p_stage_geo) +
  plot_layout(
    heights = c(1.2,1.2, 1.05),
  ) +
  plot_annotation(
    tag_levels = 'a',
    tag_prefix = '(',
    tag_suffix = ')',
  ) &
  theme(
    plot.tag = element_text(size = 9, family = "times")
  )

save_plot(
  p_combined, 
  "Figure_Clinical_and_Forest.pdf", 
  width = 160, 
  height = 200,
  units = "mm"
)
