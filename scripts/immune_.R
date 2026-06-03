source("scripts/plot_style.R")
source("scripts/utils.R")
source("scripts/Cox.R")

library(yaml)
library(IOBR)
library(tidyverse)
library(ggpubr)
library(ggtext)
library(glue)
library(patchwork)
library(broom)
library(survival)
library(patchwork)

config <- read_yaml("config.yaml")
target_gene_cols <- config$target_genes
processed_data_dir <- config$paths$processed_data_path

target_genes_mut <- config$target_genes_mut

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))
df_tcga_mut <- readRDS(glue("{processed_data_dir}/tcga_luad_mut.rds"))

target_gene <- select_it(target_gene_cols)

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))
mat_tcga_linear <- (2^mat_tcga_expr) - 1

estimate_cache_file <- glue("{processed_data_dir}/tme_estimate.rds")

if (file.exists(estimate_cache_file)) {
  df_estimate <- readRDS(estimate_cache_file)
} else {
  df_estimate <- deconvo_tme(
    eset = mat_tcga_linear,
    method = "estimate",
    arrays = FALSE
  )
  
  saveRDS(df_estimate, file = estimate_cache_file)
}

df_estimate_clean <- df_estimate |>
  rename_with(~ str_remove(.x, "_estimate$")) |>
  rename_with(~ str_remove(.x, "_ESTIMATE$")) |>
  dplyr::select(
    ID,
    any_of(c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity"))
  )

df_estimate_clean <- df_estimate_clean |>
  mutate(
    TumorPurity = cos(0.6049872018 + 0.0001467884 * ESTIMATEScore)
  )

df_gene <- tibble(
  ID = colnames(mat_tcga_expr),
  Gene = as.numeric(mat_tcga_expr[target_gene, ])
) |>
  mutate(
    Group = ifelse(
      Gene > median(Gene),
      "High",
      "Low"
    ),
    Group = factor(Group, levels = c("Low", "High"))
  )

df_purity <- df_gene |>
  inner_join(df_estimate_clean, by = "ID")


score_cols <- c("TumorPurity", "ImmuneScore", "StromalScore", "ESTIMATEScore")

df_score_cor <- purrr::map_dfr(score_cols, function(score) {
  ct <- cor.test(
    df_purity$Gene,
    df_purity[[score]],
    method = "spearman",
    exact = FALSE
  )
  
  tibble(
    Score = score,
    rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}) |>
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) |>
  arrange(FDR)

format_p_plot <- function(p) {
  case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", sprintf("%.3f", p))
  )
}

format_fdr_plot <- function(p) {
  case_when(
    is.na(p) ~ "FDR = NA",
    p < 0.001 ~ "FDR < 0.001",
    TRUE ~ paste0("FDR = ", sprintf("%.3f", p))
  )
}

# write.csv(
#   df_score_cor,
#   glue("{processed_data_dir}/table_{target_gene}_estimate_score_correlation.csv"),
#   row.names = FALSE
# )

draw_score_scatter <- function(
  data,
  score_col,
  ylab_text,
  cor_table = NULL,
  use_fdr = TRUE
) {
  p <- ggscatter(
    data,
    x = "Gene",
    y = score_col,
    color = "#0072B2",
    size = 0.6,
    alpha = 0.5,
    add = "reg.line",
    conf.int = TRUE,
    add.params = list(
      color = "#D55E00",
      fill = "lightgray",
      linewidth = 0.5
    )
  ) +
    labs(
      x = glue("*{target_gene}* Expression (log<sub>2</sub>)"),
      y = ylab_text
    ) +
    theme_classic() +
    theme(
      text = element_text(family = "times", color = "black"),
      axis.text = element_text(size = 9),
      axis.title.x = element_markdown(size = 9),
      axis.title.y = element_text(size = 9)
    )
  
  if (!is.null(cor_table)) {
    cor_row <- cor_table |>
      filter(Score == score_col) |>
      dplyr::slice(1)
    
    x_range <- range(data$Gene, na.rm = TRUE)
    y_range <- range(data[[score_col]], na.rm = TRUE)
    
    label_text <- if (use_fdr) {
      glue(
        "R = {sprintf('%.3f', cor_row$rho)}, {format_fdr_plot(cor_row$FDR)}"
      )
    } else {
      glue(
        "R = {sprintf('%.3f', cor_row$rho)}, {format_p_plot(cor_row$p_value)}"
      )
    }
    
    p <- p +
      annotate(
        "text",
        x = x_range[1] + 0.03 * diff(x_range),
        y = y_range[1] + 0.02 * diff(y_range),
        label = label_text,
        hjust = 0,
        size = 3,
        family = "times"
      )
  }
  
  return(p)
}
df_purity_cox <- df_estimate_clean |>
  transmute(
    sample = ID,
    TumorPurity = TumorPurity,
    TumorPurity_z = as.numeric(scale(TumorPurity))
  )
saveRDS(
  df_estimate_clean,
  glue("{processed_data_dir}/tme_estimate_clean_tumor_only.rds")
)

saveRDS(
  df_purity,
  glue("{processed_data_dir}/{target_gene}_estimate_score.rds")
)

saveRDS(
  df_purity_cox,
  glue("{processed_data_dir}/{target_gene}_purity.rds")
)

clinical_vars <- c("Age", "Gender", "Stage")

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
  method = "median"
)

df_tcga_cat_purity <- df_tcga_cat |>
  inner_join(
    df_purity_cox,
    by = "sample"
  )

tcga_model_vars_purity <- c(
  target_gene,
  target_genes_mut,
  clinical_vars,
  "TumorPurity_z"
)

tcga_res <- fit_cox_and_draw(
  df = df_tcga_cat_purity,
  vars = tcga_model_vars_purity,
  cohort_name = "TCGA-LUAD",
  uni_color = "#0072B2",
  multi_color = "#D55E00",
  multi_title = "Multivariate Cox (adjusted for Tumor Purity)"
)

p_tcga_multi <- tcga_res$p_multi

p_purity <- draw_score_scatter(
  df_purity,
  "TumorPurity",
  "Tumor Purity",
  cor_table = df_score_cor,
  use_fdr = FALSE
)

p_immune_score <- draw_score_scatter(
  df_purity,
  "ImmuneScore",
  "Immune Score",
  cor_table = df_score_cor,
  use_fdr = FALSE
)

p_stromal_score <- draw_score_scatter(
  df_purity,
  "StromalScore",
  "Stromal Score",
  cor_table = df_score_cor,
  use_fdr = FALSE
)

row1 <- p_purity | p_immune_score | p_stromal_score
row2 <- plot_spacer() | p_tcga_multi | plot_spacer()
row2 <- row2 + plot_layout(widths = c(0.15, 1, 0.15))

p_immune_ <- (p_purity | p_immune_score | p_stromal_score) / (row2) +
  plot_layout(heights = c(4, 7)) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_markdown(size = 9,  family = "Arial", face = "bold")
  )

save_plot(
  p_immune_,
  glue("figure_{target_gene}_immune_score.pdf"),
  width = 160,
  height = 110,
  units = "mm"
)
