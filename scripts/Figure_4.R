source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(rlang)
library(tidyverse)
library(ggpubr)
library(ggtext)
library(glue)

config <- read_yaml("config.yaml")
target_gene_cols <- config$target_genes
processed_data_dir <- config$paths$processed_data_path

target_gene <- select_it(target_gene_cols)

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_expr.rds"))

mat_tcga_expr_linear <- (2^mat_tcga_expr) - 1

tme_cache_file <- glue("{processed_data_dir}/tme_cibersort.rds")

if (file.exists(tme_cache_file)) {
  df_tme_cibersort <- readRDS(tme_cache_file)
} else {
  df_tme_cibersort <- deconvo_tme(
    eset = mat_tcga_expr_linear,
    method = "cibersort",
    arrays = FALSE,
    perm = 1000
  )

  saveRDS(df_tme_cibersort, file = glue("{processed_data_dir}/tme_cibersort.rds"))
}

target_gene_expr <- mat_tcga_expr_linear[target_gene, ]

group <- tibble(
  ID = names(target_gene_expr),
  !!target_gene := as.numeric(target_gene_expr)
) |>
  mutate(
    !!target_gene := if_else(
      .data[[target_gene]] > median(!!sym(target_gene), na.rm = TRUE),
      "High",
      "Low"
      ),
    !!target_gene := factor(.data[[target_gene]], levels = c("Low", "High"))
  )

df_immune <- df_tme_cibersort |>
  mutate(gene_expr_log2 = as.numeric(mat_tcga_expr[target_gene, ID])) |>
  rename(Tregs_CIBERSORT = `T_cells_regulatory_(Tregs)_CIBERSORT`) |>
  inner_join(group, by = "ID") |>
  dplyr::select(
    ID,
    everything(),
    -any_of(
      c(
        "P-value_CIBERSORT",
        "Correlation_CIBERSORT",
        "RMSE_CIBERSORT"
      )
    ),
  ) |>
  pivot_longer(
    cols = !any_of(c("ID", "gene_expr_log2", target_gene)),
    names_to = "CellType",
    values_to = "Proportion"
  ) |>
  mutate(
    CellType = str_remove(CellType, "_CIBERSORT"),
    CellType = str_replace_all(CellType, "_", " ")
  )

draw_immune_plot <- function(
  data,
  cfg = list()
) {
  default_cfg <- list(
    size_axis_title = 8,
    size_axis_text = 8,
    size_plot_title = 8,
    size_legend_text = 8,
    size_pval_text = 2.5
  )
  cfg <- modifyList(default_cfg, cfg)

  p_immune <- ggboxplot(
  plot_data,
  x = "CellType",
  y = "Proportion",
  fill = "FAM117A",
  palette = c("#0072B2", "#D55E00"),
  add = "none",
  outlier.shape = 16,
  outlier.size = 0.2,
  width = 0.6,
  size = 0.3
) +
  stat_compare_means(
    aes(group = FAM117A),
    label = "p.signif",
    method = "wilcox.test",
    hide.ns = FALSE,
    size = cfg$size_pval_text
  ) +
  labs(
    x = NULL,
    y = "Cell Proportion",
    fill = "*FAM117A*"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial", color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = cfg$size_axis_text),
    axis.text.y = element_text(size = cfg$size_axis_text),
    axis.title.y = element_text(size = cfg$size_axis_title),
    legend.title = element_markdown(size = cfg$size_legend_text),
    legend.text = element_text(size = cfg$size_legend_text),
    legend.position = "top",
    plot.margin = margin(2, 2, 0, 2, unit = "mm")
  )
}

p_immune <- draw_immune_plot(df_immune)

p_bcell  <- draw_immune_scatter(df_scatter, "gene_expr_log2", "B_cells_naive_CIBERSORT", "Naive B cells")
p_M0   <- draw_immune_scatter(df_scatter, "gene_expr_log2", "Macrophages_M0_CIBERSORT", "Macrophages M0")
p_neutro <- draw_immune_scatter(df_scatter, "gene_expr_log2", "Neutrophils_CIBERSORT", "Neutrophils")

p_figure_4 <- p_immune / (p_bcell | p_neutro | p_M0) +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(tag_levels = 'a') & 
  theme(
    plot.tag = element_text(size = 12,  family = "Arial")
  )

save_plot(
  p_figure_4,
  "_Figure_Immune_Landscape_Final",
  width = 170,
  height = 130,
  units = "mm"
)
