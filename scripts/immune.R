source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(rlang)
library(IOBR)
library(tidyverse)
library(ggpubr)
library(ggtext)
library(glue)
library(patchwork)

config <- read_yaml("config.yaml")
target_gene_cols <- config$target_genes
processed_data_dir <- config$paths$processed_data_path

target_gene <- select_it(target_gene_cols)

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_expr.rds"))
mat_tcga_linear <- (2^mat_tcga_expr) - 1

tme_cache_file <- glue("{processed_data_dir}/tme_cibersort.rds")

if (file.exists(tme_cache_file)) {
  df_tme_cibersort <- readRDS(tme_cache_file)
} else {
  df_tme_cibersort <- deconvo_tme(
    eset = mat_tcga_linear,
    method = "cibersort",
    arrays = FALSE,
    perm = 1000
  )
  saveRDS(df_tme_cibersort, file = glue("{processed_data_dir}/tme_cibersort.rds"))
}

df_scatter <- df_tme_cibersort |> mutate(FAM117A_expr_log2 = as.numeric(mat_tcga_expr[target_gene, ID]))

target_gene_expr <- mat_tcga_linear[target_gene, ]

group_info <- data.frame(
  ID = names(target_gene_expr),
  FAM117A = as.numeric(target_gene_expr)
) |>
  mutate(
    FAM117A = if_else(
      FAM117A > median(FAM117A, na.rm = TRUE),
      "High",
      "Low"
    ),
    FAM117A = factor(FAM117A, levels = c("Low", "High"))
  )

df_immune <- df_tme_cibersort |>
  inner_join(group_info, by = "ID") |>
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
    cols = c(-ID, -FAM117A),
    names_to = "CellType",
    values_to = "Proportion"
  ) |>
  mutate(
    CellType = str_remove(CellType, "_CIBERSORT"),
    CellType = str_replace_all(CellType, "_", " ")
  )

p_immune <- ggboxplot(
  df_immune,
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
    size = 3,
    family = "times"
  ) +
  labs(
    x = NULL,
    y = "Cell Proportion",
    fill = "*FAM117A*"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(size = 9),
    legend.position = "top",
    legend.title = element_markdown(size = 9),
    legend.text = element_text(size = 9),
    plot.margin = margin(0, 2, 0, 2, unit = "mm")
  )

draw_immune_scatter <- function(
  data,
  gene_col,
  cell_col,
  cell_label
) {
  p <- ggscatter(
    data, 
    x = gene_col, 
    y = cell_col,
    color = "#0072B2",
    size = 0.5,
    alpha = 0.5,
    add = "reg.line", 
    conf.int = TRUE,
    add.params = list(color = "#D55E00", fill = "lightgray", linewidth = 0.5)
  ) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 3, family = "times") +
  labs(
    x = glue("*{target_gene}* Expression (Log2)"), 
    y = glue("{cell_label}")
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 9),
    axis.title.x = element_markdown(size = 9), 
    axis.title.y = element_text(size = 9),

  )
  return(p)
}

p_bcell  <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "B_cells_naive_CIBERSORT", "Naive B cells")
p_M0   <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "Macrophages_M0_CIBERSORT", "Macrophages M0")
p_neutro <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "Neutrophils_CIBERSORT", "Neutrophils")

p_figure_4 <- p_immune / (p_bcell | p_neutro | p_M0) +
  plot_layout(heights = c(1.6, 1)) +
  plot_annotation(
    tag_levels = 'A',
  ) & 
  theme(
    plot.tag = element_text(size = 9, family = "Arial", face = "bold")
  )

save_plot(
  p_figure_4,
  "Figure_Immune_Landscape_Final",
  width = 160,
  height = 140,
  units = "mm"
)