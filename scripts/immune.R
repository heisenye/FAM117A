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

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))
mat_tcga_linear <- (2^mat_tcga_expr) - 1

tme_cache_file <- glue("{processed_data_dir}/tme_cibersort.rds")
tme_mcp_cache_file <- glue("{processed_data_dir}/tme_mcp.rds")

fdr_signif <- function(p) {
  case_when(
    is.na(p) ~ "NA",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

if (file.exists(tme_mcp_cache_file)) {
  df_mcp <- readRDS(tme_mcp_cache_file)
} else {
  df_mcp <- deconvo_tme(
    eset = mat_tcga_linear,
    method = "mcpcounter",
    arrays = FALSE,
    perm = 1000
  )
  saveRDS(df_mcp, file = glue("{processed_data_dir}/tme_mcp.rds"))
}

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

cell_cols <- colnames(df_tme_cibersort) |>
  str_subset("_CIBERSORT$") |>
  setdiff(c(
    "P-value_CIBERSORT",
    "Correlation_CIBERSORT",
    "RMSE_CIBERSORT"
  ))

clean_cell_label <- function(x) {
  x |>
    str_remove("_CIBERSORT$") |>
    str_replace_all("_", " ")
}

df_spearman_fdr <- purrr::map_dfr(cell_cols, function(cell) {
  tmp <- df_scatter |>
    dplyr::select(
      FAM117A_expr_log2,
      Proportion = all_of(cell)
    ) |>
    drop_na()
  
  ct <- cor.test(
    tmp$FAM117A_expr_log2,
    tmp$Proportion,
    method = "spearman",
    exact = FALSE
  )
  
  tibble(
    CellCol = cell,
    CellType = clean_cell_label(cell),
    rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}) |>
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    FDR_signif = fdr_signif(FDR)
  ) |>
  arrange(FDR)

df_spearman_fdr |>
  filter(CellCol %in% c(
    "B_cells_naive_CIBERSORT",
    "Neutrophils_CIBERSORT",
    "T_cells_CD8_CIBERSORT"
  ))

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



df_wilcox_fdr <- df_immune |>
  group_by(CellType) |>
  group_modify(~ {
    tibble(
      p_value = wilcox.test(
        Proportion ~ FAM117A,
        data = .x,
        exact = FALSE
      )$p.value
    )
  }) |>
  ungroup() |>
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    FDR_signif = fdr_signif(FDR)
  ) |>
  arrange(FDR)

df_wilcox_label <- df_immune |>
  group_by(CellType) |>
  summarise(
    y.position = 0.95 * max(df_immune$Proportion, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(df_wilcox_fdr, by = "CellType")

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
  geom_text(
    data = df_wilcox_label,
    aes(
      x = CellType,
      y = y.position,
      label = FDR_signif
    ),
    size = 3,
    family = "times"
  ) +
  # stat_compare_means(
  #   aes(group = FAM117A),
  #   label = "p.signif",
  #   method = "wilcox.test",
  #   hide.ns = FALSE,
  #   size = 3,
  #   family = "times"
  # ) +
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

# draw_immune_scatter <- function(
#   data,
#   gene_col,
#   cell_col,
#   cell_label
# ) {
#   p <- ggscatter(
#     data, 
#     x = gene_col, 
#     y = cell_col,
#     color = "#0072B2",
#     size = 0.5,
#     alpha = 0.5,
#     add = "reg.line", 
#     conf.int = TRUE,
#     add.params = list(color = "#D55E00", fill = "lightgray", linewidth = 0.5)
#   ) +
#   stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 3, family = "times") +
#   labs(
#     x = glue("*{target_gene}* Expression (Log2)"), 
#     y = glue("{cell_label}")
#   ) +
#   theme_classic() +
#   theme(
#     text = element_text(family = "times", color = "black"),
#     axis.text.x = element_text(size = 9),
#     axis.text.y = element_text(size = 9),
#     axis.title.x = element_markdown(size = 9), 
#     axis.title.y = element_text(size = 9),

#   )
#   return(p)
# }
format_fdr_label <- function(p, label = "FDR") {
  if (is.na(p)) {
    return(glue("{label} = NA"))
  }
  
  if (p < 0.001) {
    return(glue("{label} < 0.001"))
  }
  
  glue("{label} = {sprintf('%.3f', p)}")
}

draw_immune_scatter <- function(
  data,
  gene_col,
  cell_col,
  cell_label,
  cor_table = NULL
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
    add.params = list(
      color = "#D55E00",
      fill = "lightgray",
      linewidth = 0.5
    )
  ) +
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
      axis.title.y = element_text(size = 9)
    )
  
  if (!is.null(cor_table)) {
    cor_row <- cor_table |>
      filter(CellCol == cell_col) |>
      slice(1)
    
    x_range <- range(data[[gene_col]], na.rm = TRUE)
    y_range <- range(data[[cell_col]], na.rm = TRUE)
    
    label_text <- glue(
      "R = {sprintf('%.2f', cor_row$rho)}, {format_fdr_label(cor_row$FDR, label = 'FDR')}"
    )
    
    p <- p +
      annotate(
        "text",
        x = x_range[1] + 0.03 * diff(x_range),
        y = y_range[2] - 0.06 * diff(y_range),
        label = label_text,
        hjust = 0,
        size = 3,
        family = "times"
      )
  }
  
  return(p)
}

p_bcell  <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "B_cells_naive_CIBERSORT", "Naive B cells", cor_table = df_spearman_fdr)
# p_CD8   <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "T_cells_CD8_CIBERSORT", "CD8 T cells")
p_neutro <- draw_immune_scatter(df_scatter, "FAM117A_expr_log2", "Neutrophils_CIBERSORT", "Neutrophils", cor_table = df_spearman_fdr)

p_figure_4 <- p_immune / (p_bcell | p_neutro) +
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