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

target_gene <- "FAM117A"

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))
mat_tcga_linear <- (2^mat_tcga_expr) - 1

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

format_fdr_label <- function(p, label = "FDR") {
  if (is.na(p)) return(glue("{label} = NA"))
  if (p < 0.001) return(glue("{label} < 0.001"))
  glue("{label} = {sprintf('%.3f', p)}")
}

mcp_label_map <- c(
  "T_cells_MCPcounter" = "T cells",
  "CD8_T_cells_MCPcounter" = "CD8 T cells",
  "Cytotoxic_lymphocytes_MCPcounter" = "Cytotoxic lymphocytes",
  "NK_cells_MCPcounter" = "NK cells",
  "B_lineage_MCPcounter" = "B lineage",
  "Monocytic_lineage_MCPcounter" = "Monocytic lineage",
  "Myeloid_dendritic_cells_MCPcounter" = "Myeloid dendritic cells",
  "Neutrophils_MCPcounter" = "Neutrophils",
  "Endothelial_cells_MCPcounter" = "Endothelial cells",
  "Fibroblasts_MCPcounter" = "Fibroblasts"
)

cell_cols_mcp <- colnames(df_tme_mcp) |>
  str_subset("_MCPcounter$")

df_mcp_scatter <- df_tme_mcp |>
  filter(ID %in% colnames(mat_tcga_expr)) |>
  mutate(
    FAM117A_expr_log2 = as.numeric(mat_tcga_expr[target_gene, ID])
  )

df_mcp_cor <- purrr::map_dfr(cell_cols_mcp, function(cell) {
  tmp <- df_mcp_scatter |>
    dplyr::select(
      FAM117A_expr_log2,
      Score = all_of(cell)
    ) |>
    drop_na()
  
  ct <- cor.test(
    tmp$FAM117A_expr_log2,
    tmp$Score,
    method = "spearman",
    exact = FALSE
  )
  
  tibble(
    CellCol = cell,
    CellType = recode(cell, !!!mcp_label_map),
    R = unname(ct$estimate),
    p_value = ct$p.value
  )
}) |>
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    label = case_when(
      FDR < 0.001 ~ glue("R = {sprintf('%.2f', R)}, FDR < 0.001"),
      TRUE ~ glue("R = {sprintf('%.2f', R)}, FDR = {sprintf('%.3f', FDR)}")
    )
  ) |>
  arrange(R)

p_mcp_cor <- ggplot(
  df_mcp_cor,
  aes(
    x = R,
    y = reorder(CellType, R)
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.3
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = R,
      y = reorder(CellType, R),
      yend = reorder(CellType, R)
    ),
    linewidth = 0.5,
    color = "grey60"
  ) +
  geom_point(
    aes(fill = R),
    shape = 21,
    size = 3,
    color = "black",
    stroke = 0.25
  ) +
  geom_text(
    aes(label = label),
    hjust = -0.08,
    size = 2.8,
    family = "times"
  ) +
  scale_x_continuous(
    limits = c(0, 0.72),
    breaks = seq(0, 0.7, by = 0.1)
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0
  ) +
  labs(
    x = glue("Spearman R with *{target_gene}* expression"),
    y = NULL,
    fill = "R"
  ) +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(size = 9, color = "black"),
    axis.title.x = element_markdown(size = 9),
    legend.position = "none",
    plot.margin = margin(2, 5, 2, 2, unit = "mm")
  )

p_mcp_cor

save_plot(
  p_mcp_cor,
  "Figure_MCPcounter_cor",
  width = 160,
  height = 60,
  units = "mm"
)
