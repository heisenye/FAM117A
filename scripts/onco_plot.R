source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(rlang)
library(tidyverse, quietly = TRUE, warn.conflicts = FALSE)
library(ggplot2)
library(survminer)
library(survival)
library(ggpubr)
library(ggtext)
library(glue) 
library(patchwork)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

target_genes_cols <- readRDS(glue("{processed_data_dir}/target_gene_cols.rds"))
target_gene <- select_it(target_genes_cols)
target_drugs <- c("Cisplatin_1005", "Paclitaxel_1080")

df_ic50 <- read_csv(glue("{processed_data_dir}/DrugPredictions.csv"), show_col_types = FALSE) |> dplyr::rename(sample = 1)

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))
mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))

df_tcga_expr <- mat_tcga_expr |>
  t() |>
  as.data.frame() |>
  rownames_to_column(var = "sample")

df_tcga_cat <- df_tcga_expr |>
  inner_join(
    df_ic50,
    by = "sample"
  ) |>
  # inner_join(
  #   df_tide,
  #   by = "sample",
  # ) |>
  mutate(
    Expr_Continuous = FAM117A,
    Expr_Group = ifelse(
      FAM117A < median(FAM117A, na.rm = TRUE),
      "Low",
      "High"
    ),
    Expr_Group = factor(Expr_Group, levels = c("Low", "High")),
    `CD8A/B` = (CD8A + CD8B) / 2
  ) |>
  dplyr::select(
    sample,
    Expr_Group,
    Expr_Continuous,
    `CD8A/B`,
    all_of(target_drugs)
  ) |>
  pivot_longer(
    cols = all_of(target_drugs),
    names_to = "Drug",
    values_to = "IC50"
  ) |>
  mutate(
    Drug = str_remove(Drug, "_\\d+")
  )
immune_signatures <- list(
  Cytolytic_score = c(
    "GZMA", "PRF1"
  ),
  
  IFNG_response_score = c(
    "IFNG", "STAT1", "CCR5", "CXCL9", "CXCL10", "CXCL11",
    "IDO1", "PRF1", "GZMA", "HLA-DRA"
  ),
  
  Antigen_presentation_score = c(
    "HLA-A", "HLA-B", "HLA-C", "B2M",
    "TAP1", "TAP2", "TAPBP",
    "PSMB8", "PSMB9", "PSMB10", "NLRC5"
  ),

  Immune_checkpoint_score = c(
    "CD274", "PDCD1", "PDCD1LG2", "CTLA4", "LAG3",
    "TIGIT", "HAVCR2", "CD276", "VSIR", "IDO1"
  )
)

score_signature <- function(expr_mat, genes, min_genes = 2) {
  genes_present <- intersect(genes, rownames(expr_mat))
  
  if (length(genes_present) < min_genes) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  
  expr_sub <- expr_mat[genes_present, , drop = FALSE]
  
  keep <- apply(expr_sub, 1, sd, na.rm = TRUE) > 0
  expr_sub <- expr_sub[keep, , drop = FALSE]
  
  if (nrow(expr_sub) < min_genes) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  
  z_mat <- t(scale(t(expr_sub)))
  colMeans(z_mat, na.rm = TRUE)
}

immune_score_df <- purrr::map_dfc(
  immune_signatures,
  ~ score_signature(mat_tcga_expr, .x)
)

colnames(immune_score_df) <- names(immune_signatures)



df_immune_signature <- tibble(
  sample = colnames(mat_tcga_expr),
  FAM117A_expr_log2 = as.numeric(mat_tcga_expr[target_gene, ])
) |>
  bind_cols(immune_score_df) |>
  mutate(
    Expr_Group = if_else(
      FAM117A_expr_log2 < median(FAM117A_expr_log2, na.rm = TRUE),
      "Low",
      "High"
    ),
    Expr_Group = factor(Expr_Group, levels = c("Low", "High"))
  )



df_immune_sig_long <- df_immune_signature |>
  pivot_longer(
    cols = all_of(names(immune_signatures)),
    names_to = "Signature",
    values_to = "Score"
  ) |>
  mutate(
    Signature = recode(
      Signature,
      Cytolytic_score = "Cytolytic score",
      IFNG_response_score = "IFN-γ response score",
      Antigen_presentation_score = "Antigen presentation score",
      Immune_checkpoint_score = "Immune checkpoint score"
    ),
    Signature = factor(
      Signature,
      levels = c(
        "Cytolytic score",
        "IFN-γ response score",
        "Antigen presentation score",
        "Immune checkpoint score"
      )
    )
  )

df_immune_sig_wilcox <- df_immune_sig_long |>
  group_by(Signature) |>
  group_modify(~ {
    tibble(
      p_value = wilcox.test(
        Score ~ Expr_Group,
        data = .x,
        exact = FALSE
      )$p.value
    )
  }) |>
  ungroup() |>
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) |>
  arrange(FDR)

df_immune_sig_label <- df_immune_sig_long |>
  group_by(Signature) |>
  summarise(
    y.position = max(Score, na.rm = TRUE) + 0.15,
    .groups = "drop"
  ) |>
  left_join(df_immune_sig_wilcox, by = "Signature") |>
  mutate(
    FDR_label = case_when(
      is.na(FDR) ~ "FDR = NA",
      FDR < 0.001 ~ "FDR < 0.001",
      TRUE ~ glue("FDR = {sprintf('%.3f', FDR)}")
    )
  )

format_p_label <- function(p) {
  case_when(
    is.na(p) ~ "NA",
    p < 0.001 ~ "< 0.001",
    TRUE ~ sprintf("%.3f", p)
  )
}

df_immune_sig_cor <- purrr::map_dfr(
  names(immune_signatures),
  function(sig) {
    ct <- cor.test(
      df_immune_signature$FAM117A_expr_log2,
      df_immune_signature[[sig]],
      method = "spearman",
      exact = FALSE
    )
    
    tibble(
      Signature = sig,
      rho = unname(ct$estimate),
      p_value = ct$p.value
    )
  }
) |>
  mutate(
    Signature = recode(
      Signature,
      Cytolytic_score = "Cytolytic score",
      IFNG_response_score = "IFN-γ response score",
      Antigen_presentation_score = "Antigen presentation score",
      Immune_checkpoint_score = "Immune checkpoint score"
    ),
    FDR = p.adjust(p_value, method = "BH")
  ) |>
  arrange(FDR)

df_immune_sig_plot <- df_immune_sig_cor |>
  mutate(
    Signature = factor(
      Signature,
      levels = rev(c(
        "Cytolytic score",
        "IFN-γ response score",
        "Antigen presentation score",
        "Immune checkpoint score"
      ))
    ),
    FDR_label = format_p_label(FDR),
    cor_label = glue("R = {sprintf('%.2f', rho)}, FDR {FDR_label}")
  )

p_immune_signature <- ggplot(
  df_immune_sig_plot,
  aes(x = rho, y = Signature)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.3
  ) +
  geom_point(
    aes(fill = rho),
    shape = 21,
    size = 3,
    color = "black",
    stroke = 0.25
  ) +
  geom_text(
    aes(
      x = rho,
      label = cor_label
    ),
    hjust = ifelse(df_immune_sig_plot$rho >= 0, -0.15, 1.15),
    size = 2.8,
    family = "times"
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
  scale_x_continuous(
    limits = c(-0.05, 0.55),
    breaks = seq(0, 0.5, by = 0.1)
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(size = 9),
    axis.title.x = element_markdown(size = 9),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    legend.position = "none"
  )

p_immune_signature_box <- ggplot(
  df_immune_sig_long,
  aes(x = Expr_Group, y = Score, fill = Expr_Group)
) +
  geom_boxplot(
    outlier.shape = 16,
    outlier.size = 0.2,
    alpha = 0.8,
    width = 0.5,
    linewidth = 0.3
  ) +
  geom_text(
    data = df_immune_sig_label,
    aes(
      x = 1.5,
      y = y.position + 0.2,
      label = FDR_label
    ),
    inherit.aes = FALSE,
    size = 2.8,
    family = "times"
  ) +
  scale_fill_manual(
    values = c("Low" = "#0072B2", "High" = "#D55E00")
  ) +
  coord_cartesian(ylim = c(-3.2, 3.2)) +
  facet_wrap(
    ~ Signature,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = glue("*{target_gene}* Expression Group"),
    y = "Signature score"
  ) +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_text(color = "black", size = 9),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    strip.background = element_rect(
      fill = "#f2f2f2",
      color = "black",
      linewidth = 0.3
    ),
    strip.text = element_text(size = 8),
    legend.position = "none"
  )

df_purity_cox <- readRDS(glue("{processed_data_dir}/FAM117A_purity.rds"))

df_drug_lm <- df_tcga_cat |>
  inner_join(df_purity_cox, by = "sample") |>
  mutate(
    FAM117A_z = as.numeric(scale(Expr_Continuous))
  ) |>
  dplyr::select(
    sample,
    Drug,
    IC50,
    FAM117A_z,
    TumorPurity_z
  )

fit_drug_lm <- function(data) {
  data <- data |>
    drop_na(IC50, FAM117A_z, TumorPurity_z)
  
  fit_unadjusted <- lm(
    IC50 ~ FAM117A_z,
    data = data
  )
  
  fit_adjusted <- lm(
    IC50 ~ FAM117A_z + TumorPurity_z,
    data = data
  )
  
  bind_rows(
    broom::tidy(fit_unadjusted, conf.int = TRUE) |>
      filter(term == "FAM117A_z") |>
      mutate(
        Model = "Unadjusted",
        n = nobs(fit_unadjusted),
        r.squared = broom::glance(fit_unadjusted)$r.squared,
        adj.r.squared = broom::glance(fit_unadjusted)$adj.r.squared
      ),
    
    broom::tidy(fit_adjusted, conf.int = TRUE) |>
      filter(term == "FAM117A_z") |>
      mutate(
        Model = "Adjusted for Tumor Purity",
        n = nobs(fit_adjusted),
        r.squared = broom::glance(fit_adjusted)$r.squared,
        adj.r.squared = broom::glance(fit_adjusted)$adj.r.squared
      )
  )
}

df_drug_lm_result <- df_drug_lm |>
  group_by(Drug) |>
  group_modify(~ fit_drug_lm(.x)) |>
  ungroup() |>
  group_by(Model) |>
  mutate(
    FDR = p.adjust(p.value, method = "BH")
  ) |>
  ungroup() |>
  dplyr::select(
    Drug,
    Model,
    n,
    beta = estimate,
    conf.low,
    conf.high,
    p.value,
    FDR,
    r.squared,
    adj.r.squared
  ) |>
  arrange(Drug, Model)

write.csv(
  df_drug_lm_result,
  glue("{processed_data_dir}/table_{target_gene}_drug_lm_tumor_purity_adjusted.csv"),
  row.names = FALSE
)

df_immune_long <- df_tcga_cat |> 
  distinct(sample, .keep_all = TRUE) |>
  pivot_longer(
    cols = c("CD8A/B"),
    names_to = "Marker",
    values_to = "Expression"
  ) |>
  mutate(
    Marker = factor(Marker, levels = c("CD8A/B"))
  )

format_p_plot <- function(p) {
  case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", sprintf("%.3f", p))
  )
}
df_immune_box_label <- df_immune_long |>
  group_by(Marker) |>
  summarise(
    p_value = wilcox.test(
      Expression ~ Expr_Group,
      exact = FALSE
    )$p.value,
    y.position = max(Expression, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    label = format_p_plot(p_value)
  )
df_immune_cor_label <- df_immune_long |>
  group_by(Marker) |>
  group_modify(~ {
    ct <- cor.test(
      .x$Expr_Continuous,
      .x$Expression,
      method = "spearman",
      exact = FALSE
    )
    
    tibble(
      rho = unname(ct$estimate),
      p_value = ct$p.value,
      x.position = min(.x$Expr_Continuous, na.rm = TRUE),
      y.position = max(.x$Expression, na.rm = TRUE)
    )
  }) |>
  ungroup() |>
  mutate(
    label = glue("R = {sprintf('%.2f', rho)}, {format_p_plot(p_value)}")
  )

p_immune_box <- ggplot(df_immune_long, aes(x = Expr_Group, y = Expression, fill = Expr_Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
  geom_text(
    data = df_immune_box_label,
    aes(
      x = 1.5,
      y = y.position,
      label = label
    ),
    inherit.aes = FALSE,
    vjust = 1.4,
    size = 3,
    family = "times"
  ) +
  scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
  facet_wrap(~ Marker, scales = "free_y", ncol = 2) +
  coord_cartesian(clip = "off") +
  labs(x = glue("*{target_gene}* Expression Group"), y = "Expression (log<sub>2</sub>)") +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_markdown(color = "black", size = 9),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  ) 

p_immune_scatter <- ggplot(df_immune_long, aes(x = Expr_Continuous, y = Expression)) +
  geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
  geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
  geom_text(
    data = df_immune_cor_label,
    aes(
      x = x.position,
      y = y.position,
      label = label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.4,
    size = 3,
    family = "times"
  ) +
  facet_wrap(~ Marker, scales = "free_y", ncol = 2) +
  labs(x = glue("*{target_gene}* Expression (log<sub>2</sub>)"), y = "Expression (log<sub>2</sub>)") +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_markdown(color = "black", size = 9),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  )

row1 <- p_immune_box | plot_spacer() | p_immune_scatter
row1 <- row1 + plot_layout(widths = c(1, 0.5, 1))

p_combined <- (row1) /
  (p_immune_signature_box) +
  patchwork::free(p_immune_signature, side = "l") +
  plot_layout(
    heights = c(1, 1, 1)
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(size = 9, family = "Arial", face = "bold"))

save_plot(
  "_Figure_Drug_Immune.pdf", 
  plot = p_combined,
  width = 160,
  height = 120,
  units = "mm"
)
