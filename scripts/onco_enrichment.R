source("scripts/plot_style.R")
source("scripts/utils.R")

library(yaml)
library(oncoPredict)
library(tidyverse)
library(ggtext)
library(cli)
library(glue)
library(purrr)
library(clusterProfiler)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

# target_gene <- select_it(target_genes_cols)
target_drugs <- c("Cisplatin_1005", "Paclitaxel_1080")
mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))

df_ic50 <- read_csv(glue("{processed_data_dir}/DrugPredictions.csv"), show_col_types = FALSE) |> dplyr::rename(sample = 1)

df_taxol <- df_ic50 |>
  dplyr::select(sample, Paclitaxel_1080) |>
  dplyr::filter(sample %in% colnames(mat_tcga_expr)) |>
  dplyr::arrange(match(sample, colnames(mat_tcga_expr)))

mat_tcga_expr <- mat_tcga_expr[, df_taxol$sample]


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

df_pac_cor <- purrr::map_dfr(
  rownames(mat_tcga_expr),
  function(gene) {
    ct <- cor.test(
      as.numeric(mat_tcga_expr[gene, ]),
      df_taxol$Paclitaxel_1080,
      method = "spearman",
      exact = FALSE
    )
    tibble(
      Gene = gene,
      rho = unname(ct$estimate),
      pval = unname(ct$p.value),
      paclitaxel_sensitivity_score = -unname(ct$estimate)
    )
  }
) |>
  filter(
    !is.na(rho)
  ) |>
  mutate(
    FDR = p.adjust(pval, method = "BH")
  ) |>
  arrange(desc(paclitaxel_sensitivity_score))

gene_list_paclitaxel <- df_pac_cor$paclitaxel_sensitivity_score
names(gene_list_paclitaxel) <- df_pac_cor$Gene

gene_list_paclitaxel <- gene_list_paclitaxel[!duplicated(names(gene_list_paclitaxel))]
gene_list_paclitaxel <- sort(gene_list_paclitaxel, decreasing = TRUE)

hallmark_sets <- read.gmt("data/h.all.v2026.1.Hs.symbols.gmt")

set.seed(1234)
gse_pac_hallmark <- GSEA(
  geneList = gene_list_paclitaxel,
  TERM2GENE = hallmark_sets,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.25,
  pAdjustMethod = "BH",
  verbose = FALSE,
  eps = 0
)


df_gse_pac <- as.data.frame(gse_pac_hallmark) |>
  arrange(p.adjust)

df_gse_pac |>
  dplyr::select(ID, Description, NES, pvalue, p.adjust) |>
  head(20)

df_gse_pac |>
  filter(
    str_detect(
      Description,
      regex("MITOTIC|G2M|E2F|APOPTOSIS|P53|DNA_REPAIR|MYC", ignore_case = TRUE)
    )
  ) |>
  dplyr::select(ID, Description, NES, pvalue, p.adjust)

hallmark_list <- hallmark_sets |>
  group_by(term) |>
  summarise(
    genes = list(unique(gene)),
    .groups = "drop"
  ) |>
  deframe()

pathways_interest <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_APOPTOSIS"
)

pathways_interest <- intersect(pathways_interest, names(hallmark_list))

score_signature <- function(expr_mat, genes, min_genes = 5) {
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

score_df <- purrr::map_dfc(pathways_interest, function(pathway) {
  score_signature(
    expr_mat = mat_tcga_expr,
    genes = hallmark_list[[pathway]]
  )
})

colnames(score_df) <- pathways_interest

df_pathway_score <- tibble(
  sample = colnames(mat_tcga_expr),
  FAM117A = as.numeric(mat_tcga_expr["FAM117A", ]),
  Paclitaxel_1080 = df_taxol$Paclitaxel_1080
) |>
  bind_cols(score_df)

df_pathway_score[1:5, 1:6]

df_fam_pathway_cor <- purrr::map_dfr(pathways_interest, function(pathway) {
  ct <- cor.test(
    df_pathway_score$FAM117A,
    df_pathway_score[[pathway]],
    method = "spearman",
    exact = FALSE
  )
  
  tibble(
    Pathway = pathway,
    rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}) |>
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) |>
  arrange(FDR)


df_pathway_pac_cor <- purrr::map_dfr(pathways_interest, function(pathway) {
  ct <- cor.test(
    df_pathway_score[[pathway]],
    df_pathway_score$Paclitaxel_1080,
    method = "spearman",
    exact = FALSE
  )
  
  tibble(
    Pathway = pathway,
    rho_lnIC50 = unname(ct$estimate),
    p_value = ct$p.value
  )
}) |>
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) |>
  arrange(FDR)

df_pathway_summary <- df_fam_pathway_cor |>
  dplyr::select(
    Pathway,
    FAM117A_rho = rho,
    FAM117A_p = p_value,
    FAM117A_FDR = FDR
  ) |>
  inner_join(
    df_pathway_pac_cor |>
      dplyr::select(
        Pathway,
        Paclitaxel_rho_lnIC50 = rho_lnIC50,
        Paclitaxel_p = p_value,
        Paclitaxel_FDR = FDR
      ),
    by = "Pathway"
  ) |>
  mutate(
    Direction = case_when(
      FAM117A_rho > 0 & Paclitaxel_rho_lnIC50 < 0 ~ "Supports FAM117A-sensitive pathway link",
      FAM117A_rho < 0 & Paclitaxel_rho_lnIC50 > 0 ~ "Supports inverse pathway link",
      TRUE ~ "Weak or inconsistent"
    )
  )

clean_pathway_name <- function(x) {
  x |>
    str_remove("HALLMARK_") |>
    str_replace_all("_", " ") |>
    str_to_title() |>
    str_replace_all("E2f", "E2F") |>
    str_replace_all("G2m", "G2/M") |>
    str_replace_all("Dna", "DNA") |>
    str_replace_all("Myc", "MYC") |>
    str_replace_all("P53", "p53")
}

pathway_order_clean <- c(
  "E2F Targets",
  "G2/M Checkpoint",
  "Mitotic Spindle",
  "MYC Targets V1",
  "DNA Repair",
  "p53 Pathway",
  "Apoptosis"
)

df_plot_pathway <- df_pathway_summary |>
  mutate(
    Pathway_clean = clean_pathway_name(Pathway),
    Pathway_clean = factor(
      Pathway_clean,
      levels = rev(pathway_order_clean)
    )
  ) |>
  pivot_longer(
    cols = c(FAM117A_rho, Paclitaxel_rho_lnIC50),
    names_to = "Association",
    values_to = "rho"
  ) |>
  mutate(
    Association = recode(
      Association,
      FAM117A_rho = "Association with *FAM117A* expression",
      Paclitaxel_rho_lnIC50 = "Association with predicted Paclitaxel ln(IC<sub>50</sub>)"
    ),
    Association = factor(
      Association,
      levels = c(
        "Association with *FAM117A* expression",
        "Association with predicted Paclitaxel ln(IC<sub>50</sub>)"
      )
    )
  )

format_p_plot <- function(p) {
  case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", sprintf("%.3f", p))
  )
}


df_drug_box_label <- df_tcga_cat |>
  group_by(Drug) |>
  summarise(
    p_value = wilcox.test(IC50 ~ Expr_Group, exact = FALSE)$p.value,
    y.position = max(IC50, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    label = format_p_plot(p_value)
  )

p_pathway_summary <- ggplot(
  df_plot_pathway,
  aes(x = rho, y = Pathway_clean)
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(
    aes(fill = rho),
    shape = 21,
    size = 3,
    color = "black",
    stroke = 0.25
  ) +
  facet_wrap(~ Association, nrow = 1) +
  scale_x_continuous(
    limits = c(-0.8, 0.8),
    breaks = seq(-0.8, 0.8, by = 0.4)
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0
  ) +
  labs(
    x = "Spearman correlation",
    y = NULL,
    fill = "R"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 9),
    strip.text = element_markdown(size = 7.2),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    legend.position = "none"
  )

format_p_table <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.001 ~ "<0.001",
    TRUE ~ sprintf("%.3f", p)
  )
}



df_gsea_pathway_table <- df_gse_pac |>
  filter(ID %in% pathways_interest) |>
  dplyr::select(
    Pathway = ID,
    GSEA_NES = NES,
    GSEA_p = pvalue,
    GSEA_FDR = p.adjust
  )

df_pathway_table <- df_pathway_summary |>
  left_join(df_gsea_pathway_table, by = "Pathway") |>
  mutate(
    Pathway_clean = clean_pathway_name(Pathway),
    
    GSEA_NES = round(GSEA_NES, 3),
    FAM117A_rho = round(FAM117A_rho, 3),
    Paclitaxel_rho_lnIC50 = round(Paclitaxel_rho_lnIC50, 3),
    
    GSEA_FDR_fmt = format_p_table(GSEA_FDR),
    FAM117A_FDR_fmt = format_p_table(FAM117A_FDR),
    Paclitaxel_FDR_fmt = format_p_table(Paclitaxel_FDR)
  ) |>
  dplyr::select(
    Pathway = Pathway_clean,
    `GSEA NES` = GSEA_NES,
    `GSEA FDR` = GSEA_FDR_fmt,
    `FAM117A vs pathway R` = FAM117A_rho,
    `FAM117A vs pathway FDR` = FAM117A_FDR_fmt,
    `Pathway vs Paclitaxel ln(IC50) R` = Paclitaxel_rho_lnIC50,
    `Pathway vs Paclitaxel ln(IC50) FDR` = Paclitaxel_FDR_fmt
  )
write.csv(
  df_pathway_table,
  glue("{processed_data_dir}/table_paclitaxel_pathway_summary.csv"),
  row.names = FALSE
)

p_drug_box <- ggplot(df_tcga_cat, aes(x = Expr_Group, y = IC50, fill = Expr_Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
  geom_text(
    data = df_drug_box_label,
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
  facet_wrap(~ Drug, scales = "free_y", ncol = 2) +
  labs(
    x = "*FAM117A* Expression Group", 
    y = "Predicted ln(IC<sub>50</sub>)"
  ) +
  coord_cartesian(clip = "off") +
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
df_drug_cor_label <- df_tcga_cat |>
  group_by(Drug) |>
  summarise(
    rho = cor.test(
      Expr_Continuous,
      IC50,
      method = "spearman",
      exact = FALSE
    )$estimate |> unname(),
    p_value = cor.test(
      Expr_Continuous,
      IC50,
      method = "spearman",
      exact = FALSE
    )$p.value,
    x.position = min(Expr_Continuous, na.rm = TRUE),
    y.position = max(IC50, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    label = glue("R = {sprintf('%.2f', rho)}, {format_p_plot(p_value)}")
  )

p_drug_scatter <- ggplot(df_tcga_cat, aes(x = Expr_Continuous, y = IC50)) +
  geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
  geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
  geom_text(
    data = df_drug_cor_label,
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
  facet_wrap(~ Drug, scales = "free_y", ncol = 2) +
  labs(
    x = "*FAM117A* Expression (log<sub>2</sub>) ", 
    y = "Predicted ln(IC<sub>50</sub>)"
  ) +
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

p_combined <- (p_drug_box | p_drug_scatter) / patchwork::free( p_pathway_summary, side = "l") +
  plot_annotation(
    tag_levels = "A"
  ) +
  plot_layout(heights = c(1, 1)) &
  theme(plot.tag = element_text(size = 9, family = "Arial", face = "bold"))

save_plot(
  p_combined,
  glue("__Pathway_summary.pdf"),
  width = 160,
  height = 100,
  units = "mm"
)
