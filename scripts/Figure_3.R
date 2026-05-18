source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(clusterProfiler)
library(enrichplot)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(org.Hs.eg.db)
library(glue)
library(patchwork)

config <- read_yaml("config.yaml")
target_gene_cols <- config$target_genes
processed_data_dir <- config$paths$processed_data_path

load("processed_data/FAM117A_Enrichment_Data.RData")

ego@result$Description <- gsub("regulation of", "Reg. of", ego@result$Description)
ego@result$Description <- gsub("positive", "Pos.", ego@result$Description)
ego@result$Description <- gsub("negative", "Neg.", ego@result$Description)
ego@result$Description <- gsub("biosynthetic process", "biosynthesis", ego@result$Description)
ego@result$Description <- gsub("DNA-templated transcription", "transcription", ego@result$Description)
ego@result$Description <- gsub("RNA polymerase II", "RNA pol II", ego@result$Description)
ego@result$Description <- gsub("vesicle-mediated transport", "vesicle transport", ego@result$Description)
ego@result$Description <- gsub("plasma membrane", "PM", ego@result$Description)

p_go <- dotplot(ego, showCategory = 12, label_format = 40) +
  theme_bw() +
  theme(
    text = element_text(family = "times", size = 9, color = "black"),
    axis.text.x = element_text(color = "black", size = 9),
    axis.text.y = element_text(color = "black", size = 9),
    plot.title = element_text(hjust = 0.5, size = 9),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  )

p_kegg <- barplot(ekegg, showCategory = 15, label_format = 35) +
  theme_bw() +
  theme(
    text = element_text(family = "times", size = 9, color = "black"),
    axis.text.x = element_text(color = "black", size = 9),
    axis.text.y = element_text(color = "black", size = 9),
    plot.title = element_text(hjust = 0.5, size = 9),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  )

# gse_kegg@result[["Description"]] <- gsub("Glycosylphosphatidylinositol \\(GPI\\)-anchor biosynthesis", "GPI-anchor biosynthesis", gse_kegg@result[["Description"]])

# p_ridge <- ridgeplot(gse_kegg, showCategory = 10) +
#   theme_bw() +
#   labs(
#     x = "Enrichment Score",
#   ) +
#   theme(
#     text = element_text(family = "times", size = 9, color = "black"),
#     axis.text.x = element_text(color = "black", size = 9),
#     axis.text.y = element_text(color = "black", size = 9),
#     plot.title = element_text(hjust = 0.5, size = 9),
#     legend.position = "right",
#     legend.title = element_text(size = 9),
#     legend.text = element_text(size = 9),
#     legend.key.size = unit(0.4, "cm")
#   )
hallmark_terms_selected <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_APOPTOSIS"
)
gse_hallmark_plot <- gse_hallmark
gse_hallmark_plot@result <- gse_hallmark@result |>
  filter(ID %in% hallmark_terms_selected) |>
  arrange(p.adjust)

gse_hallmark_plot@result$Description <- gse_hallmark_plot@result$Description |>
  gsub("^HALLMARK_", "", x = _) |>
  gsub("_", " ", x = _) |>
  stringr::str_to_title()

gse_hallmark_plot@result$Description <- gse_hallmark_plot@result$Description |>
  gsub("Dna", "DNA", x = _) |>
  gsub("Myc", "MYC", x = _) |>
  gsub("Pi3k Akt Mtor", "PI3K-AKT-mTOR", x = _) |>
  gsub("P53", "p53", x = _) |>
  gsub("Interferon Gamma", "Interferon-γ", x = _) |>
  gsub("E2f", "E2F", x = _) |>
  gsub("G2m", "G2/M", x = _)

p_gsea <- dotplot(gse_hallmark_plot, showCategory = length(hallmark_terms_selected), x = "NES") +
  theme_bw() +
  labs(
    x = "NES",
    title = NULL
  ) +
  scale_size_continuous(range = c(3, 6)) +
  theme(
    text = element_text(family = "times", size = 7.5, color = "black"),
    axis.text.x = element_text(color = "black", size = 7.5),
    axis.text.y = element_text(color = "black", size = 7.5),
    plot.title = element_text(hjust = 0.5, size = 7.5),
    legend.position = "right",
    legend.title = element_text(size = 7.5),
    legend.text = element_text(size = 7.5),
    legend.key.size = unit(0.25, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
  )

# p_top <- p_go + p_kegg + 
#   plot_layout(widths = c(1.5, 1.2))


# p_figure_3 <- p_top / p_ridge + 
#   plot_layout(heights = c(1, 1)) +
#   plot_annotation(tag_levels = list(c("A", "B", "C"))) & 
#   theme(plot.tag = element_text(size = 9, family = "Arial", face = "bold"))

# print(p_figure_3)

save_plot(
  p_gsea,
  "Figure_Enrichment_Landscape.pdf",
  width = 80,
  height = 80,
  units = "mm"
)
