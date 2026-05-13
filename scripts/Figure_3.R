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

load("output/FAM117A_Enrichment_Data.RData")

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
  scale_x_continuous(n.breaks = 2) +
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
  scale_x_continuous(n.breaks = 3) +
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
gse_kegg@result$Description[2] <- "GPI-anchor biosynthesis"
p_ridge <- ridgeplot(gse_kegg, showCategory = 10) +
  theme_bw() +
  labs(
    x = "Enrichment Score",
  ) +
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

p_top <- p_go + p_kegg + 
  plot_layout(widths = c(1.5, 1.2))

# 第二步：将上方合并图与下方 Ridge 图纵向堆叠
# / 表示上下堆叠
p_figure_3 <- p_top / p_ridge + 
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C"))) & 
  theme(plot.tag = element_text(size = 9, family = "Arial", face = "bold"))

print(p_figure_3)

save_plot(
  p_figure_3,
  "Figure_Autophagy_Enrichment_Landscape.pdf",
  width = 180,
  height = 180,
  units = "mm"
)
