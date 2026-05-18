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

config <- read_yaml("config.yaml")
target_gene_cols <- config$target_genes
processed_data_dir <- config$paths$processed_data_path
data_dir <- config$paths$data_path

target_gene <- "FAM117A"

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds")) |> t()

cor <- cor(
  mat_tcga_expr[, target_gene],
  mat_tcga_expr,
  method = "pearson",
  use = "complete.obs"
)

df_cor <- data.frame(
  symbol = colnames(cor),
  cor = as.numeric(cor)
) |>
  filter(symbol != target_gene) |>
  filter(!is.na(cor)) |>
  arrange(desc(cor))

top_500_genes <- head(df_cor$symbol, 500)

gene_ids <- bitr(
  top_500_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

ego <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

ekegg <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

all_gene_ids <- bitr(
  df_cor$symbol,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gsea <- all_gene_ids |>
  inner_join(df_cor, by = c("SYMBOL" = "symbol")) |>
  distinct(ENTREZID, .keep_all = TRUE)

gene_list_gsea <- gsea$cor
names(gene_list_gsea) <- gsea$ENTREZID
gene_list_gsea <- sort(gene_list_gsea, decreasing = TRUE)

hallmark_sets <- read.gmt(glue("{data_dir}/h.all.v2026.1.Hs.symbols.gmt"))

gene_list_hallmark <- df_cor$cor
names(gene_list_hallmark) <- df_cor$symbol
gene_list_hallmark <- sort(gene_list_hallmark, decreasing = TRUE)
gene_list_hallmark <- gene_list_hallmark[!duplicated(names(gene_list_hallmark))]

set.seed(1234)

gse_go <- gseGO(
  geneList     = gene_list_gsea,
  OrgDb        = org.Hs.eg.db,
  ont          = "BP",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)
if (!is.null(gse_go)) {
  gse_go <- setReadable(gse_go, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  gse_go@result <- gse_go@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

gse_kegg <- gseKEGG(
  geneList     = gene_list_gsea,
  organism     = "hsa",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)
if (!is.null(gse_kegg)) {
  gse_kegg <- setReadable(gse_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  gse_kegg@result <- gse_kegg@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

set.seed(1234)

gse_hallmark <- GSEA(
  geneList     = gene_list_hallmark,
  TERM2GENE    = hallmark_sets,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize    = 10,
  maxGSSize    = 500,
  eps          = 0,
  verbose      = FALSE
)

if (!is.null(gse_hallmark) && nrow(gse_hallmark@result) > 0) {
  gse_hallmark@result <- gse_hallmark@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

save(ego, ekegg, gse_go, gse_kegg, gse_hallmark, file = glue("{processed_data_dir}/FAM117A_Enrichment_Data.RData"))
