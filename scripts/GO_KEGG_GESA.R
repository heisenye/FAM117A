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

load("output/FAM117A_Enrichment_Data.RData")

target_gene <- "FAM117A"

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_expr.rds")) |> t()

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
if (!is.null(gse_go)) gse_go <- setReadable(gse_go, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

gse_kegg <- gseKEGG(
  geneList     = gene_list_gsea,
  organism     = "hsa",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)
if (!is.null(gse_kegg)) gse_kegg <- setReadable(gse_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

save(ego, ekegg, gse_go, gse_kegg, file = glue("{processed_data_dir}/FAM117A_Enrichment_Data.RData"))
