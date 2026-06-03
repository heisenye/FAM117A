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

cor <- stats::cor(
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


mat_geo_expr <- readRDS(glue("{processed_data_dir}/geo_luad_tumor_expr.rds")) |> t()

cor_geo <-  stats::cor(
  mat_geo_expr[, target_gene],
  mat_geo_expr,
  method = "pearson",
  use = "complete.obs"
)

df_cor_geo <- data.frame(
  symbol = colnames(mat_geo_expr),
  cor = as.numeric(cor_geo)
) |>
  filter(symbol != target_gene) |>
  filter(!is.na(cor)) |>
  arrange(desc(cor))

top_500_genes_geo <- head(df_cor_geo$symbol, 500)

gene_ids_geo <- bitr(
  top_500_genes_geo,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
) |>
  distinct(ENTREZID, .keep_all = TRUE)

ego_geo <- enrichGO(
  gene = gene_ids_geo$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

ekegg_geo <- enrichKEGG(
  gene = gene_ids_geo$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)

# KEGG 结果转成 symbol，可选
if (!is.null(ekegg_geo) && nrow(ekegg_geo@result) > 0) {
  ekegg_geo <- setReadable(
    ekegg_geo,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID"
  )
}

# ========== GEO GSEA: GO / KEGG ==========
all_gene_ids_geo <- bitr(
  df_cor_geo$symbol,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gsea_geo <- all_gene_ids_geo |>
  inner_join(df_cor_geo, by = c("SYMBOL" = "symbol")) |>
  arrange(desc(cor)) |>
  distinct(ENTREZID, .keep_all = TRUE)

gene_list_gsea_geo <- gsea_geo$cor
names(gene_list_gsea_geo) <- gsea_geo$ENTREZID
gene_list_gsea_geo <- sort(gene_list_gsea_geo, decreasing = TRUE)

set.seed(1234)

gse_go_geo <- gseGO(
  geneList     = gene_list_gsea_geo,
  OrgDb        = org.Hs.eg.db,
  ont          = "BP",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

if (!is.null(gse_go_geo) && nrow(gse_go_geo@result) > 0) {
  gse_go_geo <- setReadable(gse_go_geo, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  gse_go_geo@result <- gse_go_geo@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

gse_kegg_geo <- gseKEGG(
  geneList     = gene_list_gsea_geo,
  organism     = "hsa",
  minGSSize    = 10,
  maxGSSize    = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)

if (!is.null(gse_kegg_geo) && nrow(gse_kegg_geo@result) > 0) {
  gse_kegg_geo <- setReadable(gse_kegg_geo, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  gse_kegg_geo@result <- gse_kegg_geo@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

# ========== GEO Hallmark GSEA ==========
gene_list_hallmark_geo <- df_cor_geo$cor
names(gene_list_hallmark_geo) <- df_cor_geo$symbol
gene_list_hallmark_geo <- sort(gene_list_hallmark_geo, decreasing = TRUE)
gene_list_hallmark_geo <- gene_list_hallmark_geo[!duplicated(names(gene_list_hallmark_geo))]

set.seed(1234)

gse_hallmark_geo <- GSEA(
  geneList     = gene_list_hallmark_geo,
  TERM2GENE    = hallmark_sets,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize    = 10,
  maxGSSize    = 500,
  eps          = 0,
  verbose      = FALSE
)

if (!is.null(gse_hallmark_geo) && nrow(gse_hallmark_geo@result) > 0) {
  gse_hallmark_geo@result <- gse_hallmark_geo@result |>
    filter(NES > 0) |>
    arrange(p.adjust)
}

# 保存
save(
  ego_geo,
  ekegg_geo,
  gse_go_geo,
  gse_kegg_geo,
  gse_hallmark_geo,
  df_cor_geo,
  file = glue("{processed_data_dir}/FAM117A_GEO_Enrichment_Data.RData")
)
