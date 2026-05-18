library(yaml)
library(glue)
library(readr)
library(dplyr)
library(cli)

config <- read_yaml("config.yaml")
tumor_type <- config$tumor_type

url_tcga_expr <- glue("https://gdc.xenahubs.net/download/TCGA-{tumor_type}.star_counts.tsv.gz")
url_tcga_meta <- glue("https://gdc.xenahubs.net/download/TCGA-{tumor_type}.clinical.tsv.gz")
url_tcga_surv <- glue("https://gdc.xenahubs.net/download/TCGA-{tumor_type}.survival.tsv.gz")
url_tcga_mutation <- glue("https://gdc.xenahubs.net/download/TCGA-{tumor_type}.somaticmutation_wxs.tsv.gz")

if (!dir.exists("data")) dir.create("data")

file_tcga_meta <- glue("data/TCGA-{tumor_type}.clinical.tsv.gz")
file_tcga_surv <- glue("data/TCGA-{tumor_type}.survival.tsv.gz")
file_tcga_expr <- glue("data/TCGA-{tumor_type}.star_counts.tsv.gz")
file_tcga_mutation <- glue("data/TCGA-{tumor_type}.somaticmutation_wxs.tsv.gz")

options(timeout = 600)
if (!file.exists(file_tcga_expr)) {
  cli_alert_info("Downloading TCGA_{tumor_type} expression data...")
  download.file(url_tcga_expr, file_tcga_expr)
}

if (!file.exists(file_tcga_surv)) {
  cli_alert_info("Downloading TCGA_{tumor_type} survival data...")
  download.file(url_tcga_surv, file_tcga_surv)
}

if (!file.exists(file_tcga_meta)) {
  cli_alert_info("Downloading TCGA_{tumor_type} clinical data...")
  download.file(url_tcga_meta, file_tcga_meta)
}

if (!file.exists(file_tcga_mutation)) {
  cli_alert_info("Downloading TCGA_{tumor_type} mutation data...")
  download.file(url_tcga_mutation, file_tcga_mutation)
}
