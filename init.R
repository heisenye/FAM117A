#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(stringr)
  library(cli)
  library(purrr)
})

option_list <- list(
  make_option(c("-g", "--genes"), type = "character", default = NULL,
    help = "Comma-separated list of target genes (e.g., FAM117A,TP53) [Required]", 
    metavar = "character"),
              
  make_option(c("-t", "--tumor"), type = "character", default = "LUAD",
    help = "Tumor type abbreviation [Default: %default]", 
    metavar = "character"),
              
  make_option(c("-a", "--accession"), type = "character", default = NULL,
    help = "GEO accession number (e.g., GSE68465) [Required]", 
    metavar = "character")
)

opt_parser <- OptionParser(
  option_list = option_list,
  description = "A configuration generator for tumor bioinformatics analysis pipeline.\n"
)
opt <- parse_args(opt_parser)

if (is.null(opt$genes) || is.null(opt$accession)) {
  print_help(opt_parser)
  cli_abort(c(
    "x" = "Missing required arguments.",
    "i" = "Please provide both {.arg --genes} and {.arg --accession}."
  ))
}

cli_h1("Initializing Project Configuration")

target_genes <- opt$genes |>
  str_split(",") |>
  unlist() |>
  str_trim()

cli_alert_info("Target genes: {.val {paste(target_genes, collapse = ', ')}}")
cli_alert_info("Tumor type: {.val {opt$tumor}}")
cli_alert_info("GEO Accession: {.val {opt$accession}}")

paths <- list(
  data_path = "data",
  output_path = "output",
  processed_data_path = "processed_data",
  onco_data_path = "onco_data"
)

cli_h2("Checking Directories")
walk(paths, function(p) {
  if (!dir.exists(p)) {
    dir.create(p, recursive = TRUE)
    cli_alert_success("Created directory: {.file {p}}")
  } else {
    cli_alert_info("Directory already exists: {.file {p}}")
  }
})

config_data <- list(
  target_genes = target_genes,
  tumor_type = opt$tumor,
  geo_accession = opt$accession,
  paths = paths
)

write_yaml(config_data, "config.yaml")

cli_alert_success("Configuration successfully written to {.file config.yaml}")