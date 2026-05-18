library(yaml)
library(oncoPredict)
library(tidyverse, quietly = TRUE)
library(cli)
library(glue)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path
onco_data_dir <- config$paths$onco_data_path

mat_train_expr <- readRDS(glue("{onco_data_dir}/GDSC2_Expr (RMA Normalized and Log Transformed).rds"))
mat_train_res <- readRDS(glue("{onco_data_dir}/GDSC2_Res.rds"))

mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))

calcPhenotype(
  trainingExprData = mat_train_expr,
  trainingPtype = mat_train_res,
  testExprData = mat_tcga_expr,
  batchCorrect = "eb",
  powerTransformPhenotype = TRUE,
  removeLowVaryingGenes = 0.2, 
  minNumSamples = 10,
  printOutput = TRUE,
  removeLowVaringGenesFrom = "homogenizeData"
)
