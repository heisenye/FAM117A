library(yaml)
library(tidyverse, quietly = TRUE)
library(org.Hs.eg.db)
library(AnnotationDbi, warn.conflicts = FALSE)
library(GEOquery)
library(cli)
library(glue)

config <- read_yaml("config.yaml")
data_dir <- config$paths$data_path
processed_data_dir <- config$paths$processed_data_path
geo_accession <- config$geo_accession

target_gene_cols <- config$target_genes
target_genes_mut <- config$target_genes_mut
clinical_cols <- c(
  "OS",
  "OS.time",
  "Gender",
  "Age",
  "Stage"
)

if (!dir.exists(processed_data_dir)) dir.create(processed_data_dir)

saveRDS(target_gene_cols, file = glue("{processed_data_dir}/target_gene_cols.rds")) # nolint: line_length_linter.

df_tcga_expr_raw <- read_tsv(
  glue("{data_dir}/TCGA-LUAD.star_counts.tsv.gz"),
  show_col_types = FALSE
)
df_tcga_surv <- read_tsv(
  glue("{data_dir}/TCGA-LUAD.survival.tsv.gz"),
  show_col_types = FALSE
)
df_tcga_meta_raw <- read_tsv(
  glue("{data_dir}/TCGA-LUAD.clinical.tsv.gz"),
  show_col_types = FALSE
)
df_tcga_mutation_raw <- read_tsv(
  glue("{data_dir}/TCGA-LUAD.somaticmutation_wxs.tsv.gz"),
  show_col_types = FALSE
)

# df_tcga_mutation <- df_tcga_mutation_raw |>
#   filter(
#     gene %in% c("TP53", "EGFR", "KRAS")
#   ) |>
#   filter(
#     effect != "synonymous_variant"
#   ) |>
#   mutate(
#     Status = "Mut"
#   ) |>
#   distinct(
#     sample, gene, Status
#   ) |>
#   pivot_wider(
#     names_from = gene,
#     values_from = Status,
#     names_glue = "{gene}_Status",
#     values_fill = "WT"
#   ) |>
#   mutate(
#     across(
#       all_of(target_genes_mut),
#       \(x) factor(x, levels = c("WT", "Mut"))
#     )
#   )


df_tcga_surv$OS.time <- round(df_tcga_surv$OS.time / 30.4375)

df_tcga_meta <- df_tcga_meta_raw |>
  mutate(
    Age = age_at_earliest_diagnosis_in_years.diagnoses.xena_derived,
    Gender = str_to_title(gender.demographic),
    Gender = factor(Gender, levels = c("Male", "Female")),
    Stage = case_when(
      str_detect(ajcc_pathologic_stage.diagnoses, "(?i)Stage iv") ~ "Stage IV",
      str_detect(ajcc_pathologic_stage.diagnoses, "(?i)Stage iii") ~ "Stage III",
      str_detect(ajcc_pathologic_stage.diagnoses, "(?i)Stage ii") ~ "Stage II",
      str_detect(ajcc_pathologic_stage.diagnoses, "(?i)Stage i") ~ "Stage I",
      TRUE ~ NA_character_
    ),
    Stage = factor(Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV")),
  ) |>
  dplyr::select(
    sample,
    Age,
    Gender,
    Stage,
  )

df_tcga_expr <- df_tcga_expr_raw |>
  mutate(
    Gene_Symbol = mapIds(
      org.Hs.eg.db,
      keys = str_remove(Ensembl_ID, "\\..*"),
      keytype = "ENSEMBL",
      column = "SYMBOL",
      multiVals = "first"
    )
  ) |>
  dplyr::select(Gene_Symbol, everything(), -Ensembl_ID, matches("^TCGA-.{7}-(01|11)")) |> # nolint: line_length_linter.
  filter(!is.na(Gene_Symbol)) |>
  mutate(rowMean = rowMeans(across(where(is.numeric)))) |>
  group_by(Gene_Symbol) |>
  slice_max(order_by = rowMean, n = 1, with_ties = FALSE) |>
  ungroup() |>
  dplyr::select(-rowMean)

mat_tcga_expr <- df_tcga_expr |>
  as.data.frame() |>
  column_to_rownames("Gene_Symbol") |>
  as.matrix()

tumor_cols <- colnames(mat_tcga_expr)[
  str_sub(colnames(mat_tcga_expr), 14, 15) == "01"
]

mat_tcga_tumor_expr <- mat_tcga_expr[, tumor_cols, drop = FALSE]

df_tcga_ready <- df_tcga_expr |>
  pivot_longer(
    cols = -Gene_Symbol,
    names_to = "sample",
    values_to = "expression"
  ) |>
  pivot_wider(
    names_from = Gene_Symbol,
    values_from = expression
  ) |>
  filter(str_sub(sample, 14, 15) == "01") |>
  arrange(sample) |>
  group_by(sample) |>
  dplyr::slice(1) |>
  ungroup() |>
  inner_join(
    df_tcga_surv,
    by = "sample"
  ) |>
  inner_join(
    df_tcga_meta,
    by = "sample"
  ) |>
  relocate(
    sample,
    all_of(target_gene_cols),
    OS,
    OS.time,
    Age,
    Gender,
    Stage
  )

all_tcga_tumor_samples <- df_tcga_ready |>
  dplyr::select(sample)

samples_with_mut_data <- intersect(
  all_tcga_tumor_samples$sample,
  unique(df_tcga_mutation_raw$sample)
)

df_tcga_mutation_long <- df_tcga_mutation_raw |>
  filter(gene %in% c("TP53", "EGFR", "KRAS")) |>
  filter(effect != "synonymous_variant") |>
  mutate(Status = "Mut") |>
  distinct(sample, gene, Status)

df_tcga_mutation <- tibble(sample = samples_with_mut_data) |>
  tidyr::crossing(gene = c("TP53", "EGFR", "KRAS")) |>
  left_join(
    df_tcga_mutation_long,
    by = c("sample", "gene")
  ) |>
  mutate(Status = if_else(is.na(Status), "WT", Status)) |>
  pivot_wider(
    names_from = gene,
    values_from = Status,
    names_glue = "{gene}_Status"
  ) |>
  mutate(
    across(
      all_of(target_genes_mut),
      \(x) factor(x, levels = c("WT", "Mut"))
    )
  )

saveRDS(df_tcga_mutation, file = glue("{processed_data_dir}/tcga_luad_mut.rds"))
saveRDS(df_tcga_meta, file = glue("{processed_data_dir}/tcga_luad_meta.rds"))
saveRDS(mat_tcga_expr, file = glue("{processed_data_dir}/tcga_luad_expr.rds"))
saveRDS(mat_tcga_tumor_expr, file = glue("{processed_data_dir}/tcga_luad_tumor_expr.rds"))
saveRDS(df_tcga_ready, file = glue("{processed_data_dir}/tcga_luad_ready.rds"))
rm(df_tcga_expr_raw, df_tcga_surv, df_tcga_meta_raw)

cli_alert_success("TCGA_LUAD processing finished. Tumor samples: {.val {nrow(df_tcga_ready)}}; Total genes: {.val {nrow(mat_tcga_expr)}}")

gset <- getGEO(config$geo_accession, destdir = data_dir, getGPL = TRUE)[[1]]

mat_geo_expr_raw <- exprs(gset)
df_geo_anno <- fData(gset)
df_geo_meta_raw <- pData(gset)

df_geo_meta <- df_geo_meta_raw |>
  rownames_to_column("sample") |>
  mutate(
    Age = as.numeric(`age:ch1`),
    Gender = `Sex:ch1`,
    State = if_else(
      `disease_state:ch1` == "Lung Adenocarcinoma",
      "Tumor",
      "Normal"
    ),
    State = factor(State, levels = c("Tumor", "Normal")),
    Stage_raw = `disease_stage:ch1`,
    T_stage = as.numeric(str_extract(Stage_raw, "(?<=pT)\\d")),
    N_stage = as.numeric(str_extract(Stage_raw, "(?<=pN)\\d")),
    Stage = case_when(
      N_stage == 0 & T_stage %in% c(1, 2) ~ "Stage I",
      (N_stage == 1 & T_stage %in% c(1, 2)) | (N_stage == 0 & T_stage == 3) ~ "Stage II",
      N_stage %in% c(2, 3) ~ "Stage III",
      T_stage == 4 ~ "Stage III",
      T_stage == 3 & N_stage == 1 ~ "Stage III",
      TRUE ~ NA_character_
    ),
    Stage = factor(Stage, levels = c("Stage I", "Stage II", "Stage III")),
    OS = if_else(
      str_detect(`vital_status:ch1`, "Alive"),
      0,
      1
    ),
    OS.time = if_else(
      State == "Tumor",
      parse_number(`months_to_last_contact_or_death:ch1`),
      NA_real_
    )
  ) |>
  dplyr::select(
    sample,
    Age,
    Gender,
    Stage,
    State,
    OS,
    OS.time
  )

df_geo_expr <- mat_geo_expr_raw |>
  as.data.frame() |>
  rownames_to_column("Probe_ID") |>
  inner_join(
    df_geo_anno |>
      dplyr::select(ID, Gene_Symbol = `Gene Symbol`),
    by = c("Probe_ID" = "ID")
  ) |>
  filter(!is.na(Gene_Symbol) & Gene_Symbol != "") |>
  mutate(
    Gene_Symbol = str_split_i(Gene_Symbol, "///", 1)
  ) |>
  mutate(
    rowMean = rowMeans(across(where(is.numeric)))
  ) |>
  group_by(Gene_Symbol) |>
  slice_max(order_by = rowMean, n = 1, with_ties = FALSE) |>
  ungroup() |>
  dplyr::select(-rowMean, -Probe_ID) |>
  relocate(Gene_Symbol)

mat_geo_expr <- df_geo_expr |>
  column_to_rownames("Gene_Symbol") |>
  as.matrix() |>
  (\(x) log2(x + 1))()

mat_geo_tumor_expr <- mat_geo_expr |>
  (\(x) x[, df_geo_meta$State == "Tumor", drop = FALSE])()

df_geo_ready <- mat_geo_expr |>
  as.data.frame() |>
  rownames_to_column("Gene_Symbol") |>
  pivot_longer(
    cols = -Gene_Symbol,
    names_to = "sample",
    values_to = "expression"
  ) |>
  pivot_wider(
    names_from = Gene_Symbol,
    values_from = expression
  ) |>
  inner_join(
    df_geo_meta,
    by = "sample"
  ) |>
  filter(
    str_detect(
      State,
      "Tumor"
    )
  )

saveRDS(mat_geo_expr, file = glue("{processed_data_dir}/geo_luad_expr.rds"))
saveRDS(mat_geo_tumor_expr, file = glue("{processed_data_dir}/geo_luad_tumor_expr.rds"))
saveRDS(df_geo_meta, file = glue("{processed_data_dir}/geo_luad_meta.rds"))
saveRDS(df_geo_ready, file = glue("{processed_data_dir}/geo_luad_ready.rds"))
rm(mat_geo_expr_raw, df_geo_anno, df_geo_meta_raw, gset)

cli_alert_success("GEO processing finished. Total samples: {.val {nrow(df_geo_ready)}}; Total genes: {.val {nrow(mat_geo_expr)}}")
