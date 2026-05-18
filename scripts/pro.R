library(yaml)
library(tidyverse, quietly = TRUE)
library(org.Hs.eg.db)
library(cli)
library(glue)

config <- read_yaml("config.yaml")
data_dir <- config$paths$data_path
processed_data_dir <- config$paths$processed_data_path

prot_icpc_normal <- readr::read_tsv(
  glue("{data_dir}/HS_CPTAC_ICPC_LUAD_proteome_NArm_Normal.cct.txt"),
  show_col_types = FALSE
)

prot_icpc_tumor <- readr::read_tsv(
  glue("{data_dir}/HS_CPTAC_ICPC_LUAD_proteome_NArm_Tumor.cct.txt"),
  show_col_types = FALSE
)

fam_icpc_normal <- prot_icpc_normal |>
  dplyr::filter(IDX == "FAM117A") |>
  tidyr::pivot_longer(
    cols = -IDX,
    names_to = "sample",
    values_to = "protein"
  ) |>
  dplyr::mutate(Group = "Normal")

fam_icpc_tumor <- prot_icpc_tumor |>
  dplyr::filter(IDX == "FAM117A") |>
  tidyr::pivot_longer(
    cols = -IDX,
    names_to = "sample",
    values_to = "protein"
  ) |>
  dplyr::mutate(Group = "Tumor")

df_icpc_fam117a <- dplyr::bind_rows(fam_icpc_normal, fam_icpc_tumor) |>
  dplyr::mutate(
    protein = as.numeric(protein),
    Group = factor(Group, levels = c("Normal", "Tumor"))
  ) |>
  tidyr::drop_na(protein)

wilcox_res <- wilcox.test(protein ~ Group, data = df_icpc_fam117a)

p_label <- ifelse(
  wilcox_res$p.value < 0.001,
  "P < 0.001",
  glue("P = {sprintf('%.3f', wilcox_res$p.value)}")
)

# 加样本量标签
group_n <- df_icpc_fam117a |>
  dplyr::count(Group) |>
  dplyr::mutate(
    Group_label = glue("{Group}\n(n={n})")
  )

df_icpc_plot <- df_icpc_fam117a |>
  dplyr::left_join(group_n, by = "Group") |>
  dplyr::mutate(
    Group_label = factor(
      Group_label,
      levels = group_n$Group_label
    )
  )

# 设定P值位置
y_min <- min(df_icpc_plot$protein, na.rm = TRUE)
y_max <- max(df_icpc_plot$protein, na.rm = TRUE)
y_pos <- y_min + 0.95 * (y_max - y_min)

p_cptac_icpc <- draw_group_violin_plot(
  df_icpc_fam117a,
  x_var = "Group",
  y_var = "protein",
  cfg = list(
    title = "CPTAC-ICPC-LUAD",
    y_title = "*FAM117A* protein abundance<br>(TMT log<sub>2</sub> ratio)",
    x_title = NULL,
    color_palette = c(
      "Normal" = "#0072B2",
      "Tumor" = "#D55E00"
    ),
    stat_method = "wilcox.test",
    show_n = TRUE,
    p_y_mult = 1.05
  )
)

p_cptac_icpc

save_plot(
  p_cptac_icpc,
  "__CPTAC_ICPC_FAM117A_protein.pdf",
  width = 75,
  height = 65,
  units = "mm"
)