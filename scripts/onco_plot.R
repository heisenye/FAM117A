source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(rlang)
library(tidyverse, quietly = TRUE, warn.conflicts = FALSE)
library(ggplot2)
library(survminer)
library(survival)
library(ggpubr)
library(ggtext)      
library(glue)        
library(patchwork)   

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

target_genes_cols <- readRDS(glue("{processed_data_dir}/target_gene_cols.rds"))
target_gene <- select_it(target_genes_cols)
target_drugs <- c("Cisplatin_1005", "Paclitaxel_1080")

df_ic50 <- read_csv(glue("{processed_data_dir}/DrugPredictions.csv"), show_col_types = FALSE) |> dplyr::rename(sample = 1)
df_tide <- read_tsv(glue("{processed_data_dir}/TIDE_results.csv"), show_col_types = FALSE) |> dplyr::rename(sample = 1) |> mutate(sample = str_replace_all(sample, "\\.", "-"))

df_tcga_ready <- readRDS(glue("{processed_data_dir}/tcga_luad_ready.rds"))


df_tcga_cat <- df_tcga_ready |>
  inner_join(
    df_ic50,
    by = "sample"
  ) |>
  # inner_join(
  #   df_tide,
  #   by = "sample",
  # ) |>
  mutate(
    Expr_Continuous = FAM117A,
    Expr_Group = ifelse(
      FAM117A < median(FAM117A, na.rm = TRUE),
      "Low",
      "High"
    ),
    Expr_Group = factor(Expr_Group, levels = c("Low", "High")),
    `CD8A/B` = (CD8A + CD8B) / 2
  ) |>
  dplyr::select(
    sample,
    Expr_Group,
    Expr_Continuous,
    CD274,
    `CD8A/B`,
    all_of(target_drugs)
  ) |>
  pivot_longer(
    cols = all_of(target_drugs),
    names_to = "Drug",
    values_to = "IC50"
  ) |>
  mutate(
    Drug = str_remove(Drug, "_\\d+")
  )

df_immune_long <- df_tcga_cat |> 
  distinct(sample, .keep_all = TRUE) |>
  pivot_longer(
    cols = c("CD274", "CD8A/B"),
    names_to = "Marker",
    values_to = "Expression"
  ) |>
  mutate(
    Marker = factor(Marker, levels = c("CD274", "CD8A/B"))
  )

p_drug_box <- ggplot(df_tcga_cat, aes(x = Expr_Group, y = IC50, fill = Expr_Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
  facet_wrap(~ Drug, scales = "free_y", ncol = 2) +
  labs(
    x = "*FAM117A* Expression Group", 
    y = "Estimated ln(IC50)"
  ) +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_text(color = "black", size = 9),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  ) +
  stat_compare_means(
    label.y.npc = 0.95,
    method = "wilcox.test", 
    label = "p.format",
    hjust = 0.5,
    size = 3 ,
    family = "times"
  )

p_drug_scatter <- ggplot(df_tcga_cat, aes(x = Expr_Continuous, y = IC50)) +
  geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
  geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
  facet_wrap(~ Drug, scales = "free_y", ncol = 2) +
  labs(
    x = "*FAM117A* Expression Level", 
    y = "Estimated ln(IC50)"
  ) +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_text(color = "black", size = 9),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  ) +
  stat_cor(
    method = "spearman", 
    color = "black",
    size = 3, 
    label.y.npc = "top",
    family = "times"
  )
p_immune_box <- ggplot(df_immune_long, aes(x = Expr_Group, y = Expression, fill = Expr_Group)) +
  geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
  facet_wrap(~ Marker, scales = "free_y", ncol = 2) +
  labs(x = glue("*{target_gene}* Expression Group"), y = "Expression Level") +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_text(color = "black", size = 9),
    axis.line = element_line(linewidth = 0.3, color = "black"),
    axis.ticks = element_line(linewidth = 0.3, color = "black"),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  ) +
  stat_compare_means(label.y.npc = 0.95,method = "wilcox.test", label = "p.format", hjust = 0.5, size = 3, family = "times")
p_immune_scatter <- ggplot(df_immune_long, aes(x = Expr_Continuous, y = Expression)) +
  geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
  geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
  facet_wrap(~ Marker, scales = "free_y", ncol = 2) +
  labs(x = glue("*{target_gene}* Expression Level"), y = "Expression Level") +
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "times", color = "black"),
    axis.text = element_text(color = "black", size = 9),
    axis.title.x = element_markdown(color = "black", size = 9),
    axis.title.y = element_text(color = "black", size = 9),
    strip.background = element_rect(fill = "#f2f2f2", color = "black", linewidth = 0.3),
    strip.text = element_text(size = 9),
    legend.position = "none"
  ) +
  stat_cor(method = "spearman", color = "black", size = 3, label.y.npc = "top", family = "times")

p_combined <- (p_immune_box | p_immune_scatter) / (p_drug_box | p_drug_scatter) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(plot.tag = element_text(size = 9, family = "Arial", face = "bold"))

save_plot(
  "_Figure_Drug_Immune.pdf", 
  plot = p_combined,
  width = 160,
  height = 120,
  units = "mm"
)

# p_combined_1 <- (p_drug_box | p_drug_scatter) + 
#   plot_annotation(
#     tag_levels = 'a',
#     tag_suffix = ')',
#     tag_prefix = '('
#   ) &
#   theme(plot.tag = element_text(size = 9, family = "times"))

# p_combined_2 <- (p_immune_box | p_immune_scatter) + 
#   plot_annotation(
#     tag_levels = 'a',
#     tag_suffix = ')',
#     tag_prefix = '('
#   ) &
#   theme(plot.tag = element_text(size = 9, family = "times"))

# save_plot(
#   "_Figure_Drug.pdf", 
#   plot = p_combined_1,
#   width = 160,
#   height = 60,
#   units = "mm"
# )

# save_plot(
#   "_Figure_Immune.pdf", 
#   plot = p_combined_2,
#   width = 160,
#   height = 60,
#   units = "mm"
# )
# p_combined <- (p_drug_box | p_drug_scatter) / (p_immune_box | p_immune_scatter) +
#   plot_layout(heights = c(1, 1)) +
#   plot_annotation(
#     tag_levels = 'a',
#     tag_suffix = ')',
#     tag_prefix = '('
#   ) & 
#   theme(plot.tag = element_text(size = 9, family = "times"))

# save_plot("Figure_Drug_Immune_2Rows_Final.pdf", 
#   plot = p_combined, 
#   width = 160,   # 因为现在一排有 4 个子图 (2分面 + 2分面)，适当放宽图幅避免挤压
#   height = 120,  # 只有两行，高度可以压短
#   units = "mm"
# )
# p_cd274_box <- ggplot(
#   df_tcga_cat |> distinct(sample, .keep_all = TRUE), 
#   aes(x = Expr_Group, y = CD274, fill = Expr_Group)
# ) +
#   geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
#   scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
#   labs(x = "*FAM117A* Expression Group", y = "PD-L1 (*CD274*) Expression") +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "times"), 
#     axis.text.x = element_text(size = 8),
#     axis.text.y = element_text(size = 8),
#     axis.title.x = element_markdown(size = 8),
#     axis.title.y = element_markdown(size = 8),
#     legend.position = "none"
#   ) +
#   stat_compare_means(method = "wilcox.test", label = "p.format", size = 3)

# p_cd274_scatter <- ggplot(
#   df_tcga_cat |> distinct(sample, .keep_all = TRUE), 
#   aes(x = Expr_Continuous, y = CD274)
# ) +
#   geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
#   geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
#   labs(x = "*FAM117A* Expression Level", y = "PD-L1 (*CD274*) Expression") +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "times"),
#     axis.text = element_text(size = 8),
#     axis.title.x = element_markdown(size = 8),
#     axis.title.y = element_markdown(size = 8),
#   ) +
#   stat_cor(method = "spearman", size = 3)

# p_cd274_box <- ggplot(
#   df_tcga_cat |> distinct(sample, .keep_all = TRUE), 
#   aes(x = Expr_Group, y = CD274, fill = Expr_Group)
# ) +
#   geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
#   scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
#   labs(x = "*FAM117A* Expression Group", y = "PD-L1 (*CD274*) Expression") +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "times"), 
#     axis.text.x = element_text(size = 8),
#     axis.text.y = element_text(size = 8),
#     axis.title.x = element_markdown(size = 8),
#     axis.title.y = element_markdown(size = 8),
#     legend.position = "none"
#   ) +
#   stat_compare_means(method = "wilcox.test", label = "p.format", size = 3)

# p_cd8_scatter <- ggplot(
#   df_tcga_cat |> distinct(sample, .keep_all = TRUE), 
#   aes(x = Expr_Continuous, y = CD8)
# ) +
#   geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
#   geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
#   labs(x = "*FAM117A* Expression Level", y = "PD-L1 (*CD274*) Expression") +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "times"),
#     axis.text = element_text(size = 8),
#     axis.title.x = element_markdown(size = 8),
#     axis.title.y = element_markdown(size = 8),
#   ) +
#   stat_cor(method = "spearman", size = 3)

# p_cd8_scatter <- ggplot(
#   df_tcga_cat |> distinct(sample, .keep_all = TRUE), 
#   aes(x = Expr_Continuous, y = CD8)
# ) +
#   geom_point(color = "#0072B2", alpha = 0.5, size = 0.5) +
#   geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray", alpha = 0.5, linewidth = 0.5) +
#   labs(x = "*FAM117A* Expression Level", y = "PD-L1 (*CD274*) Expression") +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "times"),
#     axis.text = element_text(size = 8),
#     axis.title.x = element_markdown(size = 8),
#     axis.title.y = element_markdown(size = 8),
#   ) +
#   stat_cor(method = "spearman", size = 3)

# p_combined <- p_drug_box | p_drug_scatter / (p_cd274_box | p_cd8_box) | () +
#   plot_annotation(tag_levels = 'A') & 
#   theme(plot.tag = element_text(size = 12, face = "bold", family = "times"))


# save_plot("Figure_Drug_Response_FAM117A_Final.pdf", 
#   plot = p_combined, 
#   width = 170, 
#   height = 210, 
#   units = "mm"
# )