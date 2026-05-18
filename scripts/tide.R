library(yaml)

config <- read_yaml("config.yaml")
processed_data_dir <- config$paths$processed_data_path

# mat_tcga_expr <- readRDS(glue("{processed_data_dir}/tcga_luad_expr.rds"))

# mat_tide <- t(apply(mat_tcga_expr, 1, function(x) x - mean(x, na.rm = TRUE)))

# write.table(mat_tide, file = "TCGA_LUAD_for_TIDE.txt", sep = "\t", quote = FALSE, col.names = NA)


tide_res <- read_tsv("processed_data/TIDE_results.csv", show_col_types = FALSE) |> 
  rename(sample = 1) |> 
  mutate(sample = str_replace_all(sample, "\\.", "-"))


group_data <- df_tcga_cat |> 
  dplyr::select(sample, Expr_Group, Expr_Continuous) |> 
  distinct() |>
  mutate(sample = str_replace_all(sample, "\\.", "-"))

# 3. 重新合并数据
plot_tide_data <- group_data |> 
  inner_join(tide_res, by = "sample")

# ⚠️ 强力检查站：如果合并后没有数据，立刻提醒！
if(nrow(plot_tide_data) == 0) {
  stop("🚨 合并失败：plot_tide_data 行数为 0，请检查 tide_res 和 df_tcga_cat 的 sample 列格式是否依然不一致！")
}

# 【修复核心2】统一 TIDE 列名。无论 tidepy 吐出来的是 TIDE_score 还是 tide，全改成 TIDE
if("TIDE" %in% colnames(plot_tide_data) == FALSE) {
  # 寻找包含 tide 字符的列名（忽略大小写）并重命名
  tide_col <- grep("tide", colnames(plot_tide_data), ignore.case = TRUE, value = TRUE)[1]
  plot_tide_data <- plot_tide_data |> rename(TIDE = !!sym(tide_col))
}

# p_tide_scatter <- ggplot(plot_tide_data, aes(x = Expr_Continuous, y = CD274)) +
#   geom_point(color = "#0072B2", alpha = 0.5, size = 1) +
#   geom_smooth(method = "lm", color = "#D55E00", fill = "lightgray") +
#   theme_classic() +
#   stat_cor(method = "spearman", label.y.npc = "top")

# print(p_tide_scatter)

# p_tide <- ggplot(plot_tide_data, aes(x = Expr_Group, y = CD274, fill = Expr_Group)) +
#   geom_boxplot(outlier.shape = 16, outlier.size = 0.2, alpha = 0.8, width = 0.5, linewidth = 0.3) +
#   scale_fill_manual(values = c("Low" = "#0072B2", "High" = "#D55E00")) +
#   labs(
#     x = "*FAM117A* Expression Group", 
#     y = "TIDE Score",
#     title = "Immunotherapy Response Prediction"
#   ) +
#   theme_classic(base_size = 8) +
#   theme(
#     text = element_text(family = "Arial", color = "black"),
#     axis.text = element_text(color = "black", size = 7),
#     axis.title.x = element_markdown(color = "black", size = 8, face = "bold", margin = margin(t = 5)),
#     axis.title.y = element_text(color = "black", size = 8, face = "bold", margin = margin(r = 5)),
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 9, margin = margin(b = 10)),
#     axis.line = element_line(linewidth = 0.3, color = "black"),
#     axis.ticks = element_line(linewidth = 0.3, color = "black"),
#     legend.position = "none"
#   ) +
#   stat_compare_means(
#     method = "wilcox.test", 
#     label = "p.format",
#     hjust = 0.5,
#     size = 2.5 
#   )

# print(p_tide)


