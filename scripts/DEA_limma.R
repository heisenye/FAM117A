source("scripts/plot_style.R")
source("scripts/utils.R")
library(yaml)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(limma)
library(cli)
library(glue)

config <- read_yaml("config.yaml")
data_dir <- config$paths$data_path
processed_data_dir <- config$paths$processed_data_path

draw_dea_volcano <- function(
  data,
  group,
  cohort_type = "Unknown",
  comparison = "Unknown",
  limit_x = 5,
  limit_y = 100,
  fc_threshold = 1,
  title = "TCGA-LUAD"
) {
  design <- model.matrix(~ 0 + group)
  if (comparison == "NvsT") {
    colnames(design) <- c("Normal", "Tumor")
    fit <- lmFit(data, design)
    mat_contrast <- makeContrasts(Tumor - Normal, levels = design)
  } else if (comparison == "S1vsS3") {
    colnames(design) <- c("S1", "S3")
    fit <- lmFit(data, design)
    mat_contrast <- makeContrasts(S3 - S1, levels = design)
  } else {
    cli_abort("Unknown comparison: {.val {comparison}}")
  }
  
  fit2 <- contrasts.fit(fit, mat_contrast)
  fit2 <- eBayes(fit2, trend = TRUE)

  df_deg <- topTable(
    fit2,
    coef = 1,
    n = Inf
  )

  print(head(df_deg))
  print(df_deg["FAM117A", ])

  plot_data <- df_deg |>
    rownames_to_column("symbol") |>
    mutate(
      change = case_when(
        adj.P.Val < 0.05 & logFC > fc_threshold~ "Up",
        adj.P.Val < 0.05 & logFC < -fc_threshold ~ "Down",
        TRUE ~ "None"
      ),
      is_target = if_else(symbol == "FAM117A", TRUE, FALSE),
      label = if_else(symbol == "FAM117A", symbol, NA_character_)
    ) |>
    arrange(match(change, c("None", "Down", "Up")), is_target)

  if (comparison == "NvsT") {
    scale <- list(
      scale_x_continuous(
        limits = c(-limit_x, limit_x),
        breaks = seq(-limit_x, limit_x, 2)
      ),
      scale_y_continuous(
        limits = c(0, limit_y),
        breaks = seq(0, limit_y, 25)
      )
    )
  } else if (comparison == "S1vsS3") {
    scale <- list(
      scale_x_continuous(
        limits = c(-limit_x, limit_x),
        n.breaks = 5
      ),
      scale_y_continuous(
        limits = c(0, limit_y),
        n.breaks = 5
      )
    )
  }

  p_volcano <- ggplot(
    plot_data,
    aes(x = logFC, y = -log10(adj.P.Val), color = change)
  ) +
    geom_point(aes(color = change), alpha = 0.5, size = 0.6) +
    
    geom_point(
      data = filter(plot_data, is_target),
      color = "black", fill = "#D55E00", shape = 21, size = 2, stroke = 0.6
    ) +
  geom_text_repel(
    aes(label = label),
    size = 3,
    fontface = "italic",
    color = "black",
    box.padding = 0.35,
    point.padding = 0.15,
    segment.color = "black",
    segment.size = 0.4,
    nudge_x = 0.3,
    nudge_y = 0.5,
    force = 3,
    min.segment.length = 0,
    family = "times"
  ) +
    scale_color_manual(
      values = c("None" = "#999999", "Down" = "#0072B2", "Up" = "#D55E00")
    ) +
    scale +
    geom_vline(xintercept = c(-fc_threshold, fc_threshold), lty = 2, col = "black", lwd = 0.4) +
    geom_hline(yintercept = -log10(0.05), lty = 2, col = "black", lwd = 0.4) +
    theme_classic() +
    labs(
      x = expression(log[2] ~ "Fold Change"),
      y = expression(-log[10] ~ "(Adjusted P-value)"),
      title = title
    ) +
    theme(
      text = element_text(family = "times", size = 9),
      axis.title = element_text(size = 9),
      axis.text = element_text(color = "black", size = 9),
      plot.title = element_text(hjust = 0.5, size = 9),
      legend.position = "none"
    )

  return(p_volcano)
}
