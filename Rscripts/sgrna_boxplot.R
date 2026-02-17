#!/usr/bin/env Rscript

# Load required libraries
library(ggplot2)
library(dplyr)

# ============================================================================
# INTERACTIVE USAGE:
# ============================================================================
# data <- read.table("/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/Day0_vs_Day15/paired.sgrna_summary.txt", 
#                     header = TRUE, 
#                     sep = "\t",
#                     stringsAsFactors = FALSE)
# 
# # Option 1: Violin plots (recommended for your data)
# p1 <- plot_sgrna_violins(data)
# print(p1)
# # Or save it:
# p1 <- plot_sgrna_violins(data, output_path = "~/sgrna_violins")
# 
# # Option 2: Truncated boxplots (focus on main distribution)
# p2 <- plot_sgrna_boxplots_truncated(data, ylim_percentile = 95)
# print(p2)
# # Or save it:
# p2 <- plot_sgrna_boxplots_truncated(data, output_path = "~/sgrna_boxplots_truncated", ylim_percentile = 95)
# 
# # Option 3: Ridge plots (needs ggridges package: install.packages("ggridges"))
# p3 <- plot_sgrna_ridges(data)
# print(p3)
# # Or save it:
# p3 <- plot_sgrna_ridges(data, output_path = "~/sgrna_ridges")
# 
# # Option 4: Summary bar plot (cleanest for comparing medians)
# p4 <- plot_sgrna_summary_bars(data)
# print(p4)
# # Or save it:
# p4 <- plot_sgrna_summary_bars(data, output_path = "~/sgrna_summary_bars")
# ============================================================================

#' Plot sgRNA Violin Plots by Category with Replicate Averaging
#'
#' Violin plots show the full distribution density, making it easier to see
#' differences in medians and distribution shapes when there are many outliers.
#'
#' @param data A dataframe containing columns 'sgrna' and 'LFC'
#' @param output_path Optional path to save plots (without extension)
#'
#' @return A ggplot object
#'
plot_sgrna_violins <- function(data, output_path = NULL) {
  
  # Process data (same as boxplot function)
  data <- data %>%
    mutate(
      base_sgrna = sub("_r[0-2]$", "", sgrna),
      replicate = sub(".*_(r[0-2])$", "\\1", sgrna)
    )
  
  data_averaged <- data %>%
    group_by(base_sgrna) %>%
    summarise(LFC = mean(LFC, na.rm = TRUE), .groups = 'drop')
  
  data_averaged <- data_averaged %>%
    mutate(category = case_when(
      grepl("negative_control", base_sgrna, ignore.case = FALSE) ~ "non-targeting",
      grepl("noncoding", base_sgrna, ignore.case = FALSE) ~ "noncoding",
      grepl("ncORF", base_sgrna, ignore.case = FALSE) ~ "ncORF",
      grepl("uORF", base_sgrna, ignore.case = FALSE) ~ "uORF",
      grepl("dORF", base_sgrna, ignore.case = FALSE) ~ "dORF",
      TRUE ~ "CDS"
    ))
  
  category_order <- c("non-targeting", "noncoding", "CDS", "ncORF", "uORF", "dORF")
  data_averaged$category <- factor(data_averaged$category, levels = category_order)
  data_averaged <- data_averaged %>% filter(!is.na(category))
  
  category_colors <- c(
    "CDS" = "#696969", "ncORF" = "#69BAEA", "uORF" = "#8D198D",
    "dORF" = "#D96F18", "non-targeting" = "black", "noncoding" = "grey"
  )
  
  # Create violin plot with boxplot overlay
  p <- ggplot(data_averaged, aes(x = category, y = LFC, fill = category)) +
    geom_violin(alpha = 0.6, scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.2, alpha = 0.8, outlier.size = 0.5, outlier.alpha = 0.2) +
    scale_fill_manual(values = category_colors) +
    labs(x = "Category", y = "Log2 Fold Change (LFC)", fill = "Category") +
    theme_classic() +
    theme(
      panel.border = element_rect(colour = "grey", fill = NA, linewidth = 1),
      axis.text = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )
  
  if (!is.null(output_path)) {
    ggsave(paste0(output_path, ".png"), p, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(paste0(output_path, ".pdf"), p, width = 8, height = 6, bg = "white")
    ggsave(paste0(output_path, ".svg"), p, width = 8, height = 6, bg = "white")
  }
  
  return(p)
}


#' Plot sgRNA Distributions with Truncated Y-axis
#'
#' Shows boxplots with y-axis limits set to focus on the main distribution,
#' excluding extreme outliers for better visibility of medians and quartiles.
#'
#' @param data A dataframe containing columns 'sgrna' and 'LFC'
#' @param output_path Optional path to save plots (without extension)
#' @param ylim_percentile Percentile for y-axis limits (default 99 = show 1-99th percentile)
#'
#' @return A ggplot object
#'
plot_sgrna_boxplots_truncated <- function(data, output_path = NULL, ylim_percentile = 99) {
  
  # Process data
  data <- data %>%
    mutate(
      base_sgrna = sub("_r[0-2]$", "", sgrna),
      replicate = sub(".*_(r[0-2])$", "\\1", sgrna)
    )
  
  data_averaged <- data %>%
    group_by(base_sgrna) %>%
    summarise(LFC = mean(LFC, na.rm = TRUE), .groups = 'drop')
  
  data_averaged <- data_averaged %>%
    mutate(category = case_when(
      grepl("negative_control", base_sgrna, ignore.case = FALSE) ~ "non-targeting",
      grepl("noncoding", base_sgrna, ignore.case = FALSE) ~ "noncoding",
      grepl("ncORF", base_sgrna, ignore.case = FALSE) ~ "ncORF",
      grepl("uORF", base_sgrna, ignore.case = FALSE) ~ "uORF",
      grepl("dORF", base_sgrna, ignore.case = FALSE) ~ "dORF",
      TRUE ~ "CDS"
    ))
  
  category_order <- c("non-targeting", "noncoding", "CDS", "ncORF", "uORF", "dORF")
  data_averaged$category <- factor(data_averaged$category, levels = category_order)
  data_averaged <- data_averaged %>% filter(!is.na(category))
  
  category_colors <- c(
    "CDS" = "#696969", "ncORF" = "#69BAEA", "uORF" = "#8D198D",
    "dORF" = "#D96F18", "non-targeting" = "black", "noncoding" = "grey"
  )
  
  # Calculate y-axis limits based on percentiles
  y_lower <- quantile(data_averaged$LFC, (100 - ylim_percentile) / 200, na.rm = TRUE)
  y_upper <- quantile(data_averaged$LFC, 1 - (100 - ylim_percentile) / 200, na.rm = TRUE)
  
  p <- ggplot(data_averaged, aes(x = category, y = LFC, fill = category)) +
    geom_boxplot(outlier.shape = NA) +  # Don't show outliers
    scale_fill_manual(values = category_colors) +
    coord_cartesian(ylim = c(y_lower, y_upper)) +
    labs(x = "Category", y = "Log2 Fold Change (LFC)", fill = "Category",
         caption = paste0("Y-axis truncated to ", ylim_percentile, "th percentile")) +
    theme_classic() +
    theme(
      panel.border = element_rect(colour = "grey", fill = NA, linewidth = 1),
      axis.text = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )
  
  if (!is.null(output_path)) {
    ggsave(paste0(output_path, ".png"), p, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(paste0(output_path, ".pdf"), p, width = 8, height = 6, bg = "white")
    ggsave(paste0(output_path, ".svg"), p, width = 8, height = 6, bg = "white")
  }
  
  return(p)
}


#' Plot sgRNA Density Ridges by Category
#'
#' Creates ridge plots (joyplots) showing distribution densities for each category,
#' making it easy to compare distributions and see median differences.
#' Requires the ggridges package.
#'
#' @param data A dataframe containing columns 'sgrna' and 'LFC'
#' @param output_path Optional path to save plots (without extension)
#'
#' @return A ggplot object
#'
plot_sgrna_ridges <- function(data, output_path = NULL) {
  
  if (!requireNamespace("ggridges", quietly = TRUE)) {
    stop("Package 'ggridges' is required. Install it with: install.packages('ggridges')")
  }
  library(ggridges)
  
  # Process data
  data <- data %>%
    mutate(
      base_sgrna = sub("_r[0-2]$", "", sgrna),
      replicate = sub(".*_(r[0-2])$", "\\1", sgrna)
    )
  
  data_averaged <- data %>%
    group_by(base_sgrna) %>%
    summarise(LFC = mean(LFC, na.rm = TRUE), .groups = 'drop')
  
  data_averaged <- data_averaged %>%
    mutate(category = case_when(
      grepl("negative_control", base_sgrna, ignore.case = FALSE) ~ "non-targeting",
      grepl("noncoding", base_sgrna, ignore.case = FALSE) ~ "noncoding",
      grepl("ncORF", base_sgrna, ignore.case = FALSE) ~ "ncORF",
      grepl("uORF", base_sgrna, ignore.case = FALSE) ~ "uORF",
      grepl("dORF", base_sgrna, ignore.case = FALSE) ~ "dORF",
      TRUE ~ "CDS"
    ))
  
  category_order <- c("non-targeting", "noncoding", "CDS", "ncORF", "uORF", "dORF")
  data_averaged$category <- factor(data_averaged$category, levels = rev(category_order))
  data_averaged <- data_averaged %>% filter(!is.na(category))
  
  category_colors <- c(
    "CDS" = "#696969", "ncORF" = "#69BAEA", "uORF" = "#8D198D",
    "dORF" = "#D96F18", "non-targeting" = "black", "noncoding" = "grey"
  )
  
  p <- ggplot(data_averaged, aes(x = LFC, y = category, fill = category)) +
    geom_density_ridges(alpha = 0.7, scale = 1.2, quantile_lines = TRUE, quantiles = 2) +
    scale_fill_manual(values = category_colors) +
    labs(x = "Log2 Fold Change (LFC)", y = "Category", fill = "Category") +
    theme_ridges() +
    theme(
      panel.border = element_rect(colour = "grey", fill = NA, linewidth = 1),
      axis.text = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, color = "black"),
      legend.position = "right"
    )
  
  if (!is.null(output_path)) {
    ggsave(paste0(output_path, ".png"), p, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(paste0(output_path, ".pdf"), p, width = 8, height = 6, bg = "white")
    ggsave(paste0(output_path, ".svg"), p, width = 8, height = 6, bg = "white")
  }
  
  return(p)
}


#' Plot sgRNA Summary Statistics Bar Plot
#'
#' Shows median values as bars with error bars representing quartiles or confidence intervals.
#' Very clean way to compare medians across categories.
#'
#' @param data A dataframe containing columns 'sgrna' and 'LFC'
#' @param output_path Optional path to save plots (without extension)
#'
#' @return A ggplot object
#'
plot_sgrna_summary_bars <- function(data, output_path = NULL) {
  
  # Process data
  data <- data %>%
    mutate(
      base_sgrna = sub("_r[0-2]$", "", sgrna),
      replicate = sub(".*_(r[0-2])$", "\\1", sgrna)
    )
  
  data_averaged <- data %>%
    group_by(base_sgrna) %>%
    summarise(LFC = mean(LFC, na.rm = TRUE), .groups = 'drop')
  
  data_averaged <- data_averaged %>%
    mutate(category = case_when(
      grepl("negative_control", base_sgrna, ignore.case = FALSE) ~ "non-targeting",
      grepl("noncoding", base_sgrna, ignore.case = FALSE) ~ "noncoding",
      grepl("ncORF", base_sgrna, ignore.case = FALSE) ~ "ncORF",
      grepl("uORF", base_sgrna, ignore.case = FALSE) ~ "uORF",
      grepl("dORF", base_sgrna, ignore.case = FALSE) ~ "dORF",
      TRUE ~ "CDS"
    ))
  
  category_order <- c("non-targeting", "noncoding", "CDS", "ncORF", "uORF", "dORF")
  data_averaged$category <- factor(data_averaged$category, levels = category_order)
  data_averaged <- data_averaged %>% filter(!is.na(category))
  
  # Calculate summary statistics
  summary_stats <- data_averaged %>%
    group_by(category) %>%
    summarise(
      median_LFC = median(LFC, na.rm = TRUE),
      q25 = quantile(LFC, 0.25, na.rm = TRUE),
      q75 = quantile(LFC, 0.75, na.rm = TRUE),
      .groups = 'drop'
    )
  
  category_colors <- c(
    "CDS" = "#696969", "ncORF" = "#69BAEA", "uORF" = "#8D198D",
    "dORF" = "#D96F18", "non-targeting" = "black", "noncoding" = "grey"
  )
  
  p <- ggplot(summary_stats, aes(x = category, y = median_LFC, fill = category)) +
    geom_col(alpha = 0.8) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.3, linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
    scale_fill_manual(values = category_colors) +
    labs(x = "Category", y = "Median Log2 Fold Change (LFC)", fill = "Category",
         caption = "Error bars represent 25th to 75th percentile") +
    theme_classic() +
    theme(
      panel.border = element_rect(colour = "grey", fill = NA, linewidth = 1),
      axis.text = element_text(size = 11, color = "black"),
      axis.title = element_text(size = 12, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    )
  
  if (!is.null(output_path)) {
    ggsave(paste0(output_path, ".png"), p, width = 8, height = 6, dpi = 300, bg = "white")
    ggsave(paste0(output_path, ".pdf"), p, width = 8, height = 6, bg = "white")
    ggsave(paste0(output_path, ".svg"), p, width = 8, height = 6, bg = "white")
  }
  
  return(p)
}


# Example usage:
data <- read.table("/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/Day0_vs_Day15/paired.sgrna_summary.txt",
                    header = TRUE,
                    sep = "\t",
                    stringsAsFactors = FALSE)

# 
# Option 1: Violin plots (recommended for your data)
plot_sgrna_violins(data, output_path = "sgrna_violins")
# Option 2: Truncated boxplots (focus on main distribution)
plot_sgrna_boxplots_truncated(data, output_path = "sgrna_boxplots_truncated", ylim_percentile = 95)

# Option 3: Ridge plots (needs ggridges package)
plot_sgrna_ridges(data, output_path = "sgrna_ridges")

# Option 4: Summary bar plot (cleanest for comparing medians)
plot_sgrna_summary_bars(data, output_path = "sgrna_summary_bars")
