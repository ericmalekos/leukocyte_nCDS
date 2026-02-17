# Publication-quality volcano plot for MAGeCK MLE results
# Author: Generated for proliferation screen analysis
# Date: 2025-11-15

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)

#' Create volcano plot from MAGeCK MLE gene summary
#'
#' @param data Data frame containing MAGeCK MLE gene summary results
#' @param x_metric Character. Either "beta" or "z" for x-axis (default: "beta")
#' @param y_metric Character. One of "p-value", "fdr", "wald-p-value", or "wald-fdr" (default: "fdr")
#' @param fdr_column Character. Either "fdr" or "wald-fdr" for significance coloring (default: "fdr")
#' @param fdr_threshold Numeric. FDR cutoff for significance (default: 0.05)
#' @param min_sgrna Integer. Minimum number of sgRNAs required to plot a gene (default: 3)
#' @param label_genes Character vector. Gene names to label on the plot (default: NULL)
#' @param plot_title Character. Main title for the plot (default: "Volcano Plot")
#' @param x_label Character. X-axis label (default: NULL, auto-generated)
#' @param y_label Character. Y-axis label (default: NULL, auto-generated)
#' @param point_size Numeric. Size of points (default: 2)
#' @param point_alpha Numeric. Transparency of points (default: 0.6)
#' @param label_size Numeric. Size of gene labels (default: 3)
#' @param label_box Logical. Draw box around labels (default: TRUE)
#' @param base_size Numeric. Base font size for theme (default: 12)
#'
#' @return A ggplot object
#'
#' @examples
#' data <- read.delim("proliferation_d15_vs_d0_mle_gene_summary.txt")
#' plot_mageck_volcano(data, x_metric = "beta", y_metric = "fdr", 
#'                     label_genes = c("Elmo1", "Uhrf1"))
#'
plot_mageck_volcano <- function(data,
                                x_metric = "beta",
                                y_metric = "fdr",
                                fdr_threshold = 0.01,
                                wald_p_threshold = 0.05,
                                min_sgrna = 3,
                                label_genes = NULL,
                                plot_title = NULL,
                                legend_title = NULL,
                                x_label = NULL,
                                y_label = NULL,
                                point_size = 2,
                                point_alpha = 0.6,
                                label_size = 3,
                                label_box = TRUE,
                                base_size = 16,
                                xlim = NULL,
                                ylim = NULL,
                                output_dir = NULL) {
  
  # Validate inputs
  valid_x <- c("beta", "z")
  valid_y <- c("p-value", "fdr", "wald-p-value", "wald-fdr")
  
  if (!x_metric %in% valid_x) {
    stop("x_metric must be either 'beta' or 'z'")
  }
  if (!y_metric %in% valid_y) {
    stop("y_metric must be one of: 'p-value', 'fdr', 'wald-p-value', 'wald-fdr'")
  }
  
  # Construct column names
  x_col <- paste0("Day15_vs_Day0|", x_metric)
  y_col <- paste0("Day15_vs_Day0|", y_metric)
  fdr_col <- "Day15_vs_Day0|fdr"
  wald_p_col <- "Day15_vs_Day0|wald-p-value"
  
  # Check if columns exist
  required_cols <- c(x_col, y_col, fdr_col, wald_p_col, "Gene", "sgRNA")
  missing_cols <- required_cols[!required_cols %in% colnames(data)]
  if (length(missing_cols) > 0) {
    stop(sprintf("Required columns not found in data:\n  Missing: %s\n  Available columns: %s",
                 paste(missing_cols, collapse = ", "),
                 paste(colnames(data), collapse = ", ")))
  }
  
  # Filter by minimum sgRNA count
  plot_data <- data %>%
    filter(sgRNA >= min_sgrna)
  
  # Calculate -log10(p-value or FDR)
  plot_data$neg_log10_y <- -log10(plot_data[[y_col]])
  
  # Handle infinite values (p-value = 0)
  max_finite <- max(plot_data$neg_log10_y[is.finite(plot_data$neg_log10_y)], na.rm = TRUE)
  plot_data$neg_log10_y[is.infinite(plot_data$neg_log10_y)] <- max_finite + 2
  
  # Apply axis limits by clipping values if limits are set
  if (!is.null(xlim)) {
    plot_data[[x_col]] <- pmax(xlim[1], pmin(xlim[2], plot_data[[x_col]]))
  }
  if (!is.null(ylim)) {
    plot_data$neg_log10_y <- pmax(ylim[1], pmin(ylim[2], plot_data$neg_log10_y))
  }
  
  # Classify genes by ORF type and significance
  # Significance requires BOTH fdr < threshold AND wald-p < threshold
  plot_data <- plot_data %>%
    mutate(
      significant = (.data[[fdr_col]] < fdr_threshold) & (.data[[wald_p_col]] < wald_p_threshold),
      direction = case_when(
        !significant ~ "none",
        .data[[x_col]] > 0 ~ "up",
        .data[[x_col]] < 0 ~ "down",
        TRUE ~ "none"
      ),
      orf_type = case_when(
        !significant ~ "Not Significant",
        grepl("uORF", Gene) ~ "uORF",
        grepl("ncORF", Gene) ~ "ncORF",
        grepl("dORF", Gene) ~ "dORF",
        !grepl("ORF", Gene) ~ "CDS",
        TRUE ~ "Other"
      )
    )
  
  # Count significant hits by direction for each ORF type
  hit_counts <- plot_data %>%
    filter(significant) %>%
    group_by(orf_type, direction) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = direction, values_from = count, values_fill = 0)
  
  # Ensure both up and down columns exist
  if (!"up" %in% colnames(hit_counts)) {
    hit_counts$up <- 0
  }
  if (!"down" %in% colnames(hit_counts)) {
    hit_counts$down <- 0
  }
  
  hit_counts <- hit_counts %>%
    mutate(label = sprintf("%s (\u2191 %d \u2193 %d)", orf_type, up, down))
  
  # Create named vector for legend labels (exclude non-significant)
  legend_labels <- setNames(hit_counts$label, hit_counts$orf_type)
  
  # Define colors
  color_palette <- c(
    "uORF" = "#8D198D", 
    "ncORF" = "#69BAEA", 
    "dORF" = "#D96F18",
    "CDS" = "#404040",
    "Not Significant" = "#D3D3D3"
  )
  
  # Set factor levels for consistent legend order
  plot_data$orf_type <- factor(plot_data$orf_type, 
                               levels = c("uORF", "ncORF", "dORF", 
                                          "CDS", "Not Significant"))
  
  # Separate data into groups for layered plotting and styling
  plot_data_background <- plot_data %>%
    filter(orf_type %in% c("Not Significant", "CDS")) %>%
    arrange(orf_type)
  
  plot_data_foreground <- plot_data %>%
    filter(orf_type %in% c("uORF", "ncORF", "dORF")) %>%
    arrange(orf_type)
  
  # Create auto-labels if not provided
  if (is.null(x_label)) {
    x_label <- ifelse(x_metric == "beta", 
                      expression(paste("Day 15 vs Day 0 ", beta)), 
                      "Day 15 vs Day 0 Z-score")
  }
  
  if (is.null(y_label)) {
    y_label <- bquote(-log[10]~.(gsub("-", " ", y_metric)))
  }
  
  # Create legend title reflecting both thresholds if not provided
  if (is.null(legend_title)) {
    legend_title <- sprintf("FDR < %g &\nWald p < %g", fdr_threshold, wald_p_threshold)
  }
  
  # Create base plot with layered data
  p <- ggplot() +
    # Background layer (non-significant and CDS) - no border
    geom_point(data = plot_data_background,
               aes(x = .data[[x_col]], y = neg_log10_y, color = orf_type),
               size = point_size, alpha = point_alpha, shape = 16) +
    # Foreground layer (ORF-containing genes) - with thin dark grey border
    geom_point(data = plot_data_foreground,
               aes(x = .data[[x_col]], y = neg_log10_y, fill = orf_type),
               size = point_size, alpha = point_alpha, shape = 21,
               color = "#404040", stroke = 0.2) +
    scale_color_manual(values = color_palette, 
                       breaks = names(legend_labels),
                       labels = legend_labels,
                       guide = "none") +
    scale_fill_manual(values = color_palette,
                      breaks = names(legend_labels),
                      labels = legend_labels,
                      name = legend_title) +
    guides(fill = guide_legend(override.aes = list(shape = 21, color = "#404040", 
                                                   stroke = 0.3, size = 3))) +
    labs(title = plot_title, x = x_label, y = y_label) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "#CDCCCD", size = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_rect(fill = "white", color = "#CDCCCD", size = 0.5),
      legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.title = element_text(face = "plain", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      panel.grid.major = element_line(color = "#CDCCCD", size = 0.5),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, size = 0.75)
    )
  
  # Apply axis limits if specified
  if (!is.null(xlim)) {
    p <- p + scale_x_continuous(limits = xlim)
  }
  if (!is.null(ylim)) {
    p <- p + scale_y_continuous(limits = ylim)
  }
  
  # Add gene labels if provided
  if (!is.null(label_genes) && length(label_genes) > 0) {
    missing_genes <- label_genes[!label_genes %in% plot_data$Gene]
    if (length(missing_genes) > 0) {
      warning(sprintf("The following genes were not found in the filtered data (check spelling or sgRNA threshold):\n  %s",
                      paste(missing_genes, collapse = ", ")))
    }
    
    label_data <- plot_data %>%
      filter(Gene %in% label_genes) %>%
      mutate(Gene_label = gsub("_", " ", Gene))
    
    if (nrow(label_data) > 0) {
      if (label_box) {
        p <- p + geom_label_repel(
          data = label_data,
          aes(x = .data[[x_col]], y = neg_log10_y, label = Gene_label),
          size = label_size,
          box.padding = 0.5,
          point.padding = 0.3,
          segment.color = "black",
          segment.size = 0.3,
          max.overlaps = 20,
          min.segment.length = 0,
          force = 2,
          fill = "white",
          label.padding = 0.2
        )
      } else {
        p <- p + geom_text_repel(
          data = label_data,
          aes(x = .data[[x_col]], y = neg_log10_y, label = Gene_label),
          size = label_size,
          box.padding = 0.5,
          point.padding = 0.3,
          segment.color = "black",
          segment.size = 0.3,
          max.overlaps = 20,
          min.segment.length = 0,
          force = 2
        )
      }
    }
  }
  
  # Save plots to output directory if specified
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
      message(sprintf("Created output directory: %s", output_dir))
    }
    
    if (!is.null(plot_title) && plot_title != "") {
      base_filename <- gsub("[^A-Za-z0-9_-]", "_", plot_title)
      base_filename <- gsub("_+", "_", base_filename)
    } else {
      base_filename <- "volcano_plot"
    }
    
    png_file <- file.path(output_dir, paste0(base_filename, ".png"))
    svg_file <- file.path(output_dir, paste0(base_filename, ".svg"))
    pdf_file <- file.path(output_dir, paste0(base_filename, ".pdf"))
    
    ggsave(png_file, plot = p, width = 10, height = 8, dpi = 1200, bg = "white")
    message(sprintf("Saved PNG: %s", png_file))
    
    ggsave(svg_file, plot = p, width = 10, height = 8, bg = "white")
    message(sprintf("Saved SVG: %s", svg_file))
    
    ggsave(pdf_file, plot = p, width = 10, height = 8, bg = "white")
    message(sprintf("Saved PDF: %s", pdf_file))
  }
  
  # Prepare significant hits table to return
  significant_table <- plot_data %>%
    filter(significant) %>%
    select(-neg_log10_y, -significant, -direction) %>%
    arrange(.data[[fdr_col]])
  
  # Return both plot and filtered data
  return(list(
    plot = p,
    significant_hits = significant_table
  ))
}

#' Quick wrapper for standard analysis
#'
#' @param filepath Path to MAGeCK MLE gene summary file
#' @param ... Additional arguments passed to plot_mageck_volcano
#'
#' @return A list containing plot and significant_hits table
#'
#' @examples
#' result <- quick_volcano("proliferation_d15_vs_d0_mle_gene_summary.txt")
#' print(result$plot)
#' ggsave("volcano_plot.pdf", result$plot, width = 10, height = 8)
#'

data <- read.delim("~/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/mageck_mle/proliferation_d15_vs_d0_mle.gene_summary.txt",
                   stringsAsFactors = FALSE,
                   check.names = FALSE)


results <- plot_mageck_volcano(
  data = data,
  x_metric = "beta",
  y_metric = "wald-p-value",
  fdr_column = "fdr",
  fdr_threshold = 0.05,
  x_label = expression(paste("Day 15 vs Day 0 ", beta," -score")),
  point_size = 3,
  point_alpha = 0.9,
  label_size = 5.5,
  xlim = c(-1.5,1.5),
  ylim = c(0,8),
  legend_title = "FDR < 0.05",
  label_genes = c("Bbc3","Ints3_uORF_1:Ints3_uORF_2","Tlr2_uORF_3","Bcl2l11","Snhg4_ncORF_1","Snhg20_ncORF_1",
                  "Spi1_uORF_2","Emsy_uORF_1:Emsy_uORF_2","Spi1","Emsy","Ppp1r15a_uORF_1","Rpl27_uORF_2","Zfas1_ncORF_1","Zeb2"),
  #output_dir="/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/Dropout"
  )


results$plot

results$significant_hits[grepl("dORF", results$significant_hits$orf_type), ]


results <- plot_mageck_volcano(
  data = data,
  x_metric = "beta",
  y_metric = "wald-p-value",
  fdr_threshold = 0.05,
  x_label = expression(paste("Day 15 vs Day 0 ", beta,"-score")),
  point_size = 3.5,
  min_sgrna = 4,
  point_alpha = 0.9,
  wald_p_threshold = 0.05,
  label_size = 4.5,
  xlim = c(-1.5,1.5),
  ylim = c(0,6),
  legend_title = "padj < 0.05\nWald p-value < 0.05",
  label_genes = c("Ints3_uORF_1:Ints3_uORF_2","Bcl2l11","Spi1","Ppp1r15a_uORF_1","Brd2_uORF_4",
                  "Zfp871_uORF_1","Plcg2_uORF_1","Dleu2_ncORF_3","Kat6a_uORF_2","Ppp4c_dORF_1","2900076A07Rik_ncORF_1",
                  "Hmga2-ps1","Appbp2os_ncORF_1","Bach1","Ikbkb","Zeb2","Rbm47","BBc3",
                  "Polrmt", "Rpl27"),
  output_dir="/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/Dropout"
)


results$plot

results$significant_hits[grepl("ncORF", results$significant_hits$orf_type), ]


results$significant_hits[grepl("uORF", results$significant_hits$orf_type), ]



results$significant_hits %>%
  filter(orf_type == "ncORF") %>%
  arrange(`Day15_vs_Day0|wald-fdr`)


################################################################################
################################################################################
################################################################################
########################### FDR calculation ####################################
################################################################################
################################################################################
################################################################################

#' Compare permutation-based p-value vs Wald p-value from MAGeCK MLE
#'
#' @param data Data frame containing MAGeCMLE gene summary results
#' @param pval_threshold Numeric. P-value cutoff for coloring significant genes (default: 0.05)
#' @param min_sgrna Integer. Minimum number of sgRNAs required to plot a gene (default: 3)
#' @param label_genes Character vector. Gene names to label on the plot (default: NULL)
#' @param plot_title Character. Main title for the plot (default: "Permutation p-value vs Wald p-value")
#' @param point_size Numeric. Size of points (default: 2)
#' @param point_alpha Numeric. Transparency of points (default: 0.6)
#' @param label_size Numeric. Size of gene labels (default: 3)
#' @param label_box Logical. Draw box around labels (default: TRUE)
#' @param base_size Numeric. Base font size for theme (default: 16)
#' @param output_dir Character. Directory to save plots (default: NULL, no saving)
#'
#' @return A list with plot, summary table, and hit counts
#'
#' @examples
#' plot_pval_comparison(data, pval_threshold = 0.05, 
#'                      label_genes = c("Elmo1", "Uhrf1"))
#'
plot_pval_comparison <- function(data,
                                 pval_threshold = 0.05,
                                 min_sgrna = 3,
                                 label_genes = NULL,
                                 plot_title = "Permutation p-value vs Wald p-value",
                                 point_size = 2,
                                 point_alpha = 0.6,
                                 label_size = 3,
                                 label_box = TRUE,
                                 base_size = 16,
                                 output_dir = NULL) {
  
  # Construct column names
  pval_col <- "Day15_vs_Day0|p-value"
  wald_pval_col <- "Day15_vs_Day0|wald-p-value"
  
  # Check if columns exist
  required_cols <- c(pval_col, wald_pval_col, "Gene", "sgRNA")
  missing_cols <- required_cols[!required_cols %in% colnames(data)]
  if (length(missing_cols) > 0) {
    stop(sprintf("Required columns not found in data:\n  Missing: %s\n  Available columns: %s",
                 paste(missing_cols, collapse = ", "),
                 paste(colnames(data), collapse = ", ")))
  }
  
  # Filter by minimum sgRNA count
  plot_data <- data %>%
    filter(sgRNA >= min_sgrna)
  
  # Calculate -log10(p-value) for both methods
  plot_data$neg_log10_perm_pval <- -log10(plot_data[[pval_col]])
  plot_data$neg_log10_wald_pval <- -log10(plot_data[[wald_pval_col]])
  
  # Handle infinite values (p-value = 0)
  max_finite_perm <- max(plot_data$neg_log10_perm_pval[is.finite(plot_data$neg_log10_perm_pval)], na.rm = TRUE)
  max_finite_wald <- max(plot_data$neg_log10_wald_pval[is.finite(plot_data$neg_log10_wald_pval)], na.rm = TRUE)
  
  plot_data$neg_log10_perm_pval[is.infinite(plot_data$neg_log10_perm_pval)] <- max_finite_perm + 2
  plot_data$neg_log10_wald_pval[is.infinite(plot_data$neg_log10_wald_pval)] <- max_finite_wald + 2
  
  # Classify genes by ORF type and significance (using either p-value method)
  plot_data <- plot_data %>%
    mutate(
      significant_perm = .data[[pval_col]] < pval_threshold,
      significant_wald = .data[[wald_pval_col]] < pval_threshold,
      significant = significant_perm | significant_wald,
      orf_type = case_when(
        !significant ~ "Not Significant",
        grepl("uORF", Gene) ~ "uORF",
        grepl("ncORF", Gene) ~ "ncORF",
        grepl("dORF", Gene) ~ "dORF",
        !grepl("ORF", Gene) ~ "CDS",
        TRUE ~ "Other"
      )
    )
  
  # Count significant hits by method for each ORF type
  hit_counts <- plot_data %>%
    filter(significant) %>%
    group_by(orf_type) %>%
    summarise(
      perm_only = sum(significant_perm & !significant_wald),
      wald_only = sum(!significant_perm & significant_wald),
      both = sum(significant_perm & significant_wald),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("%s (P:%d W:%d Both:%d)", 
                           orf_type, perm_only, wald_only, both))
  
  # Create named vector for legend labels (exclude non-significant)
  legend_labels <- setNames(hit_counts$label, hit_counts$orf_type)
  
  # Define colors
  color_palette <- c(
    "uORF" = "#8D198D",      # purple
    "ncORF" = "#69BAEA",     # light blue
    "dORF" = "#D96F18",      # orange
    "CDS" = "#404040",       # dark grey
    "Not Significant" = "#D3D3D3" # light grey
  )
  
  # Set factor levels for consistent legend order
  plot_data$orf_type <- factor(plot_data$orf_type, 
                               levels = c("uORF", "ncORF", "dORF", 
                                          "CDS", "Not Significant"))
  
  # Separate data into groups for layered plotting
  plot_data_background <- plot_data %>%
    filter(orf_type %in% c("Not Significant", "CDS")) %>%
    arrange(orf_type)
  
  plot_data_foreground <- plot_data %>%
    filter(orf_type %in% c("uORF", "ncORF", "dORF")) %>%
    arrange(orf_type)
  
  # Calculate axis limits (make square plot)
  max_val <- max(c(plot_data$neg_log10_perm_pval, plot_data$neg_log10_wald_pval), na.rm = TRUE)
  axis_limit <- ceiling(max_val)
  
  # Create base plot with layered data
  p <- ggplot() +
    # Add diagonal line (where methods agree)
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", 
                color = "#808080", size = 0.5) +
    # Background layer (non-significant and CDS) - no border
    geom_point(data = plot_data_background,
               aes(x = neg_log10_perm_pval, y = neg_log10_wald_pval, color = orf_type),
               size = point_size, alpha = point_alpha, shape = 16) +
    # Foreground layer (ORF-containing genes) - with thin dark grey border
    geom_point(data = plot_data_foreground,
               aes(x = neg_log10_perm_pval, y = neg_log10_wald_pval, fill = orf_type),
               size = point_size, alpha = point_alpha, shape = 21,
               color = "#404040", stroke = 0.2) +
    scale_color_manual(values = color_palette, 
                       breaks = names(legend_labels),
                       labels = legend_labels,
                       guide = "none") +
    scale_fill_manual(values = color_palette,
                      breaks = names(legend_labels),
                      labels = legend_labels,
                      name = NULL) +
    guides(fill = guide_legend(override.aes = list(shape = 21, color = "#404040", 
                                                   stroke = 0.3, size = 3))) +
    coord_fixed(ratio = 1) +  # Make plot square
    scale_x_continuous(limits = c(0, axis_limit)) +
    scale_y_continuous(limits = c(0, axis_limit)) +
    labs(
      title = plot_title,
      x = expression(-log[10]~"Permutation p-value"),
      y = expression(-log[10]~"Wald p-value")
    ) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "#CDCCCD", size = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = c(0.02, 0.98),  # Top left corner inside plot
      legend.justification = c(0, 1),   # Anchor at top left
      legend.background = element_rect(fill = "white", color = "#CDCCCD", size = 0.5),
      legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_line(color = "#CDCCCD", size = 0.5),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, size = 0.75)
    )
  
  # Add gene labels if provided
  if (!is.null(label_genes) && length(label_genes) > 0) {
    missing_genes <- label_genes[!label_genes %in% plot_data$Gene]
    if (length(missing_genes) > 0) {
      warning(sprintf("The following genes were not found in the filtered data:\n  %s",
                      paste(missing_genes, collapse = ", ")))
    }
    
    label_data <- plot_data %>%
      filter(Gene %in% label_genes) %>%
      mutate(Gene_label = gsub("_", " ", Gene))
    
    if (nrow(label_data) > 0) {
      if (label_box) {
        p <- p + geom_label_repel(
          data = label_data,
          aes(x = neg_log10_perm_pval, y = neg_log10_wald_pval, label = Gene_label),
          size = label_size,
          box.padding = 0.5,
          point.padding = 0.3,
          segment.color = "black",
          segment.size = 0.3,
          max.overlaps = 20,
          min.segment.length = 0,
          force = 2,
          fill = "white",
          label.padding = 0.2
        )
      } else {
        p <- p + geom_text_repel(
          data = label_data,
          aes(x = neg_log10_perm_pval, y = neg_log10_wald_pval, label = Gene_label),
          size = label_size,
          box.padding = 0.5,
          point.padding = 0.3,
          segment.color = "black",
          segment.size = 0.3,
          max.overlaps = 20,
          min.segment.length = 0,
          force = 2
        )
      }
    }
  }
  
  # Save plots to output directory if specified
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
      message(sprintf("Created output directory: %s", output_dir))
    }
    
    if (!is.null(plot_title) && plot_title != "") {
      base_filename <- gsub("[^A-Za-z0-9_-]", "_", plot_title)
      base_filename <- gsub("_+", "_", base_filename)
    } else {
      base_filename <- "pval_comparison"
    }
    
    png_file <- file.path(output_dir, paste0(base_filename, ".png"))
    svg_file <- file.path(output_dir, paste0(base_filename, ".svg"))
    pdf_file <- file.path(output_dir, paste0(base_filename, ".pdf"))
    
    ggsave(png_file, plot = p, width = 10, height = 10, dpi = 1200, bg = "white")
    message(sprintf("Saved PNG: %s", png_file))
    
    ggsave(svg_file, plot = p, width = 10, height = 10, bg = "white")
    message(sprintf("Saved SVG: %s", svg_file))
    
    ggsave(pdf_file, plot = p, width = 10, height = 10, bg = "white")
    message(sprintf("Saved PDF: %s", pdf_file))
  }
  
  # Create summary table
  summary_table <- plot_data %>%
    filter(significant) %>%
    mutate(
      method = case_when(
        significant_perm & significant_wald ~ "Both",
        significant_perm ~ "Permutation only",
        significant_wald ~ "Wald only"
      )
    ) %>%
    select(Gene, orf_type, neg_log10_perm_pval, neg_log10_wald_pval, 
           method, everything(), -significant, -significant_perm, -significant_wald)
  
  return(list(
    plot = p,
    summary = summary_table,
    hit_counts = hit_counts
  ))
}
pval_comp <- plot_pval_comparison(
  data = data,
  pval_threshold = 0.001,
  point_size = 3,
  point_alpha = 0.7
)

# View the plot
print(pval_comp$plot)

