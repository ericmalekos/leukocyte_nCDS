# Load required packages
require(dplyr)
require(ggplot2)
require(ggrepel)

plot_uorf_cds_scatter <- function(data,
                                  x_metric = "beta",
                                  fdr_threshold = 0.01,
                                  wald_p_threshold = 0.05,
                                  min_sgrna = 3,
                                  label_genes = NULL,
                                  plot_title = NULL,
                                  x_label = NULL,
                                  y_label = NULL,
                                  point_size = 2,
                                  point_alpha = 0.6,
                                  label_size = 3,
                                  label_box = TRUE,
                                  base_size = 12,
                                  xlim = NULL,
                                  ylim = NULL,
                                  add_diagonal = FALSE,
                                  add_quadrant_lines = TRUE,
                                  output_dir = NULL) {
  
  # Load required packages
  require(dplyr)
  require(ggplot2)
  require(ggrepel)
  
  # Validate inputs
  valid_x <- c("beta", "z")
  
  if (!x_metric %in% valid_x) {
    stop("x_metric must be either 'beta' or 'z'")
  }
  
  # Construct column names
  x_col <- paste0("Day15_vs_Day0|", x_metric)
  fdr_col <- "Day15_vs_Day0|fdr"
  wald_p_col <- "Day15_vs_Day0|wald-p-value"
  
  # Check if columns exist
  required_cols <- c(x_col, fdr_col, wald_p_col, "Gene", "sgRNA")
  missing_cols <- required_cols[!required_cols %in% colnames(data)]
  if (length(missing_cols) > 0) {
    stop(sprintf("Required columns not found in data:\n  Missing: %s\n  Available columns: %s",
                 paste(missing_cols, collapse = ", "),
                 paste(colnames(data), collapse = ", ")))
  }
  
  # Filter by minimum sgRNA count
  filtered_data <- data %>%
    filter(sgRNA >= min_sgrna)
  
  # Extract uORF entries and their associated gene names
  uorf_data <- filtered_data %>%
    filter(grepl("_uORF_", Gene)) %>%
    mutate(
      gene_name = sub("_uORF_.*$", "", Gene),
      uorf_id = Gene
    ) %>%
    select(gene_name, uorf_id, 
           uorf_beta = all_of(x_col), 
           uorf_fdr = all_of(fdr_col),
           uorf_wald_p = all_of(wald_p_col),
           uorf_sgrna = sgRNA)
  
  # Extract CDS entries (genes without ORF annotations)
  cds_data <- filtered_data %>%
    filter(!grepl("_uORF_|_ncORF_|_dORF_", Gene)) %>%
    select(gene_name = Gene, 
           cds_beta = all_of(x_col), 
           cds_fdr = all_of(fdr_col),
           cds_wald_p = all_of(wald_p_col),
           cds_sgrna = sgRNA)
  
  # Join uORFs with their corresponding CDS
  plot_data <- uorf_data %>%
    inner_join(cds_data, by = "gene_name") %>%
    mutate(
      # Determine significance: requires BOTH fdr < threshold AND wald-p < threshold
      uorf_sig = (uorf_fdr < fdr_threshold) & (uorf_wald_p < wald_p_threshold),
      cds_sig = (cds_fdr < fdr_threshold) & (cds_wald_p < wald_p_threshold),
      # Classify points
      category = case_when(
        uorf_sig & cds_sig ~ "both",
        uorf_sig & !cds_sig ~ "uORF",
        !uorf_sig & cds_sig ~ "CDS",
        TRUE ~ "neither"
      )
    )
  
  # Check if any data remains after filtering
  if (nrow(plot_data) == 0) {
    stop("No uORF-CDS pairs found after filtering. Check your min_sgrna threshold or data.")
  }
  
  # Apply axis limits by clipping values if limits are set
  if (!is.null(xlim)) {
    plot_data$cds_beta <- pmax(xlim[1], pmin(xlim[2], plot_data$cds_beta))
  }
  if (!is.null(ylim)) {
    plot_data$uorf_beta <- pmax(ylim[1], pmin(ylim[2], plot_data$uorf_beta))
  }
  
  # Count points in each category
  category_counts <- plot_data %>%
    group_by(category) %>%
    summarise(count = n(), .groups = "drop")
  
  # Create legend labels with counts
  legend_labels <- category_counts %>%
    mutate(label = sprintf("%s (n=%d)", category, count)) %>%
    pull(label, name = category)
  
  # Define colors matching the uploaded image
  color_palette <- c(
    "both" = "#3233FE",
    "uORF" = "#8B008B",
    "CDS" = "#696969",
    "neither" = "white"
  )
  
  # Set factor levels for consistent legend order
  plot_data$category <- factor(plot_data$category, 
                               levels = c("neither", "uORF", "CDS", "both"))
  
  # Create auto-labels if not provided
  if (is.null(x_label)) {
    x_label <- expression(paste("CDS ", beta, "-score"))
  }
  if (is.null(y_label)) {
    y_label <- expression(paste("uORF ", beta, "-score"))
  }
  
  # Create legend title reflecting both thresholds
  legend_title <- sprintf("padj < %g\nWald p-value < %g", fdr_threshold, wald_p_threshold)
  
  # Create base plot
  p <- ggplot(plot_data, aes(x = cds_beta, y = uorf_beta)) +
    geom_point(aes(fill = category),
               size = point_size, alpha = point_alpha, shape = 21,
               stroke = 0.3, color = "#404040") +
    scale_fill_manual(values = color_palette,
                      labels = legend_labels,
                      name = legend_title) +
    labs(title = plot_title, x = x_label, y = y_label) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 2),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "#CDCCCD", size = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = c(0.05, 0.95),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = "white", color = "#E5E5E5", size = 0.5),
      legend.title = element_text(face = "plain", size = base_size - 2),
      legend.text = element_text(size = base_size - 2),
      panel.grid.major = element_line(color = "#E5E5E5", size = 0.4),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, size = 0.75)
    )
  
  # Add diagonal line (y = x) if requested
  if (add_diagonal) {
    p <- p + geom_abline(intercept = 0, slope = 1, 
                         linetype = "dashed", color = "black", size = 0.5)
  }
  
  # Add quadrant lines (x = 0 and y = 0) if requested
  if (add_quadrant_lines) {
    p <- p + 
      geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.5) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black", size = 0.5)
  }
  
  # Apply axis limits if specified
  if (!is.null(xlim)) {
    p <- p + scale_x_continuous(limits = xlim, breaks = seq(floor(xlim[1]), ceiling(xlim[2]), by = 0.5))
  } else {
    x_range <- range(plot_data$cds_beta, na.rm = TRUE)
    p <- p + scale_x_continuous(breaks = seq(floor(x_range[1]), ceiling(x_range[2]), by = 0.5))
  }
  if (!is.null(ylim)) {
    p <- p + scale_y_continuous(limits = ylim, breaks = seq(floor(ylim[1]), ceiling(ylim[2]), by = 0.5))
  } else {
    y_range <- range(plot_data$uorf_beta, na.rm = TRUE)
    p <- p + scale_y_continuous(breaks = seq(floor(y_range[1]), ceiling(y_range[2]), by = 0.5))
  }
  
  # Add gene labels if provided
  if (!is.null(label_genes) && length(label_genes) > 0) {
    missing_genes <- label_genes[!label_genes %in% plot_data$uorf_id]
    if (length(missing_genes) > 0) {
      warning(sprintf("The following uORF IDs were not found in the filtered data:\n  %s",
                      paste(missing_genes, collapse = ", ")))
    }
    
    label_data <- plot_data %>%
      filter(uorf_id %in% label_genes) %>%
      mutate(label_text = gsub("_", " ", uorf_id))
    
    if (nrow(label_data) > 0) {
      if (label_box) {
        p <- p + geom_label_repel(
          data = label_data,
          aes(x = cds_beta, y = uorf_beta, label = label_text),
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
          aes(x = cds_beta, y = uorf_beta, label = label_text),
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
      base_filename <- "uorf_cds_scatter"
    }
    
    png_file <- file.path(output_dir, paste0(base_filename, ".png"))
    svg_file <- file.path(output_dir, paste0(base_filename, ".svg"))
    pdf_file <- file.path(output_dir, paste0(base_filename, ".pdf"))
    
    ggsave(png_file, plot = p, width = 8, height = 8, dpi = 1200, bg = "white")
    message(sprintf("Saved PNG: %s", png_file))
    
    ggsave(svg_file, plot = p, width = 8, height = 8, bg = "white")
    message(sprintf("Saved SVG: %s", svg_file))
    
    ggsave(pdf_file, plot = p, width = 8, height = 8, bg = "white")
    message(sprintf("Saved PDF: %s", pdf_file))
  }
  
  # Return both plot and paired data
  return(list(
    plot = p,
    paired_data = plot_data %>%
      arrange(category, gene_name, uorf_id)
  ))
}

data <- read.delim("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/Dropout Screen/proliferation_d15_vs_d0_mle.gene_summary.tsv",
                   stringsAsFactors = FALSE,
                   check.names = FALSE)

full_genes = c("Tlr2_uORF_3", "Ppp1r15a_uORF_1", "Rpl27_uORF_2","Spi1_uORF_2",
               "Ints3_uORF_1:Ints3_uORF_2","Pigbos1_uORF_1",
               "Pcif1_uORF_2","Gsn_uORF_1","Emsy_uORF_1:Emsy_uORF_2",
               "Socs3_uORF_2","Zdhhc5_uORF_2","Kat6a_uORF_1:Kat6a_uORF_2",
               "Brd2_uORF_4","Zfp871_uORF_1","Zdhhc5_uORF_10:Zdhhc5_uORF_9")
  
less_genes = c("Tlr2_uORF_3", "Ppp1r15a_uORF_1", "Rpl27_uORF_2","Spi1_uORF_2",
               "Ints3_uORF_1:Ints3_uORF_2","Pigbos1_uORF_1",
               "Pcif1_uORF_2","Gsn_uORF_1",
               "Socs3_uORF_2","Zdhhc5_uORF_2","Kat6a_uORF_1:Kat6a_uORF_2",
               "Brd2_uORF_4","Zfp871_uORF_1")

result <- plot_uorf_cds_scatter(
  data = data,
  fdr_threshold = 0.05,
  min_sgrna = 4,
  point_alpha = 0.9,
  label_size = 4,
  point_size = 3,
  base_size=16,
  label_genes = full_genes,
  output_dir="/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/Dropout"
)

result$plot
df=result$paired_data
head(result$paired_data[order(result$paired_data$uorf_beta, decreasing = TRUE), ])
head(result$paired_data[order(result$paired_data$uorf_beta, decreasing = FALSE), ],30)

head(df)


head(df[order(df$uorf_beta, decreasing = TRUE), ], 15)



result <- plot_uorf_cds_scatter(
  data = data,
  fdr_threshold = 0.05,
  wald_p_threshold = 0.05,
  min_sgrna = 4,
  point_alpha = 0.9,
  label_size = 4,
  point_size = 3,
  base_size=16,
  label_genes = c("Tlr2_uORF_3", "Ppp1r15a_uORF_1", "Rpl27_uORF_2","Rplp0_uORF_1",
                  "Ints3_uORF_1:Ints3_uORF_2","Tlr2_uORF_3","Pigbos1_uORF_1",
                  "Pcif1_uORF_2","Irf2_uORF_1","Emsy_uORF_1:Emsy_uORF_2","Spi1_uORF_2",
                  "Bcl2l1_uORF_5","Zdhhc5_uORF_3","Kat6a_uORF_1:Kat6a_uORF_2",
                  "Serbp1_uORF_3","Siglec1_uORF_5","Eif4g2_uORF_4","Dusp6_uORF_4","Brd2_uORF_4"),
  #output_dir="/home/eric/Projects/sORFs/FinalAnalysis/Figures/Screen/Dropout"
)

result$plot

  
