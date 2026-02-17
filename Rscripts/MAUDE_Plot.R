library(tidyverse)
library(ggrepel)
library(ggbreak)


#' Create a styled significance rank plot matching volcano plot aesthetics
#'
#' @param df Data frame containing gene statistics with 'name', 'significancez_combined', and 'fdr_combined' columns
#' @param fdr_cutoff FDR cutoff for significance (default: 0.1)
#' @param z_cutoff Absolute Z-score cutoff for significance (default: 3.0)
#' @param n_labels_gene Number of top genes to label for standard genes (default: 6)
#' @param n_labels_orf Number of top genes to label for ORF genes, split evenly between positive and negative (default: 10)
#' @param label_genes Character vector of specific gene names to label (default: NULL)
#' @param width Figure width in inches for saving (default: 10)
#' @param height Figure height in inches for saving (default: 8)
#' @param z_bounds Bounds for Z-score reference lines (default: c(-3, 3))
#' @param log_scale Whether to use log10 scale for y-axis (default: FALSE)
#' @param title Plot title (default: "Tlr2-NFkB regulators")
#' @param max_colons Maximum number of colons allowed in gene names for labeling (default: NULL = no limit)
#' @param label_strategy Strategy for labeling: "combined", "positive_only", "negative_only", or "separate"
#' @param max_label_overlap Maximum overlaps allowed (default: 50)
#' @param base_size Base font size (default: 16)
#' @param point_size_small Size for non-significant points (default: 2)
#' @param point_size_large Size for significant points (default: 2)
#' @param label_size Size for gene labels (default: 3)
#' @param label_box Whether to use boxed labels (default: TRUE)
#'
#' @return A ggplot object
#' @export
create_significance_rank_plot_styled <- function(df, 
                                                 fdr_cutoff = 0.1, 
                                                 z_cutoff = 3.0, 
                                                 n_labels_gene = 6, 
                                                 n_labels_orf = 10,
                                                 label_genes = NULL,
                                                 width = 10,
                                                 height = 8,
                                                 z_bounds = c(-3, 3), 
                                                 log_scale = FALSE,
                                                 title = "Tlr2-NFkB regulators",
                                                 max_colons = NULL,
                                                 label_strategy = "combined",
                                                 max_label_overlap = 50,
                                                 base_size = 16,
                                                 point_size_small = 2,
                                                 point_size_large = 2,
                                                 label_size = 3,
                                                 label_box = TRUE,
                                                 output_path = NULL) {
  
  # Create a copy and process the dataframe
  plot_df <- df %>%
    mutate(
      abs_significancez = abs(significancez_combined),
      # Classify ORF types
      color_class = case_when(
        str_detect(name, "uORF") ~ "uORF",
        str_detect(name, "dORF") ~ "dORF",
        str_detect(name, "ncORF") ~ "ncORF",
        TRUE ~ "CDS"
      )
    ) %>%
    # Sort by absolute Z-score (descending)
    arrange(desc(abs_significancez)) %>%
    # Add rank
    mutate(
      rank = row_number(),
      # Determine significance
      significant = (fdr_combined < fdr_cutoff) & (abs_significancez > z_cutoff),
      # Direction for counting
      direction = case_when(
        !significant ~ "none",
        significancez_combined > 0 ~ "up",
        significancez_combined < 0 ~ "down",
        TRUE ~ "none"
      )
    )
  
  # Define colors matching volcano plot
  color_map <- c(
    "uORF" = "#8D198D",      # purple
    "ncORF" = "#69BAEA",     # light blue
    "dORF" = "#D96F18",      # orange
    "CDS" = "#404040"        # dark grey
  )
  
  # Get top genes for labeling based on strategy
  if (!is.null(label_genes) && length(label_genes) > 0) {
    # Use specific genes provided by user
    top_genes <- plot_df %>%
      filter(name %in% label_genes)
    
    # Warn about missing genes
    missing_genes <- label_genes[!label_genes %in% plot_df$name]
    if (length(missing_genes) > 0) {
      warning(sprintf("The following genes were not found:\n  %s",
                      paste(missing_genes, collapse = ", ")))
    }
  } else {
    # Auto-select genes
    # For CDS: use label_strategy
    if (label_strategy == "positive_only") {
      top_genes_cds <- plot_df %>%
        filter(color_class == "CDS", significant, significancez_combined > 0) %>%
        head(n_labels_gene)
    } else if (label_strategy == "negative_only") {
      top_genes_cds <- plot_df %>%
        filter(color_class == "CDS", significant, significancez_combined < 0) %>%
        head(n_labels_gene)
    } else if (label_strategy == "separate") {
      n_pos_gene <- ceiling(n_labels_gene / 2)
      n_neg_gene <- floor(n_labels_gene / 2)
      
      top_genes_cds_pos <- plot_df %>%
        filter(color_class == "CDS", significant, significancez_combined > 0) %>%
        head(n_pos_gene)
      
      top_genes_cds_neg <- plot_df %>%
        filter(color_class == "CDS", significant, significancez_combined < 0) %>%
        head(n_neg_gene)
      
      top_genes_cds <- bind_rows(top_genes_cds_pos, top_genes_cds_neg)
    } else {
      # Combined
      top_genes_cds <- plot_df %>%
        filter(color_class == "CDS", significant) %>%
        head(n_labels_gene)
    }
    
    # For ORFs: ALWAYS split evenly between positive and negative
    n_pos_orf <- ceiling(n_labels_orf / 2)
    n_neg_orf <- floor(n_labels_orf / 2)
    
    # Get top positive ORFs per class
    top_genes_orf_pos <- plot_df %>%
      filter(color_class %in% c("uORF", "dORF", "ncORF"), 
             significant, 
             significancez_combined > 0) %>%
      arrange(desc(abs_significancez)) %>%
      head(n_pos_orf)
    
    # Get top negative ORFs per class
    top_genes_orf_neg <- plot_df %>%
      filter(color_class %in% c("uORF", "dORF", "ncORF"), 
             significant, 
             significancez_combined < 0) %>%
      arrange(desc(abs_significancez)) %>%
      head(n_neg_orf)
    
    top_genes_orf <- bind_rows(top_genes_orf_pos, top_genes_orf_neg)
    
    top_genes <- bind_rows(top_genes_cds, top_genes_orf)
  }
  
  # Filter by maximum number of colons if specified
  if (!is.null(max_colons)) {
    top_genes <- top_genes %>%
      mutate(colon_count = str_count(name, ":")) %>%
      filter(colon_count <= max_colons) %>%
      select(-colon_count)
    
    cat(sprintf("After colon filter (max = %d): %d labels remaining\n", 
                max_colons, nrow(top_genes)))
  }
  
  # Add display name with spaces instead of underscores
  top_genes <- top_genes %>%
    mutate(display_name = gsub("_", " ", name))
  
  # Count significant hits by direction for ALL types including CDS
  hit_counts <- plot_df %>%
    filter(significant) %>%
    group_by(color_class, direction) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = direction, values_from = count, values_fill = 0) %>%
    mutate(label = sprintf("%s (\u2191 %d \u2193 %d)", color_class, up, down))
  
  # Create legend labels with counts for types that have significant hits
  legend_labels <- setNames(hit_counts$label, hit_counts$color_class)
  
  # Get which types are present in the legend
  present_types <- hit_counts$color_class
  
  # Debug: print what we have
  cat(sprintf("Legend will show %d types: %s\n", 
              length(present_types), 
              paste(present_types, collapse = ", ")))
  
  # Set factor levels to ensure consistent ordering (only for present types)
  plot_df$color_class <- factor(plot_df$color_class, 
                                levels = c("uORF", "ncORF", "dORF", "CDS"))
  
  # Create legend title with cutoffs
  legend_title <- paste0("padj < ", fdr_cutoff, ", |z-score| > ", z_cutoff)
  
  # Print summary statistics
  cat(sprintf("Total genes: %d\n", nrow(plot_df)))
  cat(sprintf("Significant genes (FDR < %.2f and |Z| > %.1f): %d\n", 
              fdr_cutoff, z_cutoff, sum(plot_df$significant)))
  cat(sprintf("Number of labels: %d\n", nrow(top_genes)))
  
  # Separate data for layered plotting based on significance and type
  # Layer 1: Non-significant CDS (small, hollow with border like ORFs)
  plot_df_cds_nonsig <- plot_df %>%
    filter(color_class == "CDS", !significant)
  
  # Layer 2: Significant CDS (larger, hollow with border like ORFs)
  plot_df_cds_sig <- plot_df %>%
    filter(color_class == "CDS", significant)
  
  # Layer 3: Non-significant ORFs (small, with border)
  plot_df_orf_nonsig <- plot_df %>%
    filter(color_class %in% c("uORF", "dORF", "ncORF"), !significant)
  
  # Layer 4: Significant ORFs (larger, with border)
  plot_df_orf_sig <- plot_df %>%
    filter(color_class %in% c("uORF", "dORF", "ncORF"), significant)
  
  # Determine y-axis label based on log_scale
  y_label <- if(log_scale) {
    expression(log[10]("z-score"))
  } else {
    "z-score"
  }
  
  # Create the base plot with 4 layers - ALL using fill aesthetic
  p <- ggplot() +
    # Layer 1: Non-significant CDS (small, hollow circles with border)
    geom_point(
      data = plot_df_cds_nonsig,
      aes(x = rank, y = significancez_combined, fill = color_class),
      size = point_size_small,
      alpha = 0.6,
      shape = 21,  # hollow circle with border
      color = "#404040",  # dark grey border
      stroke = 0.2
    ) +
    # Layer 2: Significant CDS (larger, hollow circles with border)
    geom_point(
      data = plot_df_cds_sig,
      aes(x = rank, y = significancez_combined, fill = color_class),
      size = point_size_large,
      alpha = 0.6,
      shape = 21,  # hollow circle with border
      color = "#404040",  # dark grey border
      stroke = 0.2
    ) +
    # Layer 3: Non-significant ORFs (small, with border)
    geom_point(
      data = plot_df_orf_nonsig,
      aes(x = rank, y = significancez_combined, fill = color_class),
      size = point_size_small,
      alpha = 0.6,
      shape = 21,  # hollow circle with border
      color = "#404040",  # dark grey border
      stroke = 0.2  # thin border
    ) +
    # Layer 4: Significant ORFs (larger, with border)
    geom_point(
      data = plot_df_orf_sig,
      aes(x = rank, y = significancez_combined, fill = color_class),
      size = point_size_large,
      alpha = 0.6,
      shape = 21,  # hollow circle with border
      color = "#404040",  # dark grey border
      stroke = 0.2  # thin border
    ) +
    # Add horizontal reference lines
    geom_hline(yintercept = 0, color = "#CDCCCD", linetype = "solid", linewidth = 0.75) +
    geom_hline(yintercept = z_bounds[1], color = "#CDCCCD", linetype = "dashed", linewidth = 0.5) +
    geom_hline(yintercept = z_bounds[2], color = "#CDCCCD", linetype = "dashed", linewidth = 0.5) +
    # Set fill colors only (all points use fill now)
    scale_fill_manual(
      values = color_map,
      breaks = present_types,
      labels = legend_labels,
      name = legend_title
    ) +
    # Override fill legend appearance
    guides(
      fill = guide_legend(
        override.aes = list(
          shape = 21, 
          fill = color_map[present_types], 
          color = "#404040", 
          stroke = 0.3, 
          size = 3, 
          alpha = 1
        )
      )
    ) +
    # Labels
    labs(
      title = title,
      x = "Rank |z-score|",
      y = y_label
    ) +
    # Theme matching volcano plot
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain", size = base_size + 2),
      axis.title = element_text(face = "plain"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "#CDCCCD", linewidth = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_rect(fill = "white", color = "#CDCCCD", linewidth = 0.5),
      legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.title = element_text(face = "plain", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      panel.grid.major = element_line(color = "#CDCCCD", linewidth = 0.5),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, linewidth = 0.75),
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
    )
  
  # Add gene labels
  if (nrow(top_genes) > 0) {
    if (label_box) {
      p <- p + geom_label_repel(
        data = top_genes,
        aes(x = rank, y = significancez_combined, label = display_name),
        size = label_size,
        box.padding = 0.5,
        point.padding = 0.3,
        segment.color = "black",
        segment.size = 0.3,
        max.overlaps = max_label_overlap,
        min.segment.length = 0,
        force = 2,
        fill = "white",
        label.padding = 0.2
      )
    } else {
      p <- p + geom_text_repel(
        data = top_genes,
        aes(x = rank, y = significancez_combined, label = display_name),
        size = label_size,
        box.padding = 0.5,
        point.padding = 0.3,
        segment.color = "black",
        segment.size = 0.3,
        max.overlaps = max_label_overlap,
        min.segment.length = 0,
        force = 2
      )
    }
  }
  
  # Apply log10 scale if requested
  if (log_scale) {
    p <- p + scale_y_continuous(
      trans = scales::pseudo_log_trans(base = 10, sigma = 1),
      breaks = function(limits) {
        # Get default breaks
        default_breaks <- pretty(limits)
        # Add z_bounds and 0 if not already present
        all_breaks <- unique(c(default_breaks, 0, z_bounds))
        all_breaks <- all_breaks[all_breaks >= limits[1] & all_breaks <= limits[2]]
        sort(all_breaks)
      },
      name = y_label
    )
  } else {
    # For linear scale, add breaks at z_bounds
    p <- p + scale_y_continuous(
      breaks = function(limits) {
        # Get default breaks
        default_breaks <- pretty(limits)
        # Add z_bounds and 0 if not already present
        all_breaks <- unique(c(default_breaks, 0, z_bounds))
        all_breaks <- all_breaks[all_breaks >= limits[1] & all_breaks <= limits[2]]
        sort(all_breaks)
      },
      name = y_label
    )
  }
  
  # Save plots to output path if specified
  if (!is.null(output_path)) {
    # Create directory if it doesn't exist
    output_dir <- dirname(output_path)
    if (!dir.exists(output_dir) && output_dir != ".") {
      dir.create(output_dir, recursive = TRUE)
      message(sprintf("Created output directory: %s", output_dir))
    }
    
    # Get base filename without extension
    base_name <- tools::file_path_sans_ext(basename(output_path))
    output_dir_final <- if(output_dir == ".") "" else paste0(output_dir, "/")
    
    # Define file paths
    pdf_file <- paste0(output_dir_final, base_name, ".pdf")
    png_file <- paste0(output_dir_final, base_name, ".png")
    svg_file <- paste0(output_dir_final, base_name, ".svg")
    
    # Save PDF
    ggsave(pdf_file, plot = p, width = width, height = height, bg = "white")
    message(sprintf("✓ Saved PDF: %s", pdf_file))
    
    # Save PNG at high resolution (1200 DPI)
    ggsave(png_file, plot = p, width = width, height = height, dpi = 1200, bg = "white")
    message(sprintf("✓ Saved PNG: %s (1200 DPI)", png_file))
    
    # Save SVG
    ggsave(svg_file, plot = p, width = width, height = height, bg = "white")
    message(sprintf("✓ Saved SVG: %s", svg_file))
  }
  
  return(p)
}


agreement <- read_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/GFP Screen/agreement_deseqnorm_genes.tsv")
mle <- read_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/Dropout Screen/proliferation_d15_vs_d0_mle.gene_summary.txt")

# Filter by minimum sgRNA count (before plotting)
min_sgrna <- 4

df_filtered <- agreement %>%
  inner_join(mle, by = c("name" = "Gene")) %>%
  filter(sgRNA >= min_sgrna)

df_filtered$name <- gsub("ENSMUSG00000120992_ncORF_3:ENSMUSG00000120992_ncORF_4", "D17H_ncORF_3", df_filtered$name)

label_genes = c("Tlr2","Rela","Spi1","Zeb2","Irak1","Irak1_uORF_1","Ints3","Ints3_uORF_1:Ints3_uORF_2","Irf2_uORF_1:Irf2_uORF_2",
                "Nrf1", "Nrf1_uORF_1:Nrf1_uORF_2","Spi1_uORF_2","Gm33989_ncORF_2","Irf2",'ENSMUSG00000121502_ncORF_1',
                "Tbk1_uORF_1","Tbk1","Tlr2_uORF_3","Usp1","Tirap","Tirap_uORF_4","Tirap_uORF_3","Gm20186_ncORF_2","D17H_ncORF_3")

#"Rab22a_uORF_1","Rab22a","Tmem106b_uORF_3""Uspl1_uORF_1","Irf2",,"Gm20186_ncORF_2"
label_genes = c("Tlr2","Rela","Irak1","Irak1_uORF_1","Ints3_uORF_1:Ints3_uORF_2","Uspl1","Tmem106b",
                "Nrf1", "Nrf1_uORF_1:Nrf1_uORF_2","Gm33989_ncORF_2",'ENSMUSG00000121502_ncORF_1',"Cd36_uORF_7","Cd36",
                "Tbk1_uORF_1","Tbk1","Tlr2_uORF_3","Tirap","Tirap_uORF_4","Tirap_uORF_3","D17H_ncORF_3",
                "Pcgf3","Pcgf3_uORF_2")
# Example usage:
#df <- read_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/GFP Screen/agreement_deseqnorm_genes.tsv")
p <- create_significance_rank_plot_styled(
  df_filtered,
  n_labels_gene = 8,
  #n_labels_orf = 10,
  label_genes = label_genes,
  log_scale = TRUE,
  z_bounds = c(-2.5, 2.5),
  max_colons = 1,
  point_size_small = 1.5,
  point_size_large = 2.5,
  z_cutoff = 2.5,
  base_size = 9,
  label_size = 2.,
  width = 5,
  height = 5,
  fdr_cutoff = 0.05,
  output_path = "/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/GFP/Maude_rank"
)

print(p)
df_filtered %>% filter(grepl("uORF", name)) %>% head(20)

########################################################################################
########################################################################################
##########    BOTH SCREENS      ##################
########################################################################################
########################################################################################

library(tidyverse)
library(ggrepel)

plot_screen_comparison <- function(agreement_df, 
                                   mle_df,
                                   fdr_threshold = 0.01,
                                   wald_p_threshold = 0.05,
                                   min_sgrna = 4,
                                   label_genes = NULL,
                                   plot_title = NULL,
                                   base_size = 16,
                                   log_axes = FALSE,
                                   xlim = NULL,
                                   ylim = NULL,
                                   label_size = 3,
                                   width = 10,
                                   height = 8,
                                   output_dir = NULL) {
  
  # Check required columns in mle_df
  required_mle_cols <- c("Gene", "sgRNA", "Day15_vs_Day0|fdr", "Day15_vs_Day0|wald-p-value", "Day15_vs_Day0|beta")
  missing_mle_cols <- required_mle_cols[!required_mle_cols %in% colnames(mle_df)]
  if (length(missing_mle_cols) > 0) {
    stop(sprintf("Required columns not found in mle_df:\n  Missing: %s\n  Available columns: %s",
                 paste(missing_mle_cols, collapse = ", "),
                 paste(colnames(mle_df), collapse = ", ")))
  }
  
  # Inner join on name and Gene columns
  joined <- inner_join(agreement_df, mle_df, by = c("name" = "Gene"))
  
  # Filter by minimum sgRNA count
  joined <- joined %>%
    filter(sgRNA >= min_sgrna)
  
  # Create ORF type and significance categories
  # β-score significance requires BOTH fdr < threshold AND wald-p < threshold
  joined <- joined %>%
    mutate(
      # Classify ORF type based on gene name
      orf_type = case_when(
        grepl("ncORF", name) ~ "ncORF",
        grepl("uORF", name) ~ "uORF",
        grepl("dORF", name) ~ "dORF",
        !grepl("ORF", name) ~ "CDS",
        TRUE ~ "CDS"
      ),
      # Determine β-score significance (requires both FDR and wald-p thresholds)
      beta_sig = (`Day15_vs_Day0|fdr` < fdr_threshold) & (`Day15_vs_Day0|wald-p-value` < wald_p_threshold),
      # Significance category: which test showed significance
      significance = case_when(
        !beta_sig & fdr_combined > fdr_threshold ~ "neither",
        beta_sig & fdr_combined < fdr_threshold ~ "both",
        beta_sig & fdr_combined > fdr_threshold ~ "β-score",
        !beta_sig & fdr_combined < fdr_threshold & abs(significancez_combined) > 2.5 ~ "Z-score",
        TRUE ~ "neither"
      ),
      # Create log-transformed versions (log of absolute value, preserving sign)
      significancez_combined_log = sign(significancez_combined) * log10(abs(significancez_combined) + 1e-10),
      beta_log = sign(`Day15_vs_Day0|beta`) * log10(abs(`Day15_vs_Day0|beta`) + 1e-10)
    ) %>%
    select(-beta_sig)  # Remove helper column
  
  # Clip values to limits if provided (for visualization compression)
  if (!is.null(xlim)) {
    if (log_axes) {
      joined$significancez_combined_log <- pmax(xlim[1], pmin(xlim[2], joined$significancez_combined_log))
    } else {
      joined$significancez_combined <- pmax(xlim[1], pmin(xlim[2], joined$significancez_combined))
    }
  }
  if (!is.null(ylim)) {
    if (log_axes) {
      joined$beta_log <- pmax(ylim[1], pmin(ylim[2], joined$beta_log))
    } else {
      joined$`Day15_vs_Day0|beta` <- pmax(ylim[1], pmin(ylim[2], joined$`Day15_vs_Day0|beta`))
    }
  }
  
  # Count categories for significance legend
  sig_counts <- joined %>%
    group_by(significance) %>%
    summarise(n = n(), .groups = "drop")
  
  sig_label_counts <- setNames(sig_counts$n, sig_counts$significance)
  
  # Create significance levels and labels with proper ordering
  sig_levels <- c("Z-score", "β-score", "both", "neither")
  sig_labels <- c(
    "Z-score" = sprintf("Z-score (n=%d)", sig_label_counts["Z-score"]),
    "β-score" = sprintf("β-score (n=%d)", sig_label_counts["β-score"]),
    "both" = sprintf("both (n=%d)", sig_label_counts["both"]),
    "neither" = sprintf("neither (n=%d)", sig_label_counts["neither"])
  )
  
  joined$significance <- factor(joined$significance, levels = sig_levels)
  
  # ORF type color palette
  orf_palette <- c(
    "ncORF" = "#69BAEA",
    "uORF" = "#8D198D",
    "dORF" = "#D96F18",
    "CDS" = "#404040"
  )
  
  # Add background color for non-significant points
  bg_color <- "#D3D3D3"
  
  # Separate significant and non-significant data
  data_nonsig <- joined %>% filter(significance == "neither")
  data_sig <- joined %>% filter(significance != "neither")
  
  # Determine which columns to use based on log_axes parameter
  if (log_axes) {
    x_col <- "significancez_combined_log"
    y_col <- "beta_log"
    x_label <- "log10|Sorting z-score|"
    y_label <- expression(paste("log10|Dropout day 15 vs day 0 ", beta, "|"))
  } else {
    x_col <- "significancez_combined"
    y_col <- "Day15_vs_Day0|beta"
    x_label <- "Sorting z-score"
    y_label <- expression(paste("Dropout day 15 vs day 0 ", beta, "-score"))
  }
  
  # Create the plot
  p <- ggplot() +
    # Plot non-significant points first with background color and thin black outline
    geom_point(
      data = data_nonsig,
      aes(x = .data[[x_col]], 
          y = .data[[y_col]],
          shape = significance),
      color = "black",
      fill = "white",
      size = 2.5,
      alpha = 0.95,
      stroke = 0.15
    ) +
    # Plot significant points with ORF type color and significance shape
    geom_point(
      data = data_sig,
      aes(x = .data[[x_col]], 
          y = .data[[y_col]],
          color = orf_type,
          shape = significance,
          fill = orf_type),
      size = 2., 
      alpha = 0.9, 
      stroke = 0.3
    ) +
    
    # Threshold lines (at 0 for linear, at log10(1e-10) for log)
    geom_hline(yintercept = ifelse(log_axes, log10(1e-10), 0), 
               linetype = "dashed", color = "black", linewidth = 0.5, alpha = 0.5) +
    geom_vline(xintercept = ifelse(log_axes, log10(1e-10), 0), 
               linetype = "dashed", color = "black", linewidth = 0.5, alpha = 0.5) +
    # Color scale for ORF types
    scale_color_manual(
      values = orf_palette,
      breaks = c("ncORF", "uORF", "dORF", "CDS"),
      labels = c("ncORF" = "ncORF", 
                 "uORF" = "uORF", 
                 "dORF" = "dORF",
                 "CDS" = "CDS"),
      name = "ORF Type"
    ) +
    # Fill scale for ORF types (needed for hollow shapes)
    scale_fill_manual(
      values = orf_palette,
      breaks = c("ncORF", "uORF", "dORF", "CDS"),
      labels = c("ncORF" = "ncORF", 
                 "uORF" = "uORF", 
                 "dORF" = "dORF",
                 "CDS" = "CDS"),
      name = "ORF Type",
      guide = "none"
    ) +
    # Shape scale for significance
    scale_shape_manual(
      values = c("Z-score" = 24, "β-score" = 25, "both" = 23, "neither" = 21),
      breaks = names(sig_labels),
      labels = sig_labels,
      name = sprintf("Significant", fdr_threshold, wald_p_threshold)
    ) +
    # Labels
    labs(
      title = plot_title,
      x = x_label,
      y = y_label
    ) +
    # Theme
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain", size = base_size + 2),
      axis.title = element_text(face = "plain", size = base_size - 1),
      axis.text = element_text(color = "black", size = base_size - 3),
      axis.line = element_line(color = "#CDCCCD", size = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = "#CDCCCD", size = 0.5),
      legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.title = element_text(face = "plain", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      panel.grid.major = element_line(color = "#CDCCCD", size = 0.5),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, size = 0.75)
    )
  
  # Add guides to stack legends vertically on the right side
  p <- p + guides(
    color = guide_legend(title = "ORF Type", order = 1, ncol = 1, 
                         title.position = "top", title.hjust = 0.5),
    shape = guide_legend(title = sprintf("Significant", fdr_threshold, wald_p_threshold), 
                         order = 2, ncol = 1,
                         title.position = "top", title.hjust = 0.5)
  )
  
  # Add gene labels if provided
  if (!is.null(label_genes) && length(label_genes) > 0) {
    missing_genes <- label_genes[!label_genes %in% joined$name]
    if (length(missing_genes) > 0) {
      warning(sprintf("The following genes were not found in the data:\n  %s",
                      paste(missing_genes, collapse = ", ")))
    }
    
    label_data <- joined %>%
      filter(name %in% label_genes) %>%
      mutate(name_label = gsub("_", " ", name))
    
    if (nrow(label_data) > 0) {
      p <- p + geom_label_repel(
        data = label_data,
        aes(x = .data[[x_col]], 
            y = .data[[y_col]], 
            label = name_label),
        size = label_size,
        box.padding = 0.5,
        point.padding = 0.3,
        segment.color = "black",
        segment.linewidth = 0.3,
        max.overlaps = 20,
        min.segment.length = 0,
        force = 2,
        fill = "white",
        label.padding = 0.2
      )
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
      base_filename <- "screen_comparison_scatter"
    }
    
    png_file <- file.path(output_dir, paste0(base_filename, ".png"))
    pdf_file <- file.path(output_dir, paste0(base_filename, ".pdf"))
    svg_file <- file.path(output_dir, paste0(base_filename, ".svg"))
    
    ggsave(png_file, plot = p, width = width, height = height, dpi = 1200, bg = "white")
    message(sprintf("✓ Saved PNG: %s (1200 DPI)", png_file))
    
    ggsave(pdf_file, plot = p, width = width, height = height, bg = "white")
    message(sprintf("✓ Saved PDF: %s", pdf_file))
    
    ggsave(svg_file, plot = p, width = width, height = height, bg = "white")
    message(sprintf("✓ Saved SVG: %s", svg_file))
  }
  
  # Return plot and summary statistics
  return(list(
    plot = p,
    data = joined,
    summary = sig_counts
  ))
}

# Example usage:
agreement <- read_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/GFP Screen/agreement_deseqnorm_genes.tsv")
mle <- read_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/Dropout Screen/proliferation_d15_vs_d0_mle.gene_summary.txt")

agreement$name <- gsub("ENSMUSG00000120992_ncORF_3:ENSMUSG00000120992_ncORF_4", "D17H_ncORF_3", agreement$name)
mle$Gene <- gsub("ENSMUSG00000120992_ncORF_3:ENSMUSG00000120992_ncORF_4", "D17H_ncORF_3", mle$Gene)

label_genes = c("Tlr2","Rela","Irak1","Irak1_uORF_1","Ints3_uORF_1:Ints3_uORF_2","Uspl1","Tmem106b",
                "Nrf1", "Nrf1_uORF_1:Nrf1_uORF_2","Gm33989_ncORF_2",'ENSMUSG00000121502_ncORF_1',"Cd36_uORF_7",
                "Tbk1_uORF_1","Tbk1","Tlr2_uORF_3","Tirap","Tirap_uORF_4","Tirap_uORF_3","D17H_ncORF_3",
                "Pcgf3","Pcgf3_uORF_2","Spi1")

# 
result <- plot_screen_comparison(
  agreement_df = agreement,
  mle_df = mle,
  fdr_threshold = 0.05,
  plot_title = "Screen comparison",
  xlim = c(-10,10),
  ylim = c(-2,1),
  base_size = 8,
  width = 6.5,
  height = 4.75,
  label_size = 2,
  label_genes = label_genes,
  output_dir = "/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/GFP/"
)
#
# c("Tlr2","Tlr1","Rela","Spi1","Zeb2","Irak1","Irak1_uORF_1","Ints3","Ints3_uORF_1:Ints3_uORF_2","Irf2_uORF_1",
#                   "Nrf1", "Nrf1_uORF_1:Nrf1_uORF_2","Spi1_uORF_2","Gm33989_ncORF_2","Irf2",'ENSMUSG00000121502_ncORF_1',
#                   "Tbk1_uORF_1","Tbk1","Tlr2_uORF_3","Usp1","Tirap","Tirap_uORF_4","Tirap_uORF_3","Gm20186_ncORF_2",
#                   "Gt(ROSA)26Sor_ncORF_2")

print(result$plot)
print(result$data)

result$data %>%
  select(name, 
         orf_type, 
         significance,
         z_score = significancez_combined,
         beta = `Day15_vs_Day0|beta`,
         fdr_zscore = fdr_combined,
         fdr_beta = `Day15_vs_Day0|fdr`) %>%
  write_tsv("/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/screen_comparison_clean.tsv")




result$data$significancez_combined[grepl("dORF", result$significant_hits), ]

top_orfs <- result$data %>%
  filter(orf_type != "CDS") %>%
  mutate(abs_zscore = abs(significancez_combined)) %>%
  arrange(desc(abs_zscore)) %>%
  head(40)
top_orfs

sig_uorf_names <- result$data %>%
  filter(orf_type == "uORF", abs(significancez_combined) > 2.5 ) %>%
  pull(name)

sig_uorf_names


sig_uorf_names <- result$data %>%
  filter(orf_type == "ncORF", abs(significancez_combined) > 2.5 ) %>%
  pull(name)

sig_uorf_names


write_tsv(result$data, "/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Tables/GFP Screen/combined_screens.tsv")



########################################################################################
########################################################################################
##########    KNOWN HITS    ##################
########################################################################################
########################################################################################


plot_gene_significance <- function(tsv_paths, 
                                   gene_list,
                                   output_file = NULL,
                                   output_dir = NULL,
                                   plot_height = NULL,
                                   plot_width = 8,
                                   title = NULL,
                                   legend_title = "Median\nsignificanceZ",
                                   base_size = 11) {
  
  # Read and combine all TSV files
  data_list <- lapply(tsv_paths, function(file) {
    message("Reading: ", file)
    read_tsv(file, show_col_types = FALSE)
  })
  
  # Merge all dataframes on the 'name' column
  combined_data <- data_list[[1]]
  
  if (length(data_list) > 1) {
    for (i in 2:length(data_list)) {
      combined_data <- combined_data %>%
        full_join(data_list[[i]], by = "name", suffix = c("", paste0("_", i)))
    }
  }
  
  # Extract significanceZ columns
  sig_cols <- grep("significanceZ", names(combined_data), value = TRUE)
  
  if (length(sig_cols) == 0) {
    stop("No 'significanceZ' column found in the data")
  }
  
  # Filter to genes of interest
  plot_data <- combined_data %>%
    filter(name %in% gene_list) %>%
    select(name, all_of(sig_cols)) %>%
    as.data.frame()
  
  # Check that we found genes
  found_genes <- nrow(plot_data)
  missing_genes <- setdiff(gene_list, plot_data$name)
  
  if (found_genes == 0) {
    stop("None of the specified genes were found in the data")
  }
  
  if (length(missing_genes) > 0) {
    warning("The following genes were not found: ", paste(missing_genes, collapse = ", "))
  }
  
  # Calculate statistics for each gene
  stats_data <- plot_data %>%
    rowwise() %>%
    mutate(
      values = list(c_across(all_of(sig_cols))),
      values_clean = list(na.omit(values)),
      median = median(values_clean, na.rm = TRUE),
      q1 = quantile(values_clean, 0.25, na.rm = TRUE),
      q3 = quantile(values_clean, 0.75, na.rm = TRUE),
      iqr = q3 - q1,
      lower_fence = q1 - 1.5 * iqr,
      upper_fence = q3 + 1.5 * iqr,
      lower_whisker = max(min(values_clean), lower_fence),
      upper_whisker = min(max(values_clean), upper_fence)
    ) %>%
    ungroup() %>%
    select(name, median, lower_whisker, upper_whisker) %>%
    arrange(median) %>%
    mutate(name = factor(name, levels = name))
  
  # Create horizontal bar plot
  p <- ggplot(stats_data, aes(y = name)) +
    geom_errorbarh(aes(xmin = lower_whisker, xmax = upper_whisker),
                   height = 0.4,
                   linewidth = 0.8,
                   color = "black") +
    geom_col(aes(x = median, fill = median), 
             color = "black", 
             linewidth = 0.6,
             width = 0.6) +
    scale_fill_gradient(
      low = "#DFF5D8",
      high = "#5B9834",
      name = legend_title
    ) +
    labs(
      x = "significanceZ",
      y = NULL,
      title = title
    ) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain", size = base_size + 2),
      axis.title = element_text(face = "plain"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "#CDCCCD", linewidth = 0.75),
      axis.ticks = element_line(color = "#CDCCCD"),
      legend.position = c(0.98, 0.02),
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "#CDCCCD", linewidth = 0.5),
      legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
      legend.title = element_text(face = "plain", size = base_size - 2),
      legend.text = element_text(size = base_size - 3),
      panel.grid.major = element_line(color = "#CDCCCD", linewidth = 0.5),
      panel.border = element_rect(color = "#CDCCCD", fill = NA, linewidth = 0.75),
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
    )
  
  # Auto-calculate height if not provided
  if (is.null(plot_height)) {
    plot_height <- max(3, nrow(stats_data) * 0.35 + 2)
  }
  
  # Save outputs
  if (!is.null(output_dir)) {
    # Create directory if it doesn't exist
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
      message("Created directory: ", output_dir)
    }
    
    # Generate base filename without extension
    base_filename <- "gene_significance_plot"
    
    # Save PNG
    png_file <- file.path(output_dir, paste0(base_filename, ".png"))
    ggsave(png_file, 
           plot = p, 
           width = plot_width, 
           height = plot_height,
           dpi = 1200)
    message("Plot saved to: ", png_file)
    
    # Save PDF
    pdf_file <- file.path(output_dir, paste0(base_filename, ".pdf"))
    ggsave(pdf_file, 
           plot = p, 
           width = plot_width, 
           height = plot_height,
           dpi = 1200)
    message("Plot saved to: ", pdf_file)
    
    # Save SVG
    svg_file <- file.path(output_dir, paste0(base_filename, ".svg"))
    ggsave(svg_file, 
           plot = p, 
           width = plot_width, 
           height = plot_height,
           dpi = 1200)
    message("Plot saved to: ", svg_file)
  }
  
  # Legacy support for output_file parameter
  if (!is.null(output_file)) {
    ggsave(output_file, 
           plot = p, 
           width = plot_width, 
           height = plot_height,
           dpi = 300,
           device = NULL)
    message("Plot saved to: ", output_file)
  }
  
  # Print summary statistics
  cat("\nSummary Statistics:\n")
  print(stats_data, n = Inf)
  
  print(p)
}

paths = c("/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/GFP/MAUDE/Clone24/deseq_normalized_reads_geneLevelStats.tsv",
          "/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/GFP/MAUDE/Clone9/deseq_normalized_reads_geneLevelStats.tsv",
          "/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/GFP/MAUDE/Clone11/deseq_normalized_reads_geneLevelStats.tsv")
  
gene_list = c("Tlr2",
"Rela",
"Irak4",
"Myd88",
"Nfkb1",
"Tank",
"Tbk1",
"Pcgf1",
"Irf2",
"Chuk",
"Irak1",
"Tnfrsf1a",
"Traf6",
"Ikbkb",
"Mapk14",
"Tnfaip3",
"Tlr1",
"Tirap",
"Traf3",
"Nfkbia",
"Irak2",
"Tnip1")


plot_gene_significance(
  tsv_paths = paths,
  gene_list = gene_list,
  base_size = 14,
  legend_title = "z-score",
  plot_width = 3.5,
  plot_height = 5,
  output_dir = "/home/eric/Projects/sORFs/FinalAnalysis/Submission Material/Figures/Screen/GFP/"
  #output_file = "gene_significance_plot.png",
  #title = "Gene Significance Across Experiments"
)

