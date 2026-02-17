suppressPackageStartupMessages({
  library(fs); library(readr); library(dplyr); library(stringr)
  library(tximport); library(edgeR); library(limma); library(tibble)
})

# ---------- Discovery function ----------
discover_samples_hierarchical <- function(root) {
  # Find all quant.sf files
  qsf_files <- dir_ls(root, type = "file", recurse = TRUE, regexp = "quant\\.sf$")
  
  if (length(qsf_files) == 0) {
    stop("No quant.sf files found under: ", root)
  }
  
  samples <- list()
  for (qf in qsf_files) {
    # Parse path: root/Celltype/Dataset/Condition_repN/quant.sf
    parts <- path_split(path_dir(qf))[[1]]
    n <- length(parts)
    
    # Assuming structure: .../Celltype/Dataset/Condition_repN
    condition_rep <- parts[n]      # e.g., "BMDM_rep1"
    dataset <- parts[n - 1]        # e.g., "PRJNA482293"
    celltype <- parts[n - 2]       # e.g., "Macrophage"
    
    # Parse replicate from condition
    re <- "^(.*)_rep(\\d+)$"
    if (str_detect(condition_rep, re)) {
      matches <- str_match(condition_rep, re)
      base_condition <- matches[, 2]
      replicate <- as.integer(matches[, 3])
    } else {
      base_condition <- condition_rep
      replicate <- NA_integer_
    }
    
    # Create combined identifier
    combined_id <- paste(celltype, dataset, base_condition, sep = "_")
    sample_id <- paste(celltype, dataset, condition_rep, sep = "_")
    
    samples[[length(samples) + 1]] <- tibble(
      celltype = celltype,
      dataset = dataset,
      condition = condition_rep,
      base_condition = base_condition,
      replicate = replicate,
      combined_id = combined_id,
      sample_id = sample_id,
      quant = as.character(qf)
    )
  }
  
  bind_rows(samples)
}

# ---------- Aggregation helper ----------
aggregate_by_group <- function(mat, group, fun = c("mean", "median")) {
  fun <- match.arg(fun)
  group <- droplevels(as.factor(group))
  
  out <- sapply(levels(group), function(g) {
    idx <- which(group == g)
    if (length(idx) == 1) {
      mat[, idx, drop = FALSE]
    } else {
      if (fun == "mean") {
        rowMeans(mat[, idx, drop = FALSE], na.rm = TRUE)
      } else {
        apply(mat[, idx, drop = FALSE], 1, median, na.rm = TRUE)
      }
    }
  })
  
  if (is.vector(out)) {
    out <- matrix(out, ncol = 1)
    colnames(out) <- levels(group)[1]
    rownames(out) <- rownames(mat)
  }
  as.matrix(out)
}

# ---------- Main processing function ----------
process_samples_with_batch_correction <- function(
    root,
    tx2gene_path,
    min_count = 10,
    min_prop = 0.2,
    aggregate_reps = TRUE,
    rep_agg_fun = "mean",
    batch_correction = TRUE,
    outdir = "processed_out"
) {
  
  dir_create(outdir)
  
  # 1) Discover samples
  message("Scanning samples under: ", root)
  samples <- discover_samples_hierarchical(root)
  message("Discovered ", nrow(samples), " samples across ",
          length(unique(samples$dataset)), " dataset(s).")
  write_csv(samples, file.path(outdir, "samples_metadata.csv"))
  
  # 2) tximport to gene-level counts
  message("Running tximport...")
  tx2gene <- read_tsv(tx2gene_path, col_names = c("tx", "gene"), show_col_types = FALSE)
  files <- setNames(samples$quant, samples$sample_id)
  txi <- tximport(files, type = "salmon", tx2gene = tx2gene,
                  countsFromAbundance = "lengthScaledTPM")
  
  counts <- txi$counts
  
  # 3) Filter low-count genes
  message("Filtering genes (min_count=", min_count, ", min_prop=", min_prop, ")")
  keep <- rowSums(counts >= min_count) >= ceiling(ncol(counts) * min_prop)
  counts_f <- counts[keep, , drop = FALSE]
  message("Kept ", nrow(counts_f), "/", nrow(counts), " genes")
  
  # 4) Aggregate replicates BEFORE normalization (on counts)
  if (aggregate_reps) {
    message("Aggregating replicates per condition using ", rep_agg_fun)
    
    # Aggregate at combined_id level (Celltype_Dataset_Condition)
    counts_agg <- aggregate_by_group(counts_f, samples$combined_id, fun = rep_agg_fun)
    
    # Create new sample metadata for aggregated data
    samples_agg <- samples %>%
      group_by(celltype, dataset, combined_id, base_condition) %>%
      summarise(n_reps = n(), .groups = "drop") %>%
      rename(condition = base_condition)
    
    counts_use <- counts_agg
    samples_use <- samples_agg
    sample_names <- samples_agg$combined_id
  } else {
    counts_use <- counts_f
    samples_use <- samples
    sample_names <- samples$sample_id
  }
  
  # 5) TMM normalization and log(1+CPM)
  message("TMM normalization and log(1+CPM) transformation")
  y <- DGEList(counts = counts_use)
  y <- calcNormFactors(y, method = "TMM")
  
  # log(1 + CPM) instead of log2(CPM + prior)
  cpm_vals <- cpm(y, log = FALSE)
  logCPM <- log(1 + cpm_vals)
  
  colnames(logCPM) <- sample_names
  
  # 6) Batch correction at Dataset level
  logCPM_corrected <- logCPM
  if (batch_correction && length(unique(samples_use$dataset)) > 1) {
    message("Applying batch correction (batch = dataset)")
    
    # Design matrix with condition (or combined_id)
    if (aggregate_reps) {
      mm <- model.matrix(~ 0 + factor(samples_use$condition))
    } else {
      mm <- model.matrix(~ 0 + factor(samples_use$base_condition))
    }
    
    logCPM_corrected <- removeBatchEffect(
      logCPM,
      batch = factor(samples_use$dataset),
      design = mm
    )
    message("Batch correction complete")
  } else {
    message("Batch correction skipped (single dataset or batch_correction=FALSE)")
  }
  
  # 7) Return results
  list(
    logCPM_raw = logCPM,
    logCPM_corrected = logCPM_corrected,
    samples = samples_use,
    genes = rownames(logCPM_corrected)
  )
}

# ---------- Main processing function ----------
merge_proteomics_with_expression <- function(
    merged_final_path,
    peptide_mapping_path,
    expression_matrix,  # from process_samples_with_batch_correction result
    source = c("ribotish", "price"),
    verbose = TRUE
) {
  
  source <- match.arg(source)
  
  message("Reading input files...")
  
  # Read the TSVs
  merged_final <- read_tsv(merged_final_path, show_col_types = FALSE)
  
  # Read peptide mapping - handle potential header issue
  peptide_mapping <- read_tsv(peptide_mapping_path, show_col_types = FALSE)
  
  # Fix column names if they're concatenated
  if ("Total_Matching_PeptidesUnique_Matching_Peptides" %in% colnames(peptide_mapping)) {
    old_cols <- ncol(peptide_mapping)
    colnames(peptide_mapping)[colnames(peptide_mapping) == "Total_Matching_PeptidesUnique_Matching_Peptides"] <- 
      "Total_Matching_Peptides"
    
    if (old_cols > which(colnames(peptide_mapping) == "Total_Matching_Peptides")) {
      idx <- which(colnames(peptide_mapping) == "Total_Matching_Peptides") + 1
      if (idx <= length(colnames(peptide_mapping))) {
        colnames(peptide_mapping)[idx] <- "Unique_Matching_Peptides"
      }
    }
  }
  
  # Calculate amino acid length (strip trailing asterisk if present)
  if ("AASeq" %in% colnames(peptide_mapping)) {
    peptide_mapping <- peptide_mapping %>%
      mutate(
        AASeq_clean = str_replace(AASeq, "\\*$", ""),  # Remove trailing asterisk
        AA_Length = nchar(AASeq_clean)
      )
    message("Calculated amino acid lengths (after removing stop codon '*')")
  } else {
    warning("AASeq column not found in peptide mapping file")
  }
  
  message("Using source: ", source)
  
  # Select the appropriate orf_ID column based on source
  orf_id_col <- paste0("orf_ID_", source)
  
  if (!orf_id_col %in% colnames(merged_final)) {
    stop("Column ", orf_id_col, " not found in merged_final. Available columns: ",
         paste(colnames(merged_final), collapse = ", "))
  }
  
  # Filter out rows where the orf_ID is "none" or NA
  merged_final_filtered <- merged_final %>%
    filter(!is.na(.data[[orf_id_col]]) & .data[[orf_id_col]] != "none")
  
  message("Found ", nrow(merged_final_filtered), " non-none ORFs from ", source)
  
  # ===== MERGE 1: ORFs with Proteomics =====
  # Merge with peptide mapping - include AA_Length
  merged_data <- merged_final_filtered %>%
    inner_join(
      peptide_mapping %>% select(ORF_ID, Total_Matching_Peptides, Unique_Matching_Peptides, AA_Length),
      by = setNames("ORF_ID", orf_id_col)
    ) %>%
    select(ORF_id, Symbol, Type, Total_Matching_Peptides, Unique_Matching_Peptides, AA_Length)
  
  message("After merging with proteomics: ", nrow(merged_data), " ORFs with peptides")
  
  # Identify ORFs that failed to merge with proteomics
  orfs_no_peptides <- merged_final_filtered %>%
    anti_join(
      peptide_mapping %>% select(ORF_ID),
      by = setNames("ORF_ID", orf_id_col)
    ) %>%
    select(ORF_id, Symbol, Type, !!sym(orf_id_col))
  
  if (verbose && nrow(orfs_no_peptides) > 0) {
    message("\n=== ORFs without proteomics data (n=", nrow(orfs_no_peptides), ") ===")
    print(orfs_no_peptides %>% head(20))
    if (nrow(orfs_no_peptides) > 20) {
      message("... and ", nrow(orfs_no_peptides) - 20, " more")
    }
  }
  
  # ===== MERGE 2: Add Expression Data =====
  # Convert expression matrix to dataframe if it's a matrix
  if (is.matrix(expression_matrix)) {
    expr_df <- as.data.frame(expression_matrix) %>%
      rownames_to_column("gene")
  } else if ("gene" %in% colnames(expression_matrix)) {
    expr_df <- expression_matrix
  } else {
    expr_df <- expression_matrix %>%
      rownames_to_column("gene")
  }
  
  # Merge with expression data
  final_data <- merged_data %>%
    inner_join(expr_df, by = c("Symbol" = "gene"))
  
  message("\nFinal merged data: ", nrow(final_data), " ORFs with expression data")
  
  # Identify ORFs that had peptides but no expression data
  orfs_no_expression <- merged_data %>%
    anti_join(expr_df, by = c("Symbol" = "gene"))
  
  if (verbose && nrow(orfs_no_expression) > 0) {
    message("\n=== ORFs with peptides but no expression data (n=", nrow(orfs_no_expression), ") ===")
    print(orfs_no_expression %>% 
            select(ORF_id, Symbol, Type, Total_Matching_Peptides, Unique_Matching_Peptides, AA_Length) %>%
            head(20))
    if (nrow(orfs_no_expression) > 20) {
      message("... and ", nrow(orfs_no_expression) - 20, " more")
    }
    
    # Show unique symbols that are missing
    missing_symbols <- unique(orfs_no_expression$Symbol)
    message("\nUnique symbols missing from expression data (n=", length(missing_symbols), "):")
    message(paste(head(missing_symbols, 30), collapse = ", "))
    if (length(missing_symbols) > 30) {
      message("... and ", length(missing_symbols) - 30, " more")
    }
  }
  
  # ===== Summary Statistics =====
  message("\n=== MERGE SUMMARY ===")
  message("Starting ORFs: ", nrow(merged_final_filtered))
  message("Lost in proteomics merge: ", nrow(orfs_no_peptides), 
          " (", round(100 * nrow(orfs_no_peptides) / nrow(merged_final_filtered), 1), "%)")
  message("Lost in expression merge: ", nrow(orfs_no_expression),
          " (", round(100 * nrow(orfs_no_expression) / nrow(merged_data), 1), "%)")
  message("Final ORFs: ", nrow(final_data),
          " (", round(100 * nrow(final_data) / nrow(merged_final_filtered), 1), "% of starting)")
  
  # Show AA_Length summary
  if ("AA_Length" %in% colnames(final_data)) {
    message("\nAmino acid length summary:")
    print(summary(final_data$AA_Length))
  }
  
  return(list(
    data = final_data,
    no_peptides = orfs_no_peptides,
    no_expression = orfs_no_expression
  ))
}

suppressPackageStartupMessages({
  library(pheatmap); library(dplyr); library(stringr); library(tibble)
  library(RColorBrewer); library(svglite)
})

plot_proteomics_expression_heatmap <- function(
    merged_data,
    outdir = "heatmap_out",
    outname = "proteomics_expression_heatmap",
    min_peptides = 2,
    min_unique_peptides = 2,
    max_peptide = 30,  # NEW: cap for peptide counts
    peptide_filter_mode = c("and", "or"),
    cluster_cols_by_celltype = TRUE,
    scale_rows = FALSE,
    q_low = 0.02,
    q_high = 0.98,
    cell_w_mm = 12,
    cell_h_mm = 12,
    pad_left_mm = 50,
    pad_right_mm = 25,
    pad_top_mm = 20,
    pad_bottom_mm = 15,
    fontsize_row = 8,
    fontsize_col = 10,
    max_png_dim_in = 100,
    split_by_type = TRUE,
    show_peptide_counts = TRUE
) {
  
  peptide_filter_mode <- match.arg(peptide_filter_mode)
  
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  message("Preparing data for heatmap...")
  
  # Filter by peptide counts with AND or OR logic
  n_before <- nrow(merged_data)
  
  if (peptide_filter_mode == "and") {
    merged_data <- merged_data %>%
      filter(Total_Matching_Peptides >= min_peptides &
               Unique_Matching_Peptides >= min_unique_peptides)
    message("Filter mode: AND (both conditions must be met)")
  } else {
    merged_data <- merged_data %>%
      filter(Total_Matching_Peptides >= min_peptides |
               Unique_Matching_Peptides >= min_unique_peptides)
    message("Filter mode: OR (either condition can be met)")
  }
  
  n_after <- nrow(merged_data)
  
  message("Filtered ORFs: ", n_before, " -> ", n_after, 
          " (min_peptides=", min_peptides, ", min_unique_peptides=", min_unique_peptides, ")")
  
  if (n_after == 0) {
    stop("No ORFs pass the peptide filters!")
  }
  
  # Cap peptide counts at max_peptide
  merged_data <- merged_data %>%
    mutate(
      Total_Matching_Peptides_capped = pmin(Total_Matching_Peptides, max_peptide),
      Unique_Matching_Peptides_capped = pmin(Unique_Matching_Peptides, max_peptide)
    )
  
  message("Capped peptide counts at max_peptide=", max_peptide)
  
  # Identify expression columns
  metadata_cols <- c("ORF_id", "Symbol", "Type", "Total_Matching_Peptides", "Unique_Matching_Peptides",
                     "Total_Matching_Peptides_capped", "Unique_Matching_Peptides_capped", "AA_Length")
  expr_cols <- setdiff(colnames(merged_data), metadata_cols)
  
  if (length(expr_cols) == 0) {
    stop("No expression columns found.")
  }
  
  message("Found ", length(expr_cols), " expression columns")
  
  # Split by ORF type and sort each independently
  if (split_by_type) {
    ncorf_data <- merged_data %>% 
      filter(Type == "ncORF") %>%
      arrange(desc(Unique_Matching_Peptides), desc(Total_Matching_Peptides))
    
    other_data <- merged_data %>% 
      filter(Type != "ncORF") %>%
      arrange(desc(Unique_Matching_Peptides), desc(Total_Matching_Peptides))
    
    message("\nSplitting by ORF type:")
    message("  Protein-coding ORFs: ", nrow(other_data))
    message("  ncORFs (lncRNAs): ", nrow(ncorf_data))
    
    # Combine: protein-coding first, then ncORFs
    merged_data <- bind_rows(other_data, ncorf_data)
    
    # Calculate gap position (between the two types)
    gap_position <- nrow(other_data)
    gaps_row <- gap_position
    
    message("Gap row position: ", gap_position)
  } else {
    # Single heatmap, sorted by peptides
    merged_data <- merged_data %>%
      arrange(desc(Unique_Matching_Peptides), desc(Total_Matching_Peptides))
    gaps_row <- NULL
  }
  
  # Extract expression matrix
  mat_plot <- merged_data %>%
    select(ORF_id, all_of(expr_cols)) %>%
    column_to_rownames("ORF_id") %>%
    as.matrix()
  
  # Parse column metadata
  col_parts <- str_split_fixed(colnames(mat_plot), "_", 3)
  
  if (ncol(col_parts) >= 3 && !all(col_parts[, 2] == "")) {
    celltype <- col_parts[, 1]
    dataset <- col_parts[, 2]
    condition <- col_parts[, 3]
    celltype_dataset <- paste(celltype, dataset, sep = "_")
  } else {
    # Handle 2-part names
    col_parts2 <- str_split_fixed(colnames(mat_plot), "_", 2)
    celltype <- col_parts2[, 1]
    dataset <- celltype
    condition <- col_parts2[, 2]
    celltype_dataset <- celltype
  }
  
  # Order columns by cell type (NO GAPS)
  if (cluster_cols_by_celltype) {
    message("Ordering columns by cell type")
    
    col_order_df <- data.frame(
      idx = 1:ncol(mat_plot),
      celltype = celltype,
      dataset = dataset,
      condition = condition,
      colname = colnames(mat_plot),
      stringsAsFactors = FALSE
    )
    
    col_order_df <- col_order_df %>%
      arrange(celltype, dataset, condition)
    
    # Reorder matrix
    mat_plot <- mat_plot[, col_order_df$idx, drop = FALSE]
    
    # Update metadata vectors
    celltype <- col_order_df$celltype
    dataset <- col_order_df$dataset
    condition <- col_order_df$condition
    celltype_dataset <- paste(celltype, dataset, sep = "_")
  }
  
  # NO vertical gaps
  gaps_col <- NULL
  
  # Optional row scaling
  if (scale_rows) {
    mat_plot <- t(scale(t(mat_plot)))
    message("Applied row-wise z-score scaling")
  }
  
  # Color scale limits
  lims <- as.numeric(quantile(as.vector(mat_plot), probs = c(q_low, q_high), na.rm = TRUE))
  if (!is.finite(lims[1]) || !is.finite(lims[2]) || lims[1] == lims[2]) {
    lims <- range(mat_plot, na.rm = TRUE)
  }
  message("Color scale limits: [", sprintf("%.2f", lims[1]), ", ", sprintf("%.2f", lims[2]), "]")
  
  # Build row annotations - USE CAPPED PEPTIDE COUNTS
  if (show_peptide_counts) {
    ann_row <- merged_data %>%
      select(ORF_id, Type, Total_Matching_Peptides_capped, Unique_Matching_Peptides_capped) %>%
      column_to_rownames("ORF_id")
    
    # Rename columns for cleaner legend
    colnames(ann_row)[colnames(ann_row) == "Unique_Matching_Peptides_capped"] <- "Peptides (Unique)"
    colnames(ann_row)[colnames(ann_row) == "Total_Matching_Peptides_capped"] <- "Peptides (Total)"
    
  } else {
    ann_row <- merged_data %>%
      select(ORF_id, Type) %>%
      column_to_rownames("ORF_id")
  }
  ann_row <- ann_row[rownames(mat_plot), , drop = FALSE]
  
  # Build row labels - USE FULL ORF_id WITH SPACES AND AA LENGTH IN PARENTHESES
  if ("AA_Length" %in% colnames(merged_data)) {
    row_labels <- merged_data %>%
      select(ORF_id, AA_Length) %>%
      mutate(label = paste0(gsub("_", " ", ORF_id), " (", AA_Length, ")")) %>%
      column_to_rownames("ORF_id")
  } else {
    row_labels <- merged_data %>%
      select(ORF_id) %>%
      mutate(label = gsub("_", " ", ORF_id)) %>%
      column_to_rownames("ORF_id")
    warning("AA_Length column not found - labels will not include amino acid length")
  }
  labels_row <- row_labels[rownames(mat_plot), "label"]
  
  # Build column annotations with celltype
  ann_col <- data.frame(
    celltype = celltype,
    dataset = celltype_dataset,
    row.names = colnames(mat_plot),
    stringsAsFactors = FALSE
  )
  
  # Column labels - show condition
  labels_col <- condition
  
  message("DEBUG: Unique celltypes found: ", paste(unique(celltype), collapse = ", "))
  
  # Define annotation colors
  ann_colors <- list()
  
  # ORF Type colors
  ann_colors$Type <- c(
    "uORF" = "#8D198D",
    "ncORF" = "#69BAEA",
    "dORF" = "#D96F18",
    "iORF" = "#CD78BD"
  )
  
  
  # Cell type colors
  ann_colors$celltype <- c(
    "BCells" = "#F1B995",
    "Neutrophil" = "#CD7CAA",
    "CD8TCells" = "#808FA2",
    "CD4TCells" = "#B2DAD7",
    "Macrophage" = "#9493C6"
  )
  
  if (show_peptide_counts) {
    # Use filter thresholds as the minimum for the legend
    min_peptide <- min(min_peptides, min_unique_peptides)
    max_peptide_actual <- min(max_peptide, 
                              max(merged_data$Unique_Matching_Peptides_capped, 
                                  merged_data$Total_Matching_Peptides_capped, na.rm = TRUE))
    
    # Create factor levels
    peptide_levels <- as.character(min_peptide:max_peptide_actual)
    n_levels <- length(peptide_levels)
    
    # Create grayscale gradient starting at gray85 (darker than white) to gray20
    peptide_colors <- colorRampPalette(c("#D9D9D9", "gray20"))(n_levels)
    
    # Named vector for factors
    ann_colors$`Peptides (Unique)` <- setNames(peptide_colors, peptide_levels)
    ann_colors$`Peptides (Total)` <- setNames(peptide_colors, peptide_levels)
    
    message("Peptide count range: ", min_peptide, " to ", max_peptide_actual, " (", n_levels, " levels)")
  }
  # Calculate figure dimensions
  n_cols <- ncol(mat_plot)
  n_rows <- nrow(mat_plot)
  
  fig_w_in <- (n_cols * cell_w_mm + pad_left_mm + pad_right_mm) / 25.4
  fig_h_in <- (n_rows * cell_h_mm + pad_top_mm + pad_bottom_mm) / 25.4
  
  message("Figure dimensions: ", sprintf("%.2f x %.2f inches", fig_w_in, fig_h_in))
  message("Heatmap cells: ", n_rows, " rows × ", n_cols, " columns")
  
  # Check PNG feasibility
  png_possible <- (fig_w_in <= max_png_dim_in && fig_h_in <= max_png_dim_in)
  
  if (!png_possible) {
    message("*** WARNING: Heatmap too large for PNG output ***")
    message("    Consider: cell_h_mm=6, or increase min_peptides filter")
  }
  
  # Color palette
  pal <- colorRampPalette(c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"))(256)
  
  # Helper function to render heatmap
  render_pheatmap_fixedcells <- function(dev_open, dev_close, file_path) {
    dev_open(file_path, width = fig_w_in, height = fig_h_in)
    
    pheatmap_args <- list(
      mat = mat_plot,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      border_color = NA,
      scale = "none",
      show_rownames = TRUE,
      show_colnames = TRUE,
      labels_row = labels_row,
      labels_col = labels_col,
      annotation_col = ann_col,
      annotation_row = ann_row,
      gaps_row = gaps_row,
      gaps_col = gaps_col,
      color = pal,
      breaks = seq(lims[1], lims[2], length.out = length(pal) + 1),
      legend = TRUE,
      cellwidth = cell_w_mm,
      cellheight = cell_h_mm,
      fontsize_row = fontsize_row,
      fontsize_col = fontsize_col,
      annotation_colors = ann_colors
    )
    
    do.call(pheatmap::pheatmap, pheatmap_args)
    
    dev_close()
    message("Wrote: ", file_path)
  }
  
  out_base <- file.path(outdir, outname)
  
  # PNG - only if size allows
  if (png_possible) {
    render_pheatmap_fixedcells(
      function(fp, width, height) {
        grDevices::png(fp, width = width, height = height, units = "in", res = 300)
      },
      grDevices::dev.off,
      paste0(out_base, ".png")
    )
  } else {
    message("Skipping PNG output (too large)")
  }
  
  # PDF
  render_pheatmap_fixedcells(
    function(fp, width, height) {
      grDevices::pdf(fp, width = width, height = height)
    },
    grDevices::dev.off,
    paste0(out_base, ".pdf")
  )
  
  # SVG
  render_pheatmap_fixedcells(
    function(fp, width, height) {
      svglite::svglite(fp, width = width, height = height)
    },
    grDevices::dev.off,
    paste0(out_base, ".svg")
  )
  
  message("\nHeatmap generation complete!")
  
  if (exists("other_data") && nrow(other_data) > 0) {
    message("\nTop protein-coding ORFs:")
    print(other_data %>% 
            select(ORF_id, Symbol, Type, Total_Matching_Peptides, Unique_Matching_Peptides) %>%
            head(5))
  }
  
  if (exists("ncorf_data") && nrow(ncorf_data) > 0) {
    message("\nTop ncORFs:")
    print(ncorf_data %>% 
            select(ORF_id, Symbol, Type, Total_Matching_Peptides, Unique_Matching_Peptides) %>%
            head(5))
  }
  
  invisible(list(
    matrix = mat_plot,
    row_annotation = ann_row,
    col_annotation = ann_col,
    color_limits = lims,
    filtered_data = merged_data
  ))
}


# ---------- Example usage ----------

input_dir = "/home/eric/Projects/sORFs/FinalAnalysis/Leukocyte_RNASeq/FinalSet"
t2g = "/home/eric/Projects/sORFs/FinalAnalysis/analyses_repo/tx2geneM31Comp.tsv"

result <- process_samples_with_batch_correction(
  root = input_dir,
  tx2gene_path = t2g,
  min_count = 10,
  min_prop = 0.01,
  aggregate_reps = TRUE,
  rep_agg_fun = "mean",
  batch_correction = TRUE,
  outdir = input_dir
)

merged_result <- merge_proteomics_with_expression(
  merged_final_path = "/home/eric/Projects/sORFs/FinalAnalysis/RiboSeqResults/merged_final.tsv",
  peptide_mapping_path = "/home/eric/Projects/sORFs/FinalAnalysis/Proteomics/price_peptide_mapping.tsv",
  expression_matrix = result$logCPM_corrected,
  source = "price"
)

plot_proteomics_expression_heatmap(
  merged_data = merged_result$data,
  outdir = "heatmap_out",
  outname = "proteomics_expression",
  cluster_cols = TRUE,
  split_by_type = TRUE,  # Changed from cluster_by_type
  scale_rows = FALSE,
  min_peptides = 5,
  min_unique_peptides = 2,
  peptide_filter_mode = "or",
  max_peptide = 20
)

summary(merged_result$data)
summary(merged_result$data$Total_Matching_Peptides)


write.table(merged_result[["data"]], 
            file = "/home/eric/Projects/sORFs/FinalAnalysis/Submission_Material/PreprocessedTables/3_Fig2/PRICE_expression.tsv", 
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)

# # Access the batch-corrected log(1+CPM) matrix
# expr_matrix <- result$logCPM_corrected
# 
# # Convert to dataframe with gene names
# expr_df <- as.data.frame(expr_matrix) %>%
#   rownames_to_column("gene")
# 
# write_csv(expr_df, "expression_matrix_corrected.csv")