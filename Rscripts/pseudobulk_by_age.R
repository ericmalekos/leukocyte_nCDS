# ==============================================================================
# Pseudobulk Analysis Pipeline for scRNA-seq Aging Studies
# ==============================================================================
# 
# Functions for aggregating single-cell data to pseudobulk and running
# differential expression analysis with DESeq2.
#
# Designed for Tabula Muris Senis data structure but generalizable.
# ==============================================================================

library(SingleCellExperiment)
library(DESeq2)
library(dplyr)
library(tidyr)
library(Matrix)

# ------------------------------------------------------------------------------
# CORE AGGREGATION FUNCTIONS
# ------------------------------------------------------------------------------

#' Create pseudobulk samples from SingleCellExperiment
#'
#' Aggregates counts by cell type, sample (mouse), and optionally tissue.
#' Returns a list containing the count matrix and sample metadata.
#'
#' @param sce SingleCellExperiment object
#' @param cell_type_col Column name for cell type annotation
#' @param sample_col Column name for biological replicate (mouse ID)
#' @param age_col Column name for age
#' @param tissue_col Column name for tissue (set NULL to ignore tissue)
#' @param min_cells Minimum cells required per pseudobulk sample
#' @param exclude_celltypes Character vector of cell types to exclude (e.g., "nan")
#'
#' @return List with 'counts' (matrix) and 'metadata' (data.frame)
create_pseudobulk <- function(sce,
                              cell_type_col = "cell_ontology_class",
                              sample_col = "mouse.id",
                              age_col = "age",
                              tissue_col = "tissue",
                              min_cells = 10,
                              exclude_celltypes = c("nan", "NA", "")) {
  
  # Extract metadata
  meta <- as.data.frame(colData(sce))
  
  # Filter excluded cell types
  keep_cells <- !meta[[cell_type_col]] %in% exclude_celltypes
  if (sum(!keep_cells) > 0) {
    message(sprintf("Filtering %d cells with excluded cell type annotations", sum(!keep_cells)))
  }
  
  sce <- sce[, keep_cells]
  meta <- meta[keep_cells, ]
  
  
  # Create grouping variable
  if (!is.null(tissue_col)) {
    meta$pb_group <- paste(meta[[cell_type_col]], 
                           meta[[tissue_col]], 
                           meta[[sample_col]], 
                           sep = "___")
  } else {
    meta$pb_group <- paste(meta[[cell_type_col]], 
                           meta[[sample_col]], 
                           sep = "___")
  }
  
  # Count cells per group
  cell_counts <- table(meta$pb_group)
  valid_groups <- names(cell_counts)[cell_counts >= min_cells]
  
  message(sprintf("Found %d pseudobulk groups with >= %d cells (out of %d total groups)",
                  length(valid_groups), min_cells, length(cell_counts)))
  
  # Filter to valid groups
  meta <- meta[meta$pb_group %in% valid_groups, ]
  sce <- sce[, rownames(meta)]
  
  # Aggregate counts
  message("Aggregating counts...")
  counts_mat <- counts(sce)
  
  # Use sparse matrix operations for efficiency
  group_factor <- factor(meta$pb_group, levels = valid_groups)
  
  # Create indicator matrix for aggregation
  indicator <- sparseMatrix(
    i = as.integer(group_factor),
    j = seq_along(group_factor),
    x = 1,
    dims = c(length(valid_groups), ncol(counts_mat))
  )
  rownames(indicator) <- valid_groups
  
  # Aggregate: pseudobulk_counts = indicator %*% t(counts_mat)
  pb_counts <- as.matrix(indicator %*% t(counts_mat))
  pb_counts <- t(pb_counts)
  rownames(pb_counts) <- rownames(counts_mat)
  
  # Ensure integer counts for DESeq2
  pb_counts <- round(pb_counts)
  mode(pb_counts) <- "integer"
  
  # Create metadata for pseudobulk samples
  pb_meta <- meta %>%
    group_by(pb_group) %>%
    summarise(
      cell_type = first(.data[[cell_type_col]]),
      sample_id = first(.data[[sample_col]]),
      age = first(.data[[age_col]]),
      tissue = if (!is.null(tissue_col)) first(.data[[tissue_col]]) else NA_character_,
      n_cells = n(),
      .groups = "drop"
    ) %>%
    as.data.frame()
  
  rownames(pb_meta) <- pb_meta$pb_group
  pb_meta <- pb_meta[colnames(pb_counts), ]
  
  # Parse age to numeric months
  pb_meta$age_months <- as.numeric(gsub("m$", "", pb_meta$age))
  
  # Create age factor (NOT ordered - DESeq2 doesn't support ordered factors in formulas)
  age_levels <- sort(unique(pb_meta$age_months))
  pb_meta$age_factor <- factor(pb_meta$age_months, 
                               levels = age_levels,
                               ordered = FALSE)
  
  return(list(
    counts = pb_counts,
    metadata = pb_meta
  ))
}


#' Summarize pseudobulk dataset
#'
#' Prints summary statistics about the pseudobulk data
#'
#' @param pb_data Output from create_pseudobulk()
summarize_pseudobulk <- function(pb_data) {
  meta <- pb_data$metadata
  
  cat("=== Pseudobulk Summary ===\n\n")
  cat(sprintf("Total pseudobulk samples: %d\n", nrow(meta)))
  cat(sprintf("Total genes: %d\n\n", nrow(pb_data$counts)))
  
  cat("Samples per age:\n")
  print(table(meta$age))
  cat("\n")
  
  cat("Unique cell types:", length(unique(meta$cell_type)), "\n")
  cat("Unique tissues:", length(unique(meta$tissue)), "\n")
  cat("Unique mice:", length(unique(meta$sample_id)), "\n\n")
  
  cat("Cells per pseudobulk sample:\n")
  print(summary(meta$n_cells))
  cat("\n")
  
  # Cell type x age table
  cat("Cell types x Age (number of pseudobulk samples):\n")
  print(table(meta$cell_type, meta$age))
}


# ------------------------------------------------------------------------------
# DESEQ2 WRAPPER FUNCTIONS
# ------------------------------------------------------------------------------

#' Run DESeq2 on pseudobulk data for a specific cell type
#'
#' @param pb_data Output from create_pseudobulk()
#' @param cell_type Cell type to analyze
#' @param tissue Tissue to analyze (NULL to pool all tissues)
#' @param design_formula Formula for DESeq2 design (default: ~ age_factor)
#' @param min_samples Minimum samples required per age group
#' @param min_counts Minimum total counts per gene to include
#'
#' @return DESeqDataSet object (already run through DESeq())
run_deseq2_aging <- function(pb_data,
                             cell_type,
                             tissue = NULL,
                             design_formula = ~ age_factor,
                             min_samples = 2,
                             min_counts = 10) {
  
  meta <- pb_data$metadata
  counts <- pb_data$counts
  
  
  
  # Filter to cell type (handle NAs)
  idx <- !is.na(meta$cell_type) & meta$cell_type == cell_type
  if (!is.null(tissue)) {
    idx <- idx & !is.na(meta$tissue) & meta$tissue == tissue
  }
  
  if (sum(idx) == 0) {
    stop(sprintf("No samples found for cell_type='%s'%s",
                 cell_type,
                 ifelse(!is.null(tissue), sprintf(" and tissue='%s'", tissue), "")))
  }
  
  meta_sub <- meta[idx, ]
  counts_sub <- counts[, idx, drop = FALSE]
  
  # Check minimum samples per age
  age_counts <- table(meta_sub$age_factor)
  if (any(age_counts < min_samples)) {
    warning(sprintf("Some age groups have < %d samples: %s",
                    min_samples,
                    paste(names(age_counts)[age_counts < min_samples], collapse = ", ")))
  }
  
  # Drop unused factor levels
  meta_sub$age_factor <- droplevels(meta_sub$age_factor)
  
  # Filter low-count genes
  keep_genes <- rowSums(counts_sub) >= min_counts
  counts_sub <- counts_sub[keep_genes, ]
  message(sprintf("Keeping %d genes with >= %d total counts", sum(keep_genes), min_counts))
  
  # Create DESeqDataSet
  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData = meta_sub,
    design = design_formula
  )
  
  # Run DESeq2
  message(sprintf("Running DESeq2 for %s%s (%d samples, %d genes)...",
                  cell_type,
                  ifelse(!is.null(tissue), paste0(" in ", tissue), ""),
                  ncol(dds), nrow(dds)))
  
  dds <- DESeq(dds)
  
  return(dds)
}


#' Extract results for aging comparisons
#'
#' @param dds DESeqDataSet from run_deseq2_aging()
#' @param contrast Either a contrast vector or NULL for LRT-style results
#' @param alpha FDR threshold
#' @param lfc_threshold Log2 fold change threshold for significance
#'
#' @return DataFrame with results, sorted by adjusted p-value
get_aging_results <- function(dds,
                              contrast = NULL,
                              alpha = 0.05,
                              lfc_threshold = 0) {
  
  if (is.null(contrast)) {
    # Get all available contrasts
    res_names <- resultsNames(dds)
    age_contrasts <- res_names[grepl("age_factor", res_names)]
    
    if (length(age_contrasts) == 0) {
      stop("No age_factor contrasts found in DESeq2 results")
    }
    
    message("Available contrasts: ", paste(age_contrasts, collapse = ", "))
    message("Using: ", age_contrasts[length(age_contrasts)])  # Use last (oldest vs youngest typically)
    
    res <- results(dds, 
                   name = age_contrasts[length(age_contrasts)],
                   alpha = alpha,
                   lfcThreshold = lfc_threshold)
  } else {
    res <- results(dds, 
                   contrast = contrast,
                   alpha = alpha,
                   lfcThreshold = lfc_threshold)
  }
  
  # Add gene names and sort
  res$gene <- rownames(res)
  res <- res[order(res$padj, na.last = TRUE), ]
  
  # Summary
  message(sprintf("\nResults summary (alpha = %g):", alpha))
  message(sprintf("  Upregulated: %d", sum(res$padj < alpha & res$log2FoldChange > lfc_threshold, na.rm = TRUE)))
  message(sprintf("  Downregulated: %d", sum(res$padj < alpha & res$log2FoldChange < -lfc_threshold, na.rm = TRUE)))
  message(sprintf("  Total DE: %d", sum(res$padj < alpha, na.rm = TRUE)))
  
  return(res)
}


#' Run pairwise age comparisons
#'
#' Runs all pairwise comparisons between age groups
#'
#' @param dds DESeqDataSet from run_deseq2_aging()
#' @param alpha FDR threshold
#'
#' @return List of results DataFrames for each comparison
get_pairwise_age_results <- function(dds, alpha = 0.05) {
  
  ages <- levels(dds$age_factor)
  
  if (length(ages) < 2) {
    stop("Need at least 2 age groups for pairwise comparisons")
  }
  
  results_list <- list()
  
  for (i in 1:(length(ages) - 1)) {
    for (j in (i + 1):length(ages)) {
      comparison_name <- paste0(ages[j], "_vs_", ages[i])
      message(sprintf("\n=== %s ===", comparison_name))
      
      res <- results(dds,
                     contrast = c("age_factor", ages[j], ages[i]),
                     alpha = alpha)
      res$gene <- rownames(res)
      res <- res[order(res$padj, na.last = TRUE), ]
      
      # Summary
      n_up <- sum(res$padj < alpha & res$log2FoldChange > 0, na.rm = TRUE)
      n_down <- sum(res$padj < alpha & res$log2FoldChange < 0, na.rm = TRUE)
      message(sprintf("  Up in %s: %d | Down: %d | Total: %d",
                      ages[j], n_up, n_down, n_up + n_down))
      
      results_list[[comparison_name]] <- res
    }
  }
  
  return(results_list)
}


# ------------------------------------------------------------------------------
# BATCH ANALYSIS FUNCTIONS
# ------------------------------------------------------------------------------

#' Run aging analysis across all cell types
#'
#' @param pb_data Output from create_pseudobulk()
#' @param min_samples_per_age Minimum samples per age group to include cell type
#' @param tissues Character vector of tissues to analyze (NULL for all)
#' @param pool_tissues If TRUE, pool tissues; if FALSE, analyze separately
#' @param ... Additional arguments passed to run_deseq2_aging()
#'
#' @return List of DESeqDataSet objects, named by cell type (and tissue if not pooled)
run_aging_all_celltypes <- function(pb_data,
                                    min_samples_per_age = 2,
                                    tissues = NULL,
                                    pool_tissues = TRUE,
                                    ...) {
  
  meta <- pb_data$metadata
  
  # Filter to specified tissues
  if (!is.null(tissues)) {
    meta <- meta[meta$tissue %in% tissues, ]
    pb_data_filtered <- list(
      counts = pb_data$counts[, rownames(meta)],
      metadata = meta
    )
  } else {
    pb_data_filtered <- pb_data
  }
  
  cell_types <- unique(pb_data_filtered$metadata$cell_type)
  results_list <- list()
  
  for (ct in cell_types) {
    
    if (pool_tissues) {
      # Check sample counts per age
      ct_meta <- pb_data_filtered$metadata[pb_data_filtered$metadata$cell_type == ct, ]
      age_counts <- table(ct_meta$age_factor)
      
      if (all(age_counts >= min_samples_per_age)) {
        tryCatch({
          results_list[[ct]] <- run_deseq2_aging(pb_data_filtered, 
                                                 cell_type = ct,
                                                 tissue = NULL,
                                                 ...)
        }, error = function(e) {
          warning(sprintf("Failed for %s: %s", ct, e$message))
        })
      } else {
        message(sprintf("Skipping %s: insufficient samples per age", ct))
      }
      
    } else {
      # Analyze each tissue separately
      ct_tissues <- unique(pb_data_filtered$metadata$tissue[pb_data_filtered$metadata$cell_type == ct])
      
      for (tis in ct_tissues) {
        ct_tis_meta <- pb_data_filtered$metadata[
          pb_data_filtered$metadata$cell_type == ct & 
            pb_data_filtered$metadata$tissue == tis, 
        ]
        age_counts <- table(ct_tis_meta$age_factor)
        
        if (all(age_counts >= min_samples_per_age)) {
          result_name <- paste(ct, tis, sep = " | ")
          tryCatch({
            results_list[[result_name]] <- run_deseq2_aging(pb_data_filtered,
                                                            cell_type = ct,
                                                            tissue = tis,
                                                            ...)
          }, error = function(e) {
            warning(sprintf("Failed for %s: %s", result_name, e$message))
          })
        }
      }
    }
  }
  
  message(sprintf("\nSuccessfully analyzed %d cell type%s",
                  length(results_list),
                  ifelse(pool_tissues, "s", "/tissue combinations")))
  
  return(results_list)
}


#' Compile results from batch analysis
#'
#' @param dds_list Output from run_aging_all_celltypes()
#' @param comparison Which comparison to extract (e.g., "24_vs_3")
#' @param alpha FDR threshold
#' @param top_n Number of top genes to return per cell type
#'
#' @return Data frame with results across all cell types
compile_batch_results <- function(dds_list, 
                                  comparison = NULL, 
                                  alpha = 0.05,
                                  top_n = NULL) {
  
  all_results <- list()
  
  for (name in names(dds_list)) {
    dds <- dds_list[[name]]
    
    # Determine contrast
    if (is.null(comparison)) {
      res_names <- resultsNames(dds)
      age_contrasts <- res_names[grepl("age_factor", res_names)]
      use_name <- age_contrasts[length(age_contrasts)]
      res <- results(dds, name = use_name, alpha = alpha)
    } else {
      ages <- strsplit(comparison, "_vs_")[[1]]
      res <- results(dds, contrast = c("age_factor", ages[1], ages[2]), alpha = alpha)
    }
    
    res_df <- as.data.frame(res)
    res_df$gene <- rownames(res_df)
    res_df$cell_type <- name
    res_df <- res_df[order(res_df$padj), ]
    
    if (!is.null(top_n)) {
      res_df <- head(res_df, top_n)
    }
    
    all_results[[name]] <- res_df
  }
  
  combined <- do.call(rbind, all_results)
  rownames(combined) <- NULL
  
  return(combined)
}


#' Compile pairwise results from batch analysis
#'
#' Runs all pairwise age comparisons for each cell type in the batch
#'
#' @param dds_list Output from run_aging_all_celltypes()
#' @param alpha FDR threshold
#' @param top_n Number of top genes to return per cell type per comparison (NULL for all)
#'
#' @return List with two elements:
#'   - by_comparison: list of data frames, one per comparison (e.g., "18_vs_3")
#'   - by_celltype: list of lists, organized by cell type then comparison
compile_pairwise_batch_results <- function(dds_list, 
                                           alpha = 0.05,
                                           top_n = NULL) {
  
  if (length(dds_list) == 0) {
    stop("Empty dds_list provided")
  }
  
  # Get age levels from first dds to determine comparisons
  first_dds <- dds_list[[1]]
  ages <- levels(first_dds$age_factor)
  
  if (length(ages) < 2) {
    stop("Need at least 2 age groups for pairwise comparisons")
  }
  
  # Generate comparison names
  comparisons <- c()
  for (i in 1:(length(ages) - 1)) {
    for (j in (i + 1):length(ages)) {
      comparisons <- c(comparisons, paste0(ages[j], "_vs_", ages[i]))
    }
  }
  
  message(sprintf("Running %d comparisons across %d cell types...", 
                  length(comparisons), length(dds_list)))
  
  # Initialize storage
  by_comparison <- setNames(vector("list", length(comparisons)), comparisons)
  by_celltype <- setNames(vector("list", length(dds_list)), names(dds_list))
  
  for (ct_name in names(dds_list)) {
    dds <- dds_list[[ct_name]]
    by_celltype[[ct_name]] <- list()
    
    for (comp in comparisons) {
      ages_comp <- strsplit(comp, "_vs_")[[1]]
      
      tryCatch({
        res <- results(dds,
                       contrast = c("age_factor", ages_comp[1], ages_comp[2]),
                       alpha = alpha)
        
        res_df <- as.data.frame(res)
        res_df$gene <- rownames(res_df)
        res_df$cell_type <- ct_name
        res_df$comparison <- comp
        res_df <- res_df[order(res_df$padj), ]
        
        if (!is.null(top_n)) {
          res_df <- head(res_df, top_n)
        }
        
        # Store by comparison
        by_comparison[[comp]] <- rbind(by_comparison[[comp]], res_df)
        
        # Store by cell type
        by_celltype[[ct_name]][[comp]] <- res_df
        
      }, error = function(e) {
        warning(sprintf("Failed for %s, %s: %s", ct_name, comp, e$message))
      })
    }
  }
  
  # Clean up row names
  for (comp in comparisons) {
    if (!is.null(by_comparison[[comp]])) {
      rownames(by_comparison[[comp]]) <- NULL
    }
  }
  
  # Print summary
  message("\n=== Summary ===")
  for (comp in comparisons) {
    if (!is.null(by_comparison[[comp]])) {
      n_sig <- sum(by_comparison[[comp]]$padj < alpha, na.rm = TRUE)
      message(sprintf("%s: %d significant genes (across all cell types)", comp, n_sig))
    }
  }
  
  return(list(
    by_comparison = by_comparison,
    by_celltype = by_celltype
  ))
}


#' Look up specific genes across all pairwise batch results
#'
#' Prints and returns results for specified genes across all cell types and comparisons
#'
#' @param pairwise_batch Output from compile_pairwise_batch_results()
#' @param genes Character vector of gene names to look up
#' @param alpha FDR threshold for marking significance
#' @param print_output If TRUE, prints formatted output to console
#'
#' @return Data frame with all results for the specified genes
lookup_genes_pairwise <- function(pairwise_batch, 
                                  genes, 
                                  alpha = 0.05,
                                  print_output = TRUE) {
  
  all_results <- list()
  
  for (ct_name in names(pairwise_batch$by_celltype)) {
    for (comp in names(pairwise_batch$by_celltype[[ct_name]])) {
      res_df <- pairwise_batch$by_celltype[[ct_name]][[comp]]
      
      # Filter to genes of interest
      gene_hits <- res_df[res_df$gene %in% genes, ]
      
      if (nrow(gene_hits) > 0) {
        all_results[[paste(ct_name, comp, sep = "|")]] <- gene_hits
      }
    }
  }
  
  if (length(all_results) == 0) {
    message("No results found for specified genes")
    return(NULL)
  }
  
  combined <- do.call(rbind, all_results)
  rownames(combined) <- NULL
  
  # Reorder columns for readability
  combined <- combined[, c("gene", "cell_type", "comparison", 
                           "log2FoldChange", "pvalue", "padj", 
                           "baseMean", "lfcSE", "stat")]
  
  # Sort by gene, then cell type, then comparison
  combined <- combined[order(combined$gene, combined$cell_type, combined$comparison), ]
  
  if (print_output) {
    for (g in genes) {
      gene_data <- combined[combined$gene == g, ]
      
      if (nrow(gene_data) == 0) {
        cat(sprintf("\n=== %s: NOT FOUND ===\n", g))
        next
      }
      
      cat(sprintf("\n=== %s ===\n", g))
      cat(sprintf("Found in %d cell types\n\n", length(unique(gene_data$cell_type))))
      
      for (ct in unique(gene_data$cell_type)) {
        ct_data <- gene_data[gene_data$cell_type == ct, ]
        cat(sprintf("  %s:\n", ct))
        
        for (i in 1:nrow(ct_data)) {
          row <- ct_data[i, ]
          sig_marker <- ifelse(!is.na(row$padj) & row$padj < alpha, "*", " ")
          
          # Format direction
          if (is.na(row$log2FoldChange)) {
            direction <- "   NA"
          } else if (row$log2FoldChange > 0) {
            direction <- sprintf("  +%.2f", row$log2FoldChange)
          } else {
            direction <- sprintf("  %.2f", row$log2FoldChange)
          }
          
          # Format padj
          if (is.na(row$padj)) {
            padj_str <- "NA"
          } else if (row$padj < 0.001) {
            padj_str <- sprintf("%.2e", row$padj)
          } else {
            padj_str <- sprintf("%.4f", row$padj)
          }
          
          cat(sprintf("    %s %s  LFC=%s  padj=%s\n", 
                      sig_marker, row$comparison, direction, padj_str))
        }
        cat("\n")
      }
    }
    cat(sprintf("* = padj < %g\n", alpha))
  }
  
  return(invisible(combined))
}


#' Summarize a gene across cell types (wide format)
#'
#' Creates a summary table showing LFC and significance for each cell type × comparison
#'
#' @param pairwise_batch Output from compile_pairwise_batch_results()
#' @param gene Single gene name to summarize
#' @param alpha FDR threshold for significance markers
#'
#' @return Wide-format data frame with cell types as rows, comparisons as columns
summarize_gene_wide <- function(pairwise_batch, gene, alpha = 0.05) {
  
  results_list <- list()
  
  for (ct_name in names(pairwise_batch$by_celltype)) {
    row_data <- list(cell_type = ct_name)
    
    for (comp in names(pairwise_batch$by_celltype[[ct_name]])) {
      res_df <- pairwise_batch$by_celltype[[ct_name]][[comp]]
      gene_row <- res_df[res_df$gene == gene, ]
      
      if (nrow(gene_row) == 1) {
        lfc <- gene_row$log2FoldChange
        padj <- gene_row$padj
        
        if (is.na(lfc)) {
          row_data[[paste0(comp, "_lfc")]] <- NA
          row_data[[paste0(comp, "_sig")]] <- ""
        } else {
          row_data[[paste0(comp, "_lfc")]] <- round(lfc, 3)
          row_data[[paste0(comp, "_sig")]] <- ifelse(!is.na(padj) & padj < alpha, "*", "")
        }
      } else {
        row_data[[paste0(comp, "_lfc")]] <- NA
        row_data[[paste0(comp, "_sig")]] <- ""
      }
    }
    
    results_list[[ct_name]] <- as.data.frame(row_data)
  }
  
  combined <- do.call(rbind, results_list)
  rownames(combined) <- NULL
  
  # Sort by most significant (count of significant comparisons)
  sig_cols <- grep("_sig$", colnames(combined), value = TRUE)
  combined$n_sig <- rowSums(combined[, sig_cols] == "*", na.rm = TRUE)
  combined <- combined[order(-combined$n_sig), ]
  
  return(combined)
}


# ------------------------------------------------------------------------------
# PLOTTING FUNCTIONS
# ------------------------------------------------------------------------------

#' Plot gene expression across ages for a specific cell type
#'
#' Creates a bar + dot plot showing normalized expression across age groups
#'
#' @param dds_list Output from run_aging_all_celltypes()
#' @param gene Gene name to plot
#' @param cell_type Cell type to plot
#' @param colors Optional color vector for age groups (length 3)
#' @param title Optional custom title (default: "Gene in Cell Type")
#' @param show_stats If TRUE, adds significance brackets from pairwise comparisons
#' @param pairwise_batch Optional output from compile_pairwise_batch_results() for stats
#'
#' @return ggplot object
plot_gene_by_age <- function(dds_list,
                             gene,
                             cell_type,
                             colors = c("#8B1A1A", "#CD3333", "#EE6363"),
                             title = NULL,
                             show_stats = FALSE,
                             pairwise_batch = NULL) {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting")
  }
  library(ggplot2)
  
  # Check cell type exists
  
  if (!cell_type %in% names(dds_list)) {
    stop(sprintf("Cell type '%s' not found. Available: %s", 
                 cell_type, paste(head(names(dds_list), 10), collapse = ", ")))
  }
  
  dds <- dds_list[[cell_type]]
  
  # Get normalized counts
  norm_counts <- counts(dds, normalized = TRUE)
  
  # Check gene exists
  if (!gene %in% rownames(norm_counts)) {
    stop(sprintf("Gene '%s' not found in expression matrix", gene))
  }
  
  # Build data frame for plotting
  plot_df <- data.frame(
    expression = norm_counts[gene, ],
    age = dds$age_factor,
    sample = colnames(dds)
  )
  
  # Calculate summary statistics
  summary_df <- plot_df %>%
    group_by(age) %>%
    summarise(
      mean_expr = mean(expression),
      sd_expr = sd(expression),
      se_expr = sd(expression) / sqrt(n()),
      n = n(),
      .groups = "drop"
    )
  
  # Create base plot
  p <- ggplot() +
    # Bars for means
    geom_col(data = summary_df, 
             aes(x = age, y = mean_expr, fill = age),
             width = 0.7, 
             alpha = 0.9) +
    # Error bars (SEM)
    geom_errorbar(data = summary_df,
                  aes(x = age, 
                      ymin = mean_expr - se_expr, 
                      ymax = mean_expr + se_expr),
                  width = 0.2,
                  linewidth = 0.5) +
    # Individual points
    geom_jitter(data = plot_df,
                aes(x = age, y = expression),
                width = 0.15,
                size = 2.5,
                alpha = 0.7,
                shape = 16) +
    # Colors
    scale_fill_manual(values = colors) +
    # Labels
    labs(
      x = "Age",
      y = "Normalized Expression",
      title = ifelse(is.null(title), sprintf("%s in %s", gene, cell_type), title)
    ) +
    # Theme
    theme_classic(base_size = 14) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold")
    )
  
  # Add significance annotations if requested
  if (show_stats && !is.null(pairwise_batch)) {
    if (cell_type %in% names(pairwise_batch$by_celltype)) {
      ct_results <- pairwise_batch$by_celltype[[cell_type]]
      
      # Get max y for positioning brackets
      y_max <- max(plot_df$expression) * 1.1
      y_step <- max(plot_df$expression) * 0.12
      
      annotations <- list()
      bracket_idx <- 0
      
      comparisons_order <- c("18_vs_3", "24_vs_18", "24_vs_3")
      
      for (comp in comparisons_order) {
        if (comp %in% names(ct_results)) {
          res <- ct_results[[comp]]
          gene_row <- res[res$gene == gene, ]
          
          if (nrow(gene_row) == 1 && !is.na(gene_row$padj)) {
            padj <- gene_row$padj
            
            # Format p-value
            if (padj < 0.001) {
              label <- "***"
            } else if (padj < 0.01) {
              label <- "**"
            } else if (padj < 0.05) {
              label <- "*"
            } else {
              label <- "ns"
            }
            
            # Parse comparison for x positions
            ages_comp <- strsplit(comp, "_vs_")[[1]]
            x1 <- which(levels(plot_df$age) == ages_comp[2])
            x2 <- which(levels(plot_df$age) == ages_comp[1])
            
            y_pos <- y_max + (bracket_idx * y_step)
            bracket_idx <- bracket_idx + 1
            
            annotations[[comp]] <- list(x1 = x1, x2 = x2, y = y_pos, label = label)
          }
        }
      }
      
      # Add brackets
      for (ann in annotations) {
        p <- p + 
          annotate("segment", x = ann$x1, xend = ann$x2, 
                   y = ann$y, yend = ann$y, linewidth = 0.4) +
          annotate("segment", x = ann$x1, xend = ann$x1,
                   y = ann$y, yend = ann$y - y_step * 0.2, linewidth = 0.4) +
          annotate("segment", x = ann$x2, xend = ann$x2,
                   y = ann$y, yend = ann$y - y_step * 0.2, linewidth = 0.4) +
          annotate("text", x = (ann$x1 + ann$x2) / 2, y = ann$y + y_step * 0.15,
                   label = ann$label, size = 4)
      }
      
      # Expand y axis to fit brackets
      if (length(annotations) > 0) {
        p <- p + expand_limits(y = y_max + (bracket_idx * y_step))
      }
    }
  }
  
  return(p)
}


#' Plot multiple genes for a cell type in a grid
#'
#' @param dds_list Output from run_aging_all_celltypes()
#' @param genes Character vector of gene names
#' @param cell_type Cell type to plot
#' @param ncol Number of columns in grid
#' @param ... Additional arguments passed to plot_gene_by_age()
#'
#' @return Combined ggplot object
plot_genes_grid <- function(dds_list, genes, cell_type, ncol = 3, ...) {
  
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("patchwork is required for grid plots. Install with: install.packages('patchwork')")
  }
  library(patchwork)
  
  plots <- lapply(genes, function(g) {
    tryCatch({
      plot_gene_by_age(dds_list, gene = g, cell_type = cell_type, ...)
    }, error = function(e) {
      ggplot() + 
        annotate("text", x = 0.5, y = 0.5, label = sprintf("%s\n(not found)", g)) +
        theme_void()
    })
  })
  
  wrap_plots(plots, ncol = ncol)
}

#' Get list of cell types with sufficient data for analysis
#'
#' @param pb_data Output from create_pseudobulk()
#' @param min_samples_per_age Minimum samples per age group
#' @param tissue Optional tissue filter
#'
#' @return Character vector of cell types
get_analyzable_celltypes <- function(pb_data, 
                                     min_samples_per_age = 2,
                                     tissue = NULL) {
  
  meta <- pb_data$metadata
  
  if (!is.null(tissue)) {
    meta <- meta[meta$tissue == tissue, ]
  }
  
  # For each cell type, check if all age groups have sufficient samples
  cell_types <- unique(meta$cell_type)
  ages <- unique(meta$age_factor)
  
  analyzable <- sapply(cell_types, function(ct) {
    ct_meta <- meta[meta$cell_type == ct, ]
    age_counts <- table(factor(ct_meta$age_factor, levels = levels(meta$age_factor)))
    all(age_counts >= min_samples_per_age)
  })
  
  return(cell_types[analyzable])
}


#' Quick preview of top DE genes for a cell type
#'
#' @param pb_data Output from create_pseudobulk()
#' @param cell_type Cell type to analyze
#' @param tissue Tissue (NULL to pool)
#' @param n Number of top genes to show
#'
#' @return Data frame with top DE genes
quick_de_preview <- function(pb_data, cell_type, tissue = NULL, n = 20) {
  
  dds <- run_deseq2_aging(pb_data, cell_type = cell_type, tissue = tissue)
  res <- get_aging_results(dds)
  
  top_genes <- head(as.data.frame(res), n)
  top_genes <- top_genes[, c("gene", "baseMean", "log2FoldChange", "pvalue", "padj")]
  
  return(top_genes)
}



# ------------------------------------------------------------------------------
# EXAMPLE USAGE
# ------------------------------------------------------------------------------

# # Load data
sce <- readRDS("/home/eric/Projects/tabula_muris/full_data_umap/sce_global_all_ages_umap_clusters.rds")
# 
# # Create pseudobulk
pb_data <- create_pseudobulk(sce)
summarize_pseudobulk(pb_data)
# 
# # Check which cell types can be analyzed
analyzable <- get_analyzable_celltypes(pb_data, min_samples_per_age = 4)
print(analyzable)
# 
# # Run for a specific cell type

#dds_mac <- run_deseq2_aging(pb_data, cell_type = "macrophage")
dds_mac <- run_deseq2_aging(pb_data, cell_type = "microglial cell")
res_mac <- get_aging_results(dds_mac)

res_mac["Gm20703", ]


# # Get all pairwise comparisons
pairwise_res <- get_pairwise_age_results(dds_mac)

# 
# # Or run batch analysis
# all_dds <- run_aging_all_celltypes(pb_data, min_samples_per_age = 3)
# compiled <- compile_batch_results(all_dds, top_n = 10)


# Run batch analysis (this returns DESeqDataSet objects)
all_dds <- run_aging_all_celltypes(pb_data, min_samples_per_age = 3)

# Get all pairwise comparisons for all cell types
pairwise_batch <- compile_pairwise_batch_results(all_dds)

# "Gm20703","Zeb2os"



genes <- c("AI506816", "Gm33887", "Brip1os", "D430020J02Rik", 
           "D17H6S56E-5")

genes <- c("AI506816", "Gm33887", "Brip1os", 
           "D17H6S56E-5")
lookup_genes_pairwise(pairwise_batch, c("D430020J02Rik"), alpha = 0.1)

"D17H6S56E-5: enterocyte of epithelium of large intestine, endothelial cell,bladder urothelial cell"
"Brip1os: naive B cell,myeloid cell,hematopoietic stem cell,bladder cell,B cell
epithelial cell of large intestine,CD8+ aB T cell,bronchial smooth muscle cell,"
"Gm33887: NK cell,B cell"
"AI506816: neuron,enterocyte of epithelium of large intestine,bulge keratinocyte,atrial myocyte"
"D430020J02Rik: macrophage,fibroblast of lung,endothelial cell of coronary artery,endothelial cell,bladder cell,B cell"

plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "B cell",
                ncol = 2,
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)

plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "hematopoietic stem cell",
                ncol = 2,
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)

plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "CD8+ aB T cell",
                ncol = 2,
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)
plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "myeloid cell",
                ncol = 2,
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)
plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "naive B cell",
                ncol = 2,
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)

plot_genes_grid(all_dds, 
                genes = genes, 
                cell_type = "endothelial cell",
                show_stats = TRUE,
                pairwise_batch = pairwise_batch)

