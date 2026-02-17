#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse); library(fs); library(readr); library(dplyr); library(stringr)
  library(tximport); library(edgeR); library(limma); library(pheatmap); library(tibble)
})

# ---------- CLI ----------
opt_list <- list(
  make_option("--root", type="character", default=".",
              help="Root directory with one or more GSE* dataset folders"),
  make_option("--tx2gene", type="character",
              help="TSV with two columns: tx\tgene (must match Salmon index GENCODE)"),
  make_option("--genes_pro", type="character", default=NULL,
              help="One-per-line list of protein-coding gene IDs to plot"),
  make_option("--genes_lnc", type="character", default=NULL,
              help="One-per-line list of lncRNA gene IDs to plot"),
  make_option("--outdir", type="character", default="heatmaps_out",
              help="Output directory [default: %default]"),
  make_option("--batch_correction", type="logical", default=TRUE,
              help="Apply removeBatchEffect using dataset as batch [default: %default]"),
  make_option("--min_count", type="integer", default=10,
              help="Filter: keep genes with >= min_count in >= min_prop of samples"),
  make_option("--min_prop", type="double", default=0.2,
              help="Filter: proportion threshold [default: %default]"),
  make_option("--q_low", type="double", default=0.02,
              help="Lower quantile for color scale [default: %default]"),
  make_option("--q_high", type="double", default=0.98,
              help="Upper quantile for color scale [default: %default]"),
  make_option("--png_width", type="double", default=4,
              help="PNG width (inches)"),
  make_option("--png_height", type="double", default=5,
              help="PNG height (inches)"),
  make_option("--aggregate_reps", type="logical", default=FALSE,
              help="If TRUE, aggregate replicates per (dataset, base_condition)"),
  make_option("--rep_agg_fun", type="character", default="mean",
              help="Aggregation function for replicates: mean or median"),
  make_option("--min_reps_for_agg", type="integer", default=2,
              help="Minimum replicate count needed to aggregate")
)
opt <- parse_args(OptionParser(option_list = opt_list))
dir_create(opt$outdir)

# ---------- Helpers ----------
read_gene_list <- function(path) {
  x <- read_tsv(path, col_names = FALSE, show_col_types = FALSE)[[1]]
  unique(trimws(x))
}
infer_datasets <- function(root){
  dirs <- dir_ls(root, type = "directory", regexp = "(?i)(GSE\\d+|PRJN[ABD]?\\d+)")
  as.character(dirs)
}
discover_samples <- function(root){
  datasets <- infer_datasets(root)
  if (length(datasets) == 0) stop("No GSE* dataset directories found under: ", root)
  samples <- list()
  for (ds in datasets){
    ds_name <- path_file(ds)
    qsf <- dir_ls(ds, type="file", recurse=TRUE, regexp="quant\\.sf$")
    if (length(qsf) == 0) next
    sample_dirs <- unique(path_dir(qsf))
    for (sd in sample_dirs){
      nm <- path_file(sd)  # e.g., blood_neut_rep1
      samp_id <- paste(ds_name, nm, sep="__")
      samples[[length(samples)+1]] <- tibble(
        dataset = ds_name,
        sample_dir = nm,
        sample_id = samp_id,
        condition = nm,
        quant = file.path(sd, "quant.sf")
      )
    }
  }
  bind_rows(samples)
}
parse_replicates <- function(samples_df){
  re <- "^(.*)_rep(\\d+)$"
  has_rep <- str_detect(samples_df$condition, re)
  samples_df$base_condition <- ifelse(has_rep, str_match(samples_df$condition, re)[,2], samples_df$condition)
  rep_str <- ifelse(has_rep, str_match(samples_df$condition, re)[,3], NA_character_)
  samples_df$replicate <- suppressWarnings(as.integer(rep_str))
  samples_df %>%
    group_by(dataset, base_condition) %>%
    mutate(replicate_count = sum(!is.na(replicate))) %>%
    ungroup()
}
filter_by_min <- function(counts, min_count=10, min_prop=0.2){
  keep <- rowSums(counts >= min_count) >= ceiling(ncol(counts) * min_prop)
  counts[keep, , drop=FALSE]
}
aggregate_by_group <- function(mat, group, fun = c("mean","median")){
  fun <- match.arg(fun)
  group <- droplevels(as.factor(group))
  out <- sapply(levels(group), function(g){
    idx <- which(group == g)
    if (length(idx) == 1) {
      mat[, idx, drop=FALSE]
    } else {
      if (fun == "mean") rowMeans(mat[, idx, drop=FALSE], na.rm=TRUE)
      else apply(mat[, idx, drop=FALSE], 1, median, na.rm=TRUE)
    }
  })
  if (is.vector(out)) {
    out <- matrix(out, ncol=1)
    colnames(out) <- levels(group)[1]
    rownames(out) <- rownames(mat)
  }
  as.matrix(out)
}

# ---------- 1) Gather samples ----------
if (is.null(opt$genes_pro) && is.null(opt$genes_lnc)) {
  stop("Please provide at least one list: --genes_pro and/or --genes_lnc. Variance-based selection is disabled.")
}

message("Scanning datasets under: ", opt$root)
samples <- discover_samples(opt$root)
if (nrow(samples) == 0) stop("No samples with quant.sf found.")
samples <- parse_replicates(samples) %>%
  mutate(
    group_key = paste(dataset, base_condition, sep="::"),
    pretty_name = ifelse(is.na(replicate), sample_dir, paste0(base_condition, "_rep", replicate))
  )
message("Discovered ", nrow(samples), " samples across ", length(unique(samples$dataset)), " dataset(s).")
write_csv(samples, file.path(opt$outdir, "samples_discovered_with_reps.csv"))

# ---------- 2) tximport to gene-level ----------
if (is.null(opt$tx2gene)) stop("--tx2gene is required")
tx2gene <- read_tsv(opt$tx2gene, col_names=c("tx","gene"), show_col_types=FALSE)
files <- setNames(samples$quant, samples$sample_id)
txi <- tximport(files, type="salmon", tx2gene=tx2gene,
                countsFromAbundance="lengthScaledTPM")

counts <- txi$counts

# ---------- 3) Filtering / TMM / log2(CPM) ----------
counts_f <- filter_by_min(counts, opt$min_count, opt$min_prop)
y <- DGEList(counts = counts_f)
y <- calcNormFactors(y, method="TMM")
logCPM <- cpm(y, log=TRUE, prior.count=3)   # log2(CPM) with prior for stability
logCPM <- logCPM[, samples$sample_id, drop=FALSE]  # align columns

# ---------- 4) Optional batch removal (visualization only) ----------
logCPM_vis <- logCPM
if (isTRUE(opt$batch_correction) && length(unique(samples$dataset)) > 1){
  mm <- model.matrix(~ 0 + factor(samples$base_condition))
  logCPM_vis <- removeBatchEffect(
    logCPM,
    batch = factor(samples$dataset),
    design = mm
  )
  message("Applied removeBatchEffect (batch = dataset).")
} else {
  message("Batch correction skipped (single dataset or --batch_correction=FALSE).")
}

# ---------- 5) Optional replicate aggregation ----------
mat_for_plot <- logCPM_vis
colnames(mat_for_plot) <- samples$pretty_name
if (isTRUE(opt$aggregate_reps)) {
  group <- samples$group_key
  ok_to_agg <- with(samples, ave(replicate_count, group, FUN = function(x) unique(x) >= opt$min_reps_for_agg))
  group_use <- ifelse(ok_to_agg, group, paste0(group, "::", samples$pretty_name))
  mat_for_plot <- aggregate_by_group(mat_for_plot, group_use, fun = opt$rep_agg_fun)
  colnames(mat_for_plot) <- gsub("::", "__", colnames(mat_for_plot), fixed=TRUE)
  message("Replicate aggregation enabled.")
} else {
  message("Replicate aggregation disabled.")
}

# ---------- 6) Build gene set from provided lists (no variance, no auto-pick) ----------
pro_list <- if (!is.null(opt$genes_pro)) read_gene_list(opt$genes_pro) else character(0)
lnc_list <- if (!is.null(opt$genes_lnc)) read_gene_list(opt$genes_lnc) else character(0)

pro_present <- intersect(pro_list, rownames(mat_for_plot))
lnc_present <- intersect(lnc_list, rownames(mat_for_plot))

if (length(pro_present) + length(lnc_present) == 0) {
  stop("None of the provided genes are present in the expression matrix. Check IDs vs tximport gene IDs.")
}

# Preserve user order: protein first (in given order), then lncRNA (in given order)
genes_final <- unique(c(pro_present, lnc_present))

gene_set_df <- tibble(
  gene = genes_final,
  gene_set = case_when(
    gene %in% pro_present ~ "Protein coding genes",
    gene %in% lnc_present ~ "LncRNA genes",
    TRUE ~ "other"
  )
)

mat_plot <- mat_for_plot[genes_final, , drop=FALSE]

# ---------- 7) Color limits (shared across columns) ----------
lims <- as.numeric(quantile(as.vector(mat_plot), probs=c(opt$q_low, opt$q_high), na.rm=TRUE))
if (!is.finite(lims[1]) || !is.finite(lims[2]) || lims[1]==lims[2]) lims <- range(mat_plot, na.rm=TRUE)
message("Color scale limits: [", sprintf("%.2f", lims[1]), ", ", sprintf("%.2f", lims[2]), "]")

# --- Group rows by gene_set (protein first, then lncRNA), add a gap ---
order_idx <- order(factor(gene_set_df$gene_set,
                          levels = c("Protein coding genes","LncRNA genes","other")))
genes_grouped <- gene_set_df$gene[order_idx]
mat_plot <- mat_plot[genes_grouped, , drop = FALSE]
gene_set_df <- gene_set_df[order_idx, , drop = FALSE]

gaps_row <- {
  grp <- gene_set_df$gene_set
  which(head(grp, -1) != tail(grp, -1))
}

# --- Build annotations (unchanged) ---
if (isTRUE(opt$aggregate_reps)) {
  parts <- stringr::str_split_fixed(colnames(mat_plot), "__", 2)
  ann_col <- data.frame(dataset = parts[,1], base_condition = parts[,2],
                        row.names = colnames(mat_plot))
} else {
  ann_col <- data.frame(
    dataset = samples$dataset,
    base_condition = samples$base_condition,
    replicate = samples$replicate,
    row.names = samples$pretty_name
  )
  ann_col <- ann_col[colnames(mat_plot), , drop = FALSE]
}
ann_row <- gene_set_df %>% tibble::column_to_rownames("gene")

# --- Order columns by base_condition (then dataset, then replicate), NO vertical gaps ---

if (isTRUE(opt$aggregate_reps)) {
  # Columns look like: dataset__base_condition
  parts <- stringr::str_split_fixed(colnames(mat_plot), "__", 2)
  col_df <- data.frame(
    dataset = parts[,1],
    base_condition = parts[,2],
    colname = colnames(mat_plot),
    stringsAsFactors = FALSE
  )
  ord <- with(col_df, order(base_condition, dataset))
  mat_plot <- mat_plot[, ord, drop = FALSE]
  col_df <- col_df[ord, , drop = FALSE]
  
  # Rebuild annotation to match new order (no gaps_col)
  ann_col <- data.frame(
    dataset = col_df$dataset,
    base_condition = col_df$base_condition,
    row.names = col_df$colname
  )
  
} else {
  # Individual samples
  col_df <- data.frame(
    colname        = colnames(mat_plot),
    dataset        = samples$dataset[match(colnames(mat_plot), samples$pretty_name)],
    base_condition = samples$base_condition[match(colnames(mat_plot), samples$pretty_name)],
    replicate      = samples$replicate[match(colnames(mat_plot), samples$pretty_name)],
    stringsAsFactors = FALSE
  )
  rep_ord <- ifelse(is.na(col_df$replicate), Inf, col_df$replicate)
  ord <- order(col_df$base_condition, col_df$dataset, rep_ord, na.last = TRUE)
  
  mat_plot <- mat_plot[, ord, drop = FALSE]
  col_df <- col_df[ord, , drop = FALSE]
  
  ann_col <- data.frame(
    dataset = col_df$dataset,
    base_condition = col_df$base_condition,
    replicate = ifelse(is.infinite(rep_ord[ord]), NA, rep_ord[ord]),
    row.names = col_df$colname
  )
}


# --- A helper to render with any device and add legend title ---
pal <- colorRampPalette(c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"))(256)

# ----- Build clean display labels for columns -----
if (isTRUE(opt$aggregate_reps)) {
  # Columns are aggregated (dataset__base) OR singleton (dataset__base__base_rep1)
  parts <- stringr::str_split_fixed(colnames(mat_plot), "__", 3)
  # parts[,2] is always base_condition (for both aggregated and singleton forms)
  labels_col <- parts[,2]
} else {
  # Individual samples: use parsed metadata to get base_condition
  labels_col <- samples$base_condition[match(colnames(mat_plot), samples$pretty_name)]
  # Fallback just in case
  labels_col[is.na(labels_col)] <- colnames(mat_plot)[is.na(labels_col)]
}


# --- Build clean labels from current column names (handles aggregated & singleton) ---
# aggregated cols: dataset__base
# singleton cols (when aggregating): dataset__base__base_rep1
cn <- colnames(mat_plot)

# pull the 'base' part (2nd token) regardless of having 2 or 3 tokens
parts3 <- stringr::str_split_fixed(cn, "__", 3)
base_clean <- parts3[,2]

# ensure annotation_col exists and matches current columns
stopifnot(identical(rownames(ann_col), cn))

# replace base_condition in annotation with the cleaned version
ann_col$base_condition <- base_clean

# (optional) rename legend title for that annotation field
colnames(ann_col)[colnames(ann_col) == "base_condition"] <- "condition"


# --- set your desired fixed cell size (in millimeters) ---
cell_w_mm <- 12      # width of each heatmap cell
cell_h_mm <- 12      # height of each heatmap cell

# small paddings for row names, annotations, legend (tweak as needed)
pad_left_mm   <- 30   # space for rownames
pad_right_mm  <- 25   # space for colorbar / legend
pad_top_mm    <- 15   # space for column labels / top annotation
pad_bottom_mm <- 15

# compute figure size in inches from matrix dims + paddings
n_cols <- ncol(mat_plot)
n_rows <- nrow(mat_plot)

fig_w_in <- (n_cols * cell_w_mm + pad_left_mm + pad_right_mm) / 25.4
fig_h_in <- (n_rows * cell_h_mm + pad_top_mm + pad_bottom_mm) / 50.8

# your palette
pal <- colorRampPalette(c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"))(256)

# ---- a helper that saves PNG/PDF/SVG with fixed cell sizes ----
render_pheatmap_fixedcells <- function(dev_open, dev_close, file_path) {
  dev_open(file_path, width = fig_w_in, height = fig_h_in)  # vector devices ignore res/units
  pheatmap::pheatmap(
    mat_plot,
    cluster_rows = FALSE, cluster_cols = FALSE,
    border_color = NA,
    scale = "none",
    show_rownames = TRUE,
    show_colnames = TRUE,
    labels_col = labels_col,
    annotation_col = ann_col,
    annotation_row = ann_row,
    gaps_row = gaps_row,
    color = pal,
    breaks = seq(lims[1], lims[2], length.out = length(pal) + 1),
    legend = TRUE,
    # >>> FIXED CELL SIZE HERE <<<
    cellwidth  = cell_w_mm,
    cellheight = cell_h_mm
  )
  # colorbar title
  #grid::grid.text("log2(CPM)", x = 0.98, y = 0.9, rot = 90, gp = grid::gpar(cex = 0.9))
  dev_close()
  message("Wrote: ", file_path, sprintf("  (%.2f x %.2f in, %d cols × %d rows)", fig_w_in, fig_h_in, n_cols, n_rows))
}

# --- write PNG, PDF, SVG ---
out_base <- file.path(opt$outdir, "RNAseq_heatmap")

render_pheatmap_fixedcells(
  function(fp, width, height) grDevices::png(fp, width = width, height = height, units = "in", res = 200),
  grDevices::dev.off,
  paste0(out_base, ".png")
)

render_pheatmap_fixedcells(
  function(fp, width, height) grDevices::pdf(fp, width = width, height = height),
  grDevices::dev.off,
  paste0(out_base, ".pdf")
)

# (needs svglite)
render_pheatmap_fixedcells(
  function(fp, width, height) svglite::svglite(fp, width = width, height = height),
  grDevices::dev.off,
  paste0(out_base, ".svg")
)
