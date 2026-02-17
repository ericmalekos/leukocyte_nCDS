#!/usr/bin/env Rscript
# Volcano plot script with pathway highlighting (from TSV mapping),
# manual limits & clipping, ±LFC cut lines, and flexible labeling.
# Adds: --outdir (user-defined), default dpi=1200, and per-pathway counts of (sig & |LFC|>=cut).
# Now includes detailed gene lists per pathway in separate TSV files.

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(grid)  # unit()
})

# ---------- CLI ----------
opt_list <- list(
  make_option("--res_fp",          type="character", help="DESeq2 results TSV"),
  make_option("--path_label_tsv",  type="character", help="2-col TSV: <gmt_file><TAB><label>"),
  make_option("--alpha",           type="double",    default=0.05),
  make_option("--point_size",      type="double",   default=0.95),
  make_option("--highlight_genes", type="character", default=""),
  make_option("--lfc_cutoff",      type="double",    default=0.5),
  make_option("--top_n_padj",      type="integer",   default=15),
  make_option("--top_up",   type="integer", default=0,
              help="Number of top UP LFC genes to label [default %default]"),
  make_option("--top_down", type="integer", default=0,
              help="Number of top DOWN LFC genes to label [default %default]"),
  make_option("--plot_title",      type="character", default=""),
  make_option("--xlim_vals",       type="character", default="-2,2"),
  make_option("--ylim_vals",       type="character", default="0,5"),
  make_option("--outdir",          type="character", default="volcano_out"),
  make_option("--dpi",             type="integer",   default=1200)
)

opt <- parse_args(OptionParser(option_list = opt_list))

stopifnot(!is.null(opt$res_fp))
if (!file.exists(opt$res_fp)) stop("File not found: ", opt$res_fp)
if (!is.null(opt$path_label_tsv) && !file.exists(opt$path_label_tsv)) {
  stop("File not found: ", opt$path_label_tsv)
}

if (is.null(opt$top_up))   opt$top_up   <- 10L
if (is.null(opt$top_down)) opt$top_down <- 10L

top_up_n <- as.integer(opt$top_up)
top_dn_n <- as.integer(opt$top_down)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

parse_num_pair <- function(s) {
  v <- suppressWarnings(as.numeric(strsplit(s, ",", fixed=TRUE)[[1]]))
  if (length(v) != 2L || any(!is.finite(v))) stop("Bad numeric pair: ", s)
  v
}
xlim_vals <- parse_num_pair(opt$xlim_vals)
ylim_vals <- parse_num_pair(opt$ylim_vals)

alpha   <- opt$alpha
lfc_cutoff <- opt$lfc_cutoff
top_n_padj <- opt$top_n_padj
plot_title <- opt$plot_title
dpi <- opt$dpi
point_size <- opt$point_size

highlight_genes <- if (nzchar(opt$highlight_genes)) {
  trimws(strsplit(opt$highlight_genes, ",", fixed=TRUE)[[1]])
} else character(0)

# ---------- Helpers ----------
norm_fun <- toupper                       # case-insensitive matching
gm_pred  <- function(x) grepl("^Gm\\d+(\\.\\d+)?$", x, ignore.case=TRUE)

read_gmt_genes <- function(fp, norm_fun = identity) {
  ln <- readLines(fp, warn=FALSE)
  ln <- ln[nzchar(ln)]
  if (!length(ln)) return(character(0))
  genes <- unlist(lapply(ln, function(x) {
    tok <- strsplit(x, "\t", fixed=TRUE)[[1]]
    if (length(tok) < 3) character(0) else tok[-c(1,2)]  # drop set name + URL
  }), use.names = FALSE)
  unique(norm_fun(genes))
}

# ---------- Load DE table ----------
res <- read_tsv(opt$res_fp, show_col_types = FALSE)
req_cols <- c("gene","log2FoldChange","padj")
if (!all(req_cols %in% names(res))) stop("res_fp must contain columns: ", paste(req_cols, collapse=", "))

res <- res %>%
  mutate(
    gene_norm    = norm_fun(gene),
    neglog10padj = ifelse(is.na(padj), NA_real_, -log10(pmax(padj, 1e-300)))
  )
pts <- res %>% filter(is.finite(log2FoldChange), !is.na(neglog10padj))

# Flags
pts <- pts %>%
  mutate(
    in_band = abs(log2FoldChange) < lfc_cutoff,
    sig     = !is.na(padj) & padj < alpha
  )

# ---------- Read mapping TSV: <gmt_file><TAB><legend_label> ----------
# ---------- Read mapping TSV: <gmt_file><TAB><label><TAB><color> ----------
# Lines starting with '#' are ignored. 'color' can be hex (#RRGGBB) or any R color name.
if (!is.null(opt$path_label_tsv) && file.exists(opt$path_label_tsv)) {
  map <- readr::read_tsv(
    opt$path_label_tsv,
    col_names = FALSE,
    comment = "",
    trim_ws  = TRUE,
    show_col_types = FALSE
  )
  
  if (ncol(map) < 2L) stop("path_label_tsv must have at least 2 columns: <gmt_file><TAB><label>[<TAB><color>]")
  
  # Standardize columns & trim
  if (ncol(map) == 2L) map$X3 <- NA_character_  # allow missing color
  names(map)[1:3] <- c("gmt_file", "label", "color")
  map <- map |>
    dplyr::mutate(
      gmt_file = path.expand(trimws(as.character(gmt_file))),
      label    = trimws(as.character(label)),
      color    = trimws(as.character(color))
    ) |>
    dplyr::filter(nzchar(gmt_file), nzchar(label))
  
  # Validate files
  if (!all(file.exists(map$gmt_file))) {
    miss <- map$gmt_file[!file.exists(map$gmt_file)]
    stop("These GMT files do not exist:\n", paste(miss, collapse = "\n"))
  }
  
  # Validate colors if provided (allow NA / empty -> will fallback later)
  is_valid_colour <- function(x) {
    if (is.na(x) || !nzchar(x)) return(TRUE)
    tryCatch({ grDevices::col2rgb(x); TRUE }, error = function(e) FALSE)
  }
  bad <- which(!vapply(map$color, is_valid_colour, logical(1)))
  if (length(bad)) {
    stop("Invalid color(s) in path_label_tsv (row ", paste(bad, collapse = ", "),
         "). Use hex like #1f77b4 or a named color like 'firebrick'.")
  }
  
  
  # Build gene -> pathway label (row order sets priority for overlaps)
  gmt_by_file <- dplyr::bind_rows(lapply(seq_len(nrow(map)), function(i) {
    genes_i <- read_gmt_genes(map$gmt_file[i], norm_fun = norm_fun)
    if (!length(genes_i)) {
      return(dplyr::tibble(gene_norm = character(0), pathway = character(0), idx = integer(0)))
    }
    dplyr::tibble(gene_norm = genes_i, pathway = map$label[i], idx = i)
  })) |>
    dplyr::arrange(idx, gene_norm) |>
    dplyr::distinct(gene_norm, .keep_all = TRUE) |>
    dplyr::select(gene_norm, pathway)
  
  # Add pathway label to points
  pts <- pts |> dplyr::left_join(gmt_by_file, by = "gene_norm")
} else {
  # No pathway highlighting
  pts$pathway <- NA_character_
}


# ---------- Clip to borders ----------
xmin <- xlim_vals[1]; xmax <- xlim_vals[2]
ymin <- ylim_vals[1]; ymax <- ylim_vals[2]
pts <- pts %>%
  mutate(
    x_plot = pmin(pmax(log2FoldChange, xmin), xmax),
    y_plot = pmin(pmax(neglog10padj, ymin),  ymax)
  )

# ---------- Labels ----------
# top UP among significant & outside band (exclude Gm#####)
top_up <- pts %>%
  dplyr::filter(sig, !in_band, !gm_pred(gene)) %>%
  dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
  dplyr::slice_head(n = top_up_n) %>%
  dplyr::pull(gene)

top_dn <- pts %>%
  dplyr::filter(sig, !in_band, !gm_pred(gene)) %>%
  dplyr::arrange(log2FoldChange) %>%
  dplyr::slice_head(n = top_dn_n) %>%
  dplyr::pull(gene)

label_updown <- pts %>% filter(gene %in% unique(c(top_up, top_dn)))

label_updown <- pts %>% filter(gene %in% unique(c(top_up, top_dn)))

# user-specified labels (exclude Gm#####)
if (length(highlight_genes)) {
  label_high <- pts %>% filter(gene %in% highlight_genes, !gm_pred(gene))
} else {
  label_high <- pts[0,]
}

# top-N by smallest padj (significant & outside band; exclude Gm#####; avoid dupes)
label_top_padj <- pts %>%
  filter(sig, !in_band, !gm_pred(gene)) %>%
  arrange(padj) %>%
  slice_head(n = top_n_padj)

already_lab <- unique(c(label_updown$gene, label_high$gene))
label_top_padj <- label_top_padj %>% filter(!(gene %in% already_lab))

# nudge center for manual labels
dx <- 0.08 * diff(xlim_vals)

# Split highlight labels by side for directional nudging
label_high_right <- label_high %>% filter(x_plot >= 0)
label_high_left  <- label_high %>% filter(x_plot < 0)

# ---------- Colors / legend ----------
if (!is.null(opt$path_label_tsv) && file.exists(opt$path_label_tsv)) {
  # Labels that actually appear in the plotted data
  path_labels_present <- unique(pts$pathway[!is.na(pts$pathway)]) |> as.character()
  
  # One color per label from the TSV (keep first occurrence), then subset to present labels
  map_unique <- map |> dplyr::distinct(label, .keep_all = TRUE)
  
  # Named vector: label -> color (may contain NA/"")
  all_cols_named <- stats::setNames(map_unique$color, map_unique$label)
  
  # Final palette for the plot: only present labels, same order as in data
  path_cols <- all_cols_named[path_labels_present]
  
  # Fallback colors only for missing entries (keeps user-specified colors intact)
  need_fallback <- is.na(path_cols) | !nzchar(path_cols)
  if (any(need_fallback)) {
    path_cols[need_fallback] <- scales::hue_pal()(sum(need_fallback))
  }
  
  ## ---- Sanity checks: pathway ↔ color mapping ----
  paths_present <- unique(na.omit(pts$pathway)) |> as.character()
  cat("Pathways present (n=", length(paths_present), "): ",
      paste(head(paths_present, 10), collapse=" | "),
      if (length(paths_present) > 10) " ..." else "", "\n", sep="")
  
  # 1) Build a one-row-per-label table from your TSV
  map_unique <- map |>
    dplyr::mutate(
      label = trimws(as.character(label)),
      color = trimws(as.character(color))
    ) |>
    dplyr::distinct(label, .keep_all = TRUE) |>
    dplyr::select(label, color)
  
  # 2) Colors that will actually be used by the scale (named vector label -> color)
  if (!exists("path_cols")) {
    all_cols_named <- stats::setNames(map_unique$color, map_unique$label)
    path_cols <- all_cols_named[paths_present]
  }
  
  # 3) Validate colors are defined & valid for *every* present label
  is_valid_colour <- function(x) {
    if (is.na(x) || !nzchar(x)) return(FALSE)
    tryCatch({ grDevices::col2rgb(x); TRUE }, error = function(e) FALSE)
  }
  
  chk <- dplyr::tibble(label = paths_present) |>
    dplyr::left_join(map_unique, by = "label", multiple = "first", keep = FALSE) |>
    dplyr::mutate(
      color_in_tsv   = color,
      color_in_scale = unname(path_cols[match(label, names(path_cols))]),
      tsv_valid      = vapply(color_in_tsv,   is_valid_colour, logical(1)),
      scale_valid    = vapply(color_in_scale, is_valid_colour, logical(1))
    ) |>
    dplyr::select(label, color_in_tsv, tsv_valid, color_in_scale, scale_valid)
  
  print(chk, n = Inf)
  
  # 4) Warnings / stops for common problems
  missing_in_scale <- chk$label[is.na(chk$color_in_scale) | !chk$scale_valid]
  if (length(missing_in_scale)) {
    warning("Missing/invalid colors in scale for: ", paste(missing_in_scale, collapse = ", "))
  }
  
  mismatch <- chk$label[!is.na(chk$color_in_tsv) & chk$tsv_valid &
                          !is.na(chk$color_in_scale) & chk$scale_valid &
                          chk$color_in_tsv != chk$color_in_scale]
  if (length(mismatch)) {
    warning("TSV vs scale color mismatch for: ", paste(mismatch, collapse = ", "))
  }
  
  # 5) Optional: ensure the scale names align with the data
  if (!identical(names(path_cols), paths_present)) {
    message("Note: names(path_cols) != paths_present; scale will still map by name, ",
            "but you may prefer to reorder: path_cols <- path_cols[paths_present]")
  }
  
  # ---------- Per-pathway counts: genes passing BOTH cutoffs, split Up/Down ----------
  sig_outside <- pts %>% dplyr::filter(sig, !in_band, !is.na(pathway))
  
  dir_counts <- sig_outside %>%
    dplyr::mutate(direction = ifelse(log2FoldChange > 0, "Up", "Down")) %>%
    dplyr::count(pathway, direction, name = "n") %>%
    tidyr::pivot_wider(names_from = direction, values_from = n, values_fill = 0)
  
  # 1) Build the desired order (desc Up; tie-break by desc Down, then label)
  order_by_up <- dir_counts %>%
    dplyr::arrange(dplyr::desc(Up), dplyr::desc(Down), pathway) %>%
    dplyr::pull(pathway) %>%
    as.character()
  
  # 2) Keep only labels that actually appear in the scale (safety), then append leftovers
  order_by_up <- intersect(order_by_up, names(path_cols))
  leftovers   <- setdiff(names(path_cols), order_by_up)
  legend_order <- c(order_by_up, leftovers)
  
  # 3) Reorder the palette to match the legend order
  path_cols <- path_cols[legend_order]
  
  # 4) Build legend labels with arrows in the SAME order
  legend_labels_vec <- setNames(
    sapply(legend_order, function(lbl) {
      hit <- dir_counts[dir_counts$pathway == lbl, , drop = FALSE]
      up   <- if (nrow(hit)) hit$Up   else 0L
      down <- if (nrow(hit)) hit$Down else 0L
      sprintf("%s (\u2191%d \u2193%d)", lbl, up, down)
    }),
    legend_order
  )
  
  # Path counts for output
  path_counts <- sig_outside %>%
    dplyr::mutate(direction = ifelse(log2FoldChange > 0, "Up", "Down")) %>%
    dplyr::count(pathway, direction, name = "n_genes") %>%
    tidyr::pivot_wider(names_from = direction, values_from = n_genes, values_fill = 0) %>%
    dplyr::mutate(Total = Up + Down) %>%
    dplyr::arrange(dplyr::desc(Total), pathway)
  
  # Create detailed gene list per pathway (significant genes only)
  pathway_genes <- sig_outside %>%
    dplyr::mutate(direction = ifelse(log2FoldChange > 0, "Up", "Down")) %>%
    dplyr::select(pathway, gene, log2FoldChange, padj, direction) %>%
    dplyr::arrange(pathway, dplyr::desc(abs(log2FoldChange)))
  
} else {
  # No pathways - create empty objects
  path_cols <- character(0)
  legend_labels_vec <- character(0)
  path_counts <- dplyr::tibble(pathway = character(0), Up = integer(0), Down = integer(0), Total = integer(0))
  pathway_genes <- dplyr::tibble(pathway = character(0), gene = character(0), 
                                 log2FoldChange = numeric(0), padj = numeric(0), 
                                 direction = character(0))
}

# ---------- Plot ----------

# genes that pass BOTH cutoffs (padj < alpha AND |log2FC| >= lfc_cutoff)
n_up   <- sum(pts$sig & !pts$in_band & pts$log2FoldChange > 0, na.rm = TRUE)
n_down <- sum(pts$sig & !pts$in_band & pts$log2FoldChange < 0, na.rm = TRUE)

xr <- diff(xlim_vals); yr <- diff(ylim_vals)  # for small in-plot margins

p <- ggplot() +
  # background: non-pathway inside band OR not significant -> light grey (no legend)
  geom_point(
    data = subset(pts, in_band | !sig),   # <- include pathway genes too if not sig or in-band
    aes(x_plot, y_plot),
    colour = "grey80", size = 1.2, alpha = 0.6,
    inherit.aes = FALSE, show.legend = FALSE
  ) +
  # non-pathway that pass BOTH cutoffs (|LFC| >= lfc_cutoff AND padj < alpha) -> dark grey (no legend)
  geom_point(
    data = subset(pts, is.na(pathway) & !in_band & sig),
    aes(x_plot, y_plot),
    colour = "grey30", size = 1.2, alpha = 0.9,
    inherit.aes = FALSE, show.legend = FALSE
  ) +
  # foreground: pathway points outside the LFC band -> colored (legend shows ONLY these)
  geom_point(
    data = subset(pts, !is.na(pathway) & !in_band & sig),   # <- add & sig
    aes(x_plot, y_plot, colour = pathway),
    size = point_size, alpha = 0.95,
    inherit.aes = FALSE
  ) +
  # reference lines
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", linewidth = 0.4) +
  geom_hline(yintercept = -log10(alpha), linetype = "dotted", linewidth = 0.4) +
  # labels: up/down (grey)
  geom_text_repel(
    data = label_updown,
    aes(x_plot, y_plot, label = gene),
    direction = "both",
    color = "grey20", size = 1,
    box.padding = unit(0.3, "lines"), point.padding = unit(0.2, "lines"),
    max.overlaps = 200, min.segment.length = 0, segment.size = 0.2,
    seed = 42, inherit.aes = FALSE, show.legend = FALSE
  ) +
  # labels: top-N by smallest padj (black)
  geom_text_repel(
    data = label_top_padj,
    aes(x_plot, y_plot, label = gene),
    direction = "both",
    color = "black", size = 4,
    box.padding = unit(0.3, "lines"), point.padding = unit(0.2, "lines"),
    max.overlaps = 200, min.segment.length = 0, segment.size = 0.25,
    seed = 42, inherit.aes = FALSE, show.legend = FALSE
  ) +
  # labels: manual highlight - RIGHT side (nudged left toward center)
  # FIX: use y_plot instead of y_lab so segments connect to actual data points
  geom_text_repel(
    data = label_high_right,
    aes(x_plot, y_plot, label = gene),
    direction = "both", nudge_x = -dx, force = 100,
    color = "black", size = 1,
    box.padding = unit(0.35, "lines"), point.padding = unit(0.25, "lines"),
    max.overlaps = 200, min.segment.length = 0, segment.size = 0.3,
    seed = 42, inherit.aes = FALSE, show.legend = FALSE
  ) +
  # labels: manual highlight - LEFT side (nudged right toward center)
  # FIX: use y_plot instead of y_lab so segments connect to actual data points
  geom_text_repel(
    data = label_high_left,
    aes(x_plot, y_plot, label = gene),
    direction = "both", nudge_x = dx, force = 100,
    color = "black", size = 1,
    box.padding = unit(0.35, "lines"), point.padding = unit(0.25, "lines"),
    max.overlaps = 200, min.segment.length = 0, segment.size = 0.3,
    seed = 42, inherit.aes = FALSE, show.legend = FALSE
  ) +
  #top-right (UP)
  annotate("text",
           x = Inf, y = Inf,               # <-- corner
           label = paste0("n=", n_up),
           hjust = 1.02, vjust = 1.2,      # <-- tiny nudge inward
           size = 4) +
  # top-left (DOWN)
  annotate("text",
           x = -Inf, y = Inf,              # <-- corner
           label = paste0("n=", n_down),
           hjust = -0.02, vjust = 1.2,     # <-- tiny nudge inward
           size = 4) +
  # axes & legend  
  scale_x_continuous(limits = xlim_vals, expand = expansion(mult = c(0.10, 0.10))) +
  scale_y_continuous(limits = ylim_vals, expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = expression(log[2]*"(fold-change)"),
       y = expression(-log[10]*" (p adj.)"),
       color = NULL,
       title = if (nzchar(plot_title)) plot_title else "Volcano plot") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        legend.direction = "vertical")

# Add color scale only if pathways exist
if (length(path_cols) > 0) {
  p <- p + scale_color_manual(values = path_cols, breaks = names(path_cols), 
                              labels = legend_labels_vec,
                              guide = guide_legend(ncol = 1, byrow = TRUE, 
                                                   override.aes = list(size = 3)))
}

# ---------- Per-pathway counts: genes passing BOTH cutoffs ----------
if (nrow(path_counts) > 0) {
  message("Genes passing cutoffs (padj < ", alpha, ", |log2FC| >= ", lfc_cutoff, ") per pathway:")
  apply(path_counts, 1, function(r)
    message(sprintf("  %-30s : up=%d, down=%d (total=%d)",
                    r[["pathway"]], as.integer(r[["Up"]]), as.integer(r[["Down"]]), as.integer(r[["Total"]]))))
} else {
  message("No pathway-associated genes passed both cutoffs.")
}

# ---------- Save ----------
file_stem <- sub("\\.tsv$|\\.txt$|\\.csv$|\\.tsv\\.gz$|\\.txt\\.gz$|\\.csv\\.gz$", "", basename(opt$res_fp), ignore.case=TRUE)
out_png <- file.path(opt$outdir, paste0(file_stem, "_volcano.png"))
out_pdf <- file.path(opt$outdir, paste0(file_stem, "_volcano.pdf"))
out_counts <- file.path(opt$outdir, paste0(file_stem, "_pathway_counts.tsv"))
out_genes <- file.path(opt$outdir, paste0(file_stem, "_pathway_genes.tsv"))

ggsave(out_png, p, width = 5.5, height = 5.5, dpi = dpi)
ggsave(out_pdf, p, width = 5.5, height = 5.5, dpi = dpi)
write_tsv(path_counts, out_counts)
write_tsv(pathway_genes, out_genes)

message("Wrote:\n  ", normalizePath(out_png), "\n  ", normalizePath(out_pdf), 
        "\n  ", normalizePath(out_counts), "\n  ", normalizePath(out_genes))