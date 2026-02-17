#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

# ---------------------------
# Helpers
# ---------------------------

install_if_missing <- function(pkgs, bioc = FALSE) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
  if (length(missing) == 0) return(invisible(TRUE))
  
  message("Installing missing packages: ", paste(missing, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  if (bioc) {
    BiocManager::install(missing, ask = FALSE, update = FALSE)
  } else {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
  invisible(TRUE)
}

guess_col <- function(cols, preferred) {
  hit <- preferred[preferred %in% cols]
  if (length(hit) > 0) return(hit[[1]])
  NA_character_
}

collapse_terms <- function(df, top_n = 5) {
  if (is.null(df) || nrow(df) == 0) return(NA_character_)
  df <- df[order(df$p.adjust, df$pvalue), , drop = FALSE]
  df <- df[seq_len(min(top_n, nrow(df))), , drop = FALSE]
  paste0(df$Description, " (FDR=", signif(df$p.adjust, 3), "; k=", df$Count, ")", collapse = " | ")
}

# ---------------------------
# CLI
# ---------------------------

option_list <- list(
  make_option(c("-i", "--input"), type="character", help="Input DESeq2 TSV"),
  make_option(c("-o", "--out_prefix"), type="character", default="deseq_out",
              help="Output prefix OR a directory ending with / (default: %default)"),
  make_option(c("--padj_col"), type="character", default=NA,
              help="padj column name (default: auto-detect)"),
  make_option(c("--lfc_col"), type="character", default=NA,
              help="log2FC column name (default: auto-detect: log2FoldChange / L2FC / log2FC / logFC)"),
  make_option(c("--gene_col"), type="character", default=NA,
              help="gene symbol column name (default: auto-detect: gene / symbol / Gene / SYMBOL; else first column)"),
  make_option(c("--padj_cutoff"), type="double", default=0.05,
              help="padj cutoff for significance (default: %default)"),
  make_option(c("--lfc_cutoff"), type="double", default=1,
              help="abs(log2FC) cutoff for significance (default: %default)"),
  make_option(c("--min_sig_targets"), type="integer", default=10,
              help="Minimum # significant targets (TRRUST targets ∩ significant DE genes) to run enrichment (default: %default)"),
  make_option(c("--top_terms"), type="integer", default=5,
              help="Top enriched terms to report per TF per library (default: %default)"),
  make_option(c("--id_map_tsv"), type="character", default=NA,
              help="Optional TSV mapping: col1=gene (matches gene column), col2=Ensembl ID (may include .version), col3=MGI ID"),
  make_option(c("--tf_list_url"), type="character",
              default="https://raw.githubusercontent.com/gifford-lab/ReprogrammingRecovery/main/data/mouse_ensemble_tfs_from_lambertetal_isyes.unique.txt",
              help="Mouse TF Ensembl ID list URL (default: gifford-lab)"),
  make_option(c("--trrust_url"), type="character",
              default="https://www.grnpedia.org/trrust/data/trrust_rawdata.mouse.tsv",
              help="TRRUST mouse rawdata TSV URL (default: %default)"),
  make_option(c("--cache_dir"), type="character", default="tf_cache",
              help="Directory to cache downloaded resources (default: %default)"),
  make_option(c("--refresh_cache"), action="store_true", default=FALSE,
              help="Re-download cached resources")
)

opt <- parse_args(OptionParser(option_list = option_list))
stopifnot(!is.null(opt$input))

# If --out_prefix ends with / or \ treat it as a directory and add a default prefix.
if (grepl("[/\\\\]$", opt$out_prefix)) {
  opt$out_prefix <- file.path(opt$out_prefix, "deseq_out")
}
out_dir <- dirname(opt$out_prefix)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------
# Install deps (Bioconductor)
# ---------------------------

install_if_missing(c("optparse","data.table"))
install_if_missing(c("dplyr","stringr","tibble"), bioc = FALSE)
install_if_missing(c("AnnotationDbi","org.Mm.eg.db","clusterProfiler","ReactomePA"), bioc = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tibble)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(clusterProfiler)
  library(ReactomePA)
})

# ---------------------------
# Cached downloads
# ---------------------------

dir.create(opt$cache_dir, showWarnings = FALSE, recursive = TRUE)

cache_fetch_multi <- function(urls, dest, refresh = FALSE) {
  if (file.exists(dest) && !isTRUE(refresh)) {
    message("Using cached: ", dest)
    return(dest)
  }
  
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  
  last_err <- NULL
  for (u in urls) {
    message("Downloading: ", u, " -> ", dest)
    ok <- tryCatch({
      utils::download.file(u, dest, quiet = TRUE, mode = "wb")
      file.exists(dest) && file.info(dest)$size > 0
    }, warning = function(w) {
      file.exists(dest) && file.info(dest)$size > 0
    }, error = function(e) {
      last_err <<- e$message
      FALSE
    })
    
    if (ok) {
      message("Downloaded OK: ", dest, " (", file.info(dest)$size, " bytes)")
      return(dest)
    }
  }
  
  stop("Failed to download from all URLs. Last error: ", last_err)
}

tf_path <- cache_fetch_multi(
  urls    = c(opt$tf_list_url),
  dest    = file.path(opt$cache_dir, "mouse_TFs_ensembl.txt"),
  refresh = opt$refresh_cache
)

trrust_urls <- c(
  opt$trrust_url,
  sub("^https://", "http://", opt$trrust_url),
  "https://raw.githubusercontent.com/cmiciano/TFgraph/master/trrust_rawdata.mouse.tsv"
)

trrust_path <- cache_fetch_multi(
  urls    = trrust_urls,
  dest    = file.path(opt$cache_dir, "trrust_mouse_raw.tsv"),
  refresh = opt$refresh_cache
)

tf_ensembl <- readLines(tf_path, warn = FALSE)
tf_ensembl <- unique(stringr::str_trim(tf_ensembl))
tf_ensembl <- tf_ensembl[tf_ensembl != ""]
tf_ensembl_novers <- sub("\\..*$", "", tf_ensembl)

trrust <- data.table::fread(trrust_path, header = FALSE)
data.table::setnames(trrust, c("TF","Target","Regulation","PMID"))
trrust$TF <- as.character(trrust$TF)
trrust$Target <- as.character(trrust$Target)

# ---------------------------
# Read input
# ---------------------------

dt <- data.table::fread(opt$input)
cols <- names(dt)

gene_col <- opt$gene_col
if (is.na(gene_col) || !gene_col %in% cols) {
  gene_col <- guess_col(cols, c("gene","symbol","Gene","SYMBOL"))
  if (is.na(gene_col)) gene_col <- cols[[1]]
}

padj_col <- opt$padj_col
if (is.na(padj_col) || !padj_col %in% cols) {
  padj_col <- guess_col(cols, c("padj","padj.", "adj.P.Val", "FDR"))
}

lfc_col <- opt$lfc_col
if (is.na(lfc_col) || !lfc_col %in% cols) {
  lfc_col <- guess_col(cols, c("log2FoldChange","L2FC","log2FC","logFC"))
}

if (is.na(padj_col) || is.na(lfc_col)) {
  stop("Could not find padj or log2FC column. Provide --padj_col and/or --lfc_col.")
}

dt <- dt %>%
  mutate(
    gene_symbol = as.character(.data[[gene_col]]),
    padj_val    = suppressWarnings(as.numeric(.data[[padj_col]])),
    lfc_val     = suppressWarnings(as.numeric(.data[[lfc_col]]))
  )

# Drop NA padj or log2FC
dt_clean <- dt %>% filter(!is.na(padj_val), !is.na(lfc_val))

message("Rows read: ", nrow(dt), " | Rows after dropping NA padj/log2FC: ", nrow(dt_clean))

# ---------------------------
# Optional mapping file: gene -> Ensembl (+ MGI)
# ---------------------------

dt_clean <- dt_clean %>% mutate(ensembl_id = NA_character_, mgi_id = NA_character_)

if (!is.na(opt$id_map_tsv) && file.exists(opt$id_map_tsv)) {
  idmap <- data.table::fread(opt$id_map_tsv, header = FALSE)
  if (ncol(idmap) < 2) stop("--id_map_tsv must have >=2 columns: gene, ensembl_id (optional 3rd: MGI)")
  if (ncol(idmap) >= 3) {
    data.table::setnames(idmap, c("map_gene","map_ensembl","map_mgi"))
  } else {
    data.table::setnames(idmap, c("map_gene","map_ensembl"))
    idmap[, map_mgi := NA_character_]
  }
  
  # Keep first mapping per gene (deterministic)
  idmap <- idmap[!is.na(map_gene) & map_gene != ""]
  idmap <- idmap[order(map_gene)]
  idmap <- idmap[, .(map_ensembl = dplyr::first(map_ensembl),
                     map_mgi     = dplyr::first(map_mgi)),
                 by = map_gene]
  
  dt_clean <- dt_clean %>%
    left_join(as.data.frame(idmap), by = c("gene_symbol" = "map_gene")) %>%
    mutate(
      ensembl_id = map_ensembl,
      mgi_id     = map_mgi
    ) %>%
    select(-map_ensembl, -map_mgi)
}

# Strip Ensembl version for stable matching
dt_clean <- dt_clean %>%
  mutate(
    ensembl_id_novers = ifelse(is.na(ensembl_id), NA_character_, sub("\\..*$", "", ensembl_id))
  )

# ---------------------------
# Annotations from org.Mm.eg.db
#   Prefer ENSEMBL mapping if available; fall back to SYMBOL otherwise
# ---------------------------

# ENSEMBL-based annotation
ann_ens <- tibble(ENSEMBL = character(), ENTREZID = character(), GENENAME = character())
ens_keys <- unique(na.omit(dt_clean$ensembl_id_novers))
if (length(ens_keys) > 0) {
  ann_ens <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys    = ens_keys,
    keytype = "ENSEMBL",
    columns = c("ENSEMBL","ENTREZID","GENENAME")
  ) %>% as_tibble() %>%
    distinct(ENSEMBL, .keep_all = TRUE)
}

dt_anno <- dt_clean %>%
  left_join(ann_ens, by = c("ensembl_id_novers" = "ENSEMBL")) %>%
  rename(entrez_id = ENTREZID, gene_description = GENENAME)

# SYMBOL fallback for rows still missing entrez/description
need_fallback <- is.na(dt_anno$entrez_id) | is.na(dt_anno$gene_description)
if (any(need_fallback)) {
  sym_keys <- unique(na.omit(dt_anno$gene_symbol[need_fallback]))
  ann_sym <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys    = sym_keys,
    keytype = "SYMBOL",
    columns = c("SYMBOL","ENTREZID","GENENAME","ENSEMBL")
  ) %>% as_tibble()
  
  first_or_na <- function(x) if (length(x) == 0) NA_character_ else dplyr::first(x)
  
  ann_sym_collapsed <- ann_sym %>%
    group_by(SYMBOL) %>%
    summarise(
      sym_entrez = first_or_na(ENTREZID[!is.na(ENTREZID)]),
      sym_desc   = first_or_na(GENENAME[!is.na(GENENAME)]),
      sym_ens    = first_or_na(ENSEMBL[!is.na(ENSEMBL)]),
      .groups = "drop"
    )
  
  dt_anno <- dt_anno %>%
    left_join(ann_sym_collapsed, by = c("gene_symbol" = "SYMBOL")) %>%
    mutate(
      entrez_id         = dplyr::coalesce(entrez_id, sym_entrez),
      gene_description  = dplyr::coalesce(gene_description, sym_desc),
      ensembl_id_novers = dplyr::coalesce(ensembl_id_novers, sym_ens)
    ) %>%
    select(-sym_entrez, -sym_desc, -sym_ens)
}

# ---------------------------
# TF flag
# ---------------------------

dt_anno <- dt_anno %>%
  mutate(
    is_TF = !is.na(ensembl_id_novers) & ensembl_id_novers %in% tf_ensembl_novers
  )

# ---------------------------
# Write annotated all-genes table (no duplicate helper cols)
# ---------------------------

out_all <- paste0(opt$out_prefix, "_all_genes_annotated.tsv")
dt_anno_out <- dt_anno %>% select(-gene_symbol, -padj_val, -lfc_val)
data.table::fwrite(dt_anno_out, out_all, sep = "\t", quote = FALSE, na = "NA")
message("Wrote: ", out_all)

# ---------------------------
# Significance filter + write
# ---------------------------

dt_sig <- dt_anno %>%
  filter(padj_val < opt$padj_cutoff, abs(lfc_val) > opt$lfc_cutoff)

out_sig <- paste0(opt$out_prefix, "_significant_annotated.tsv")
dt_sig_out <- dt_sig %>% select(-gene_symbol, -padj_val, -lfc_val)
data.table::fwrite(dt_sig_out, out_sig, sep = "\t", quote = FALSE, na = "NA")
message("Significant genes: ", nrow(dt_sig), " | Wrote: ", out_sig)

sig_symbols <- unique(dt_sig$gene_symbol)

# ---------------------------
# Step 2: TF -> targets (TRRUST) -> enrichment on significant targets
# ---------------------------

dt_sig_tfs <- dt_sig %>% dplyr::filter(is_TF)
message("Significant TFs: ", nrow(dt_sig_tfs))
if (nrow(dt_sig_tfs) == 0) {
  message("No significant TFs found at thresholds; stopping after annotation.")
  quit(save = "no", status = 0)
}

# Map symbols -> Entrez (for enrichment)
all_symbols_for_map <- unique(c(sig_symbols, trrust$TF, trrust$Target))
map_entrez <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys    = all_symbols_for_map,
  keytype = "SYMBOL",
  columns = c("SYMBOL","ENTREZID")
) %>% as_tibble() %>%
  filter(!is.na(ENTREZID)) %>%
  distinct(SYMBOL, ENTREZID)

sym2entrez <- split(map_entrez$ENTREZID, map_entrez$SYMBOL)

get_entrez <- function(symbols) {
  ids <- unlist(sym2entrez[symbols], use.names = FALSE)
  unique(ids[!is.na(ids)])
}

get_sig_targets <- function(tf_symbol, trrust_tbl, sig_symbol_set) {
  targets <- unique(trrust_tbl$Target[trrust_tbl$TF == tf_symbol])
  intersect(targets, sig_symbol_set)
}

tf_results <- dt_sig_tfs %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  rowwise() %>%
  mutate(
    regulated_targets = {
      sig_targs <- get_sig_targets(gene_symbol, trrust, sig_symbols)
      if (length(sig_targs) == 0) NA_character_ else paste(sort(sig_targs), collapse = ",")
    },
    n_sig_targets = {
      sig_targs <- get_sig_targets(gene_symbol, trrust, sig_symbols)
      length(sig_targs)
    },
    sig_targets_entrez_n = {
      sig_targs <- get_sig_targets(gene_symbol, trrust, sig_symbols)
      length(get_entrez(sig_targs))
    },
    reactome_top = {
      sig_targs <- get_sig_targets(gene_symbol, trrust, sig_symbols)
      entrez <- get_entrez(sig_targs)
      if (length(entrez) < opt$min_sig_targets) NA_character_ else {
        enr <- tryCatch(
          ReactomePA::enrichPathway(entrez, organism = "mouse",
                                    pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
          error = function(e) NULL
        )
        if (is.null(enr)) NA_character_ else collapse_terms(as.data.frame(enr), top_n = opt$top_terms)
      }
    },
    go_bp_top = {
      sig_targs <- get_sig_targets(gene_symbol, trrust, sig_symbols)
      entrez <- get_entrez(sig_targs)
      if (length(entrez) < opt$min_sig_targets) NA_character_ else {
        enr <- tryCatch(
          clusterProfiler::enrichGO(entrez, OrgDb = org.Mm.eg.db, keyType = "ENTREZID",
                                    ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
          error = function(e) NULL
        )
        if (is.null(enr)) NA_character_ else collapse_terms(as.data.frame(enr), top_n = opt$top_terms)
      }
    }
  ) %>%
  ungroup()

out_tf <- paste0(opt$out_prefix, "_significant_TFs_with_targets_enrichment.tsv")
tf_results_out <- tf_results %>% select(-gene_symbol, -padj_val, -lfc_val)
data.table::fwrite(tf_results_out, out_tf, sep = "\t", quote = FALSE, na = "NA")
message("Wrote: ", out_tf)

message("Done.")
