#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(tximport)
  library(DESeq2)
  library(readr)
  library(dplyr)
  library(stringr)
})

# ---------------------- CLI ----------------------
option_list <- list(
  make_option(c("--inputs"),       type="character", help="Top-level directory with Salmon sample subdirs (each containing quant.sf)", metavar="DIR"),
  make_option(c("--treat-suffix"), type="character", help='Treatment suffix (e.g. "_L" for LPS)', metavar="STR"),
  make_option(c("--ctrl-suffix"),  type="character", help='Control suffix (e.g. "_N" for no treatment)', metavar="STR"),
  make_option(c("--tx2gene"),      type="character", help="TSV with 2 columns: transcript_id<TAB>gene_id", metavar="FILE"),
  make_option(c("--bases"),        type="character", default=NULL,
              help="Optional comma-separated basenames to include (e.g. V14,V15,V16). Default: include all bases that have both suffixes.",
              metavar="LIST"),
  make_option(c("--outdir"),       type="character", default="DESeq2_results", help="Output directory [default: %default]")
)
opt <- parse_args(OptionParser(option_list=option_list))

required <- c("inputs","treat-suffix","ctrl-suffix","tx2gene")
missing <- required[!required %in% names(opt) | sapply(opt[required], is.null)]
if (length(missing) > 0) {
  cat("Missing required options:", paste(missing, collapse=", "), "\n")
  quit(status=2)
}

inputs      <- normalizePath(opt$inputs, mustWork = TRUE)
treat_suf   <- opt[["treat-suffix"]]
ctrl_suf    <- opt[["ctrl-suffix"]]
tx2gene_fp  <- normalizePath(opt$tx2gene, mustWork = TRUE)
outdir      <- opt$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

bases_filter <- NULL
if (!is.null(opt$bases)) {
  bases_filter <- strsplit(opt$bases, ",")[[1]] |> trimws()
  bases_filter <- bases_filter[bases_filter != ""]
}

cat("Inputs dir:    ", inputs, "\n",
    "Treat suffix:  ", treat_suf, "\n",
    "Ctrl suffix:   ", ctrl_suf, "\n",
    "tx2gene:       ", tx2gene_fp, "\n",
    "Bases filter:  ", if (is.null(bases_filter)) "(none)" else paste(bases_filter, collapse=", "), "\n",
    "Outdir:        ", outdir, "\n", sep="")

# ---------------------- Discover samples ----------------------
all_subdirs <- list.dirs(inputs, recursive = FALSE, full.names = FALSE)
has_quant <- file.exists(file.path(inputs, all_subdirs, "quant.sf"))
samples <- all_subdirs[has_quant]
if (length(samples) == 0L) stop("No sample subdirectories with quant.sf found under: ", inputs)

# Match suffixes
treat_samples <- samples[grepl(paste0("\\Q", treat_suf, "\\E$"), samples)]
ctrl_samples  <- samples[grepl(paste0("\\Q", ctrl_suf,  "\\E$"), samples)]

if (length(treat_samples) == 0L) stop("No treatment samples found with suffix: ", treat_suf)
if (length(ctrl_samples)  == 0L) stop("No control samples found with suffix: ", ctrl_suf)

# Helpers: base = strip suffix and optional _<repnum> (e.g. _1, _2)
strip_suffix <- function(x, suf) sub(paste0("\\Q", suf, "\\E$"), "", x)
strip_repnum <- function(x) sub("_[0-9]+$", "", x)
base_of <- function(sample, suf) strip_repnum(strip_suffix(sample, suf))

treat_bases <- vapply(treat_samples, base_of, character(1), suf=treat_suf)
ctrl_bases  <- vapply(ctrl_samples,  base_of, character(1), suf=ctrl_suf)

# Keep only bases that have both suffixes
common_bases <- intersect(unique(treat_bases), unique(ctrl_bases))

if (!is.null(bases_filter)) {
  common_bases <- intersect(common_bases, bases_filter)
}

if (length(common_bases) == 0L) {
  stop("No basenames have BOTH suffixes (and match --bases filter if provided).")
}

# Subset to common bases
treat_keep <- treat_bases %in% common_bases
ctrl_keep  <- ctrl_bases  %in% common_bases
treat_samples <- treat_samples[treat_keep]
ctrl_samples  <- ctrl_samples[ctrl_keep]

# Quick warnings if some requested bases missing
if (!is.null(bases_filter)) {
  missing_bases <- setdiff(bases_filter, common_bases)
  if (length(missing_bases) > 0) {
    warning("These basenames were requested but are missing one of the suffixes: ",
            paste(missing_bases, collapse=", "))
  }
}

# ---------------------- tximport + DESeq2 ----------------------
all_files <- setNames(file.path(inputs, c(treat_samples, ctrl_samples), "quant.sf"),
                      c(treat_samples, ctrl_samples))
stopifnot(all(file.exists(all_files)))

tx2gene <- read_tsv(tx2gene_fp, col_names = c("TXNAME","GENEID"), show_col_types = FALSE)

txi <- tximport(all_files, type="salmon", tx2gene=tx2gene,
                ignoreTxVersion=FALSE, countsFromAbundance="lengthScaledTPM")

cond <- factor(c(rep("treat", length(treat_samples)),
                 rep("control", length(ctrl_samples))),
               levels=c("control","treat"))
coldata <- data.frame(row.names = names(all_files), condition = cond)

dds <- DESeqDataSetFromTximport(txi=txi, colData=coldata, design=~ condition)
dds <- DESeq(dds, quiet=TRUE)

res <- results(dds, contrast=c("condition","treat","control"))
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

res_df <- res_df %>% arrange(is.na(padj), padj, pvalue)

out_fp <- file.path(outdir, paste0("DESeq2_", treat_suf, "_vs_", ctrl_suf, ".tsv"))
write_tsv(res_df, out_fp)

sig_n <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
summary_df <- data.frame(
  treat_suffix = treat_suf,
  ctrl_suffix = ctrl_suf,
  n_treat = length(treat_samples),
  n_ctrl  = length(ctrl_samples),
  n_sig_padj_lt_0_05 = sig_n,
  outfile = out_fp,
  stringsAsFactors = FALSE
)
write_tsv(summary_df, file.path(outdir, "SUMMARY.tsv"))

message(sprintf("[OK] %d treat (%s) vs %d ctrl (%s) -> %s (sig: %d @ padj<0.05)",
                length(treat_samples), treat_suf, length(ctrl_samples), ctrl_suf, out_fp, sig_n))
cat("Summary written to: ", file.path(outdir, "SUMMARY.tsv"), "\n", sep="")
