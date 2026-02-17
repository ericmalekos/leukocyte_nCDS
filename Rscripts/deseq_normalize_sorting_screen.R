library(DESeq2)
library(ggpubr)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(tidyr)
library(reshape2)

##################################################
##################################################
### 
###  Preparing counts for MAUDE
###
##################################################
##################################################

combine_and_normalize <- function(file_paths, substring, use_median_adjustment = FALSE) {
  df_list <- lapply(file_paths, function(file) {
    df <- read.csv(file, sep = "\t", row.names = 1)
    print(paste("Dimensions of", file, "before conversion:", dim(df)))
    
    for (col in colnames(df)) {
      df[[col]] <- as.numeric(as.character(df[[col]]))
    }
    
    print(paste("Dimensions of", file, "after conversion:", dim(df)))
    return(df)
  })
  
  # Combine dataframes
  if (length(df_list) > 1) {
    combined_df <- Reduce(`+`, df_list)
    print(paste("Dimensions of combined dataframe:", dim(combined_df)))
  } else {
    combined_df <- df_list[[1]]
    print(paste("Dimensions of single dataframe:", dim(combined_df)))
  }
  
  # Subset columns by substring
  subset_combined_df <- combined_df[, grep(substring, colnames(combined_df))]
  print(head(dim(subset_combined_df)))
  print(head(subset_combined_df))
  
  if (use_median_adjustment) {
    # Median adjustment normalization
    lib_medians <- apply(subset_combined_df, 2, median, na.rm = TRUE)
    overall_median <- median(lib_medians, na.rm = TRUE)
    norm_factors <- lib_medians / overall_median
    norm_counts <- sweep(subset_combined_df, 2, norm_factors, FUN = "/")
  } else {
    # DESeq2 normalization
    library(DESeq2)
    colData <- data.frame(condition = colnames(subset_combined_df))
    rownames(colData) <- colnames(subset_combined_df)
    dds <- DESeqDataSetFromMatrix(countData = subset_combined_df, colData = colData, design = ~1)
    dds <- estimateSizeFactors(dds)
    norm_counts <- counts(dds, normalized = TRUE)
  }
  
  norm_counts <- as.data.frame(norm_counts)
  norm_counts$guide <- rownames(norm_counts)
  colnames(norm_counts) <- tolower(colnames(norm_counts))
  print(head(norm_counts, 3))
  
  return(norm_counts)
}


counts_to_maude <- function(count_input, guide_lib, experiment) {
  # Merge guide library and count matrix
  counttable <- merge(guide_lib, count_input, by = "guide")
  print(head(counttable))
  
  # Identify non-targeting guides
  counttable$isNontargeting <- grepl("negative_control", counttable$name)
  print(head(counttable))
  
  # Melt the table
  counttable <- reshape2::melt(counttable, id.vars = c("isNontargeting", "guide", "symbol", "name"))
  print(head(counttable))
  
  # Extract bin identifiers
  counttable$Bin <- sub(".*_", "", counttable$variable)
  print(head(counttable))
  
  # Ensure numeric counts
  counttable$value <- floor(as.numeric(counttable$value))
  print(head(counttable))
  
  # Cast the table back into wide format
  binReadMat <- reshape2::dcast(counttable, guide + symbol + name + isNontargeting ~ Bin, value.var = "value")
  print(head(binReadMat))
  
  # Calculate background as mean of two columns
  binReadMat$background <- floor(rowMeans(binReadMat[, c("high", "low")], na.rm = TRUE))
  print(head(binReadMat))
  
  # Add experiment column at the end
  binReadMat$expt <- tolower(experiment)  # ensure lowercase for consistency
  print(head(binReadMat))
  
  return(binReadMat)
}



# Need to merge with Gene on sgRNA
# add isNonTargeting Column


#symbolToGeneName <- "./guidelib/lib8_trunc_cap_uniqseq_column3ToGeneName_v3.xref"
#geneNameDF <- read.csv(symbolToGeneName, sep = "\t", header=FALSE) ; names(geneNameDF) <- c("symbol","name")
#####################
# Want a df like this:
#
# guide symbol  name
# 50732493.23-P1P2 ENSMUSG00000022639               Dubr
# 50732382.23-P1P2 ENSMUSG00000022639               Dubr
# 96082692.23-P1P2 ENSMUSG00000022915 ENSMUSG00000022915
# 96082689.23-P1P2 ENSMUSG00000022915 ENSMUSG00000022915
#####################

##################################################
##################################################
### 
###  Preparing matrices for MAUDE
###
##################################################
##################################################


setwd("/home/eric/Projects/sORFs/FinalAnalysis/Screen/25_NS_07/BMDM_sORFs_CorrectlyLabeled/GFP/")

guideLib <- "../../../gRNA_library/combined_library_trim_first_nucleotide.tsv"
guideDF <- read.csv(guideLib, sep = "\t", header = FALSE, fill = TRUE)
guideDF <- guideDF[,1:3]  # only keep the first 3 columns
names(guideDF) <- c("guide", "sequence", "name")
guideDF <- guideDF[, !(colnames(guideDF) %in% "sequence")]
guideDF$symbol <- guideDF$name


experiments <-c("Clone9","Clone11","Clone24")

count_path = "../all_counts/all.count.txt"

for (exp in experiments) {
  outdir<-paste0(getwd(),"/MAUDE/",exp,"/Counts/")
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }
  print(exp)
  
  normalized <- combine_and_normalize(file_paths = list(count_path),
                                    substring = paste0("^",exp,"_GFP"))
  
  binreadmat <- counts_to_maude(count_input=normalized, guide_lib=guideDF, experiment=exp)
    
  write.table(binreadmat, file = paste0(outdir,"/deseq_normalized_reads.tsv"), quote = FALSE, 
              sep = "\t", row.names = FALSE)
  
}

# now run with median normalization

for (exp in experiments) {
  outdir<-paste0(getwd(),"/MAUDE/",exp,"/Counts/")
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }
  print(exp)
  
  normalized <- combine_and_normalize(file_paths = list(count_path),
                                      substring = paste0("^",exp,"_GFP"),
                                      use_median_adjustment = TRUE)
  
  binreadmat <- counts_to_maude(count_input=normalized, guide_lib=guideDF, experiment=exp)
  
  write.table(binreadmat, file = paste0(outdir,"/med_normalized_reads.tsv"), quote = FALSE, 
              sep = "\t", row.names = FALSE)
  
}



## binStats matrix, like this:
# Bin binStartQ binEndQ fraction  binStartZ    binEndZ expt
# 1  lo     0.001   0.200    0.199 -3.0902323 -0.8416212    A
# 2  hi     0.799   0.999    0.200  0.8380547  3.0902323    A
# 3  lo     0.001   0.200    0.199 -3.0902323 -0.8416212    B
# 4  hi     0.799   0.999    0.200  0.8380547  3.0902323    B

make_bin_stat_matrix <- function(binStartQ=c(0.001,0.799), binEndQ=c(0.20, 0.999), Bin = c('lo','hi')) {
  
  binStats <- data.frame(Bin,binStartQ,binEndQ)
  binStats$fraction = binStats$binEndQ - binStats$binStartQ
  binStats$binStartZ = qnorm(binStats$binStartQ)
  binStats$binEndZ = qnorm(binStats$binEndQ)
  
  return(binStats)
}

binStats <- make_bin_stat_matrix(binStartQ=c(0.001,0.799), binEndQ=c(0.20, 0.999), Bin = c('low','high'))

write.table(binStats, file = "./MAUDE/binStats.txt", quote = FALSE, 
            sep = "\t", row.names = FALSE) 

#binStats = rbind(binStats, binStats) #duplicate data
#binStats$expt = c(rep("A",2),rep("B",2)) 

