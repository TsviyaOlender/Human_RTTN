# Codon usage of up- and down-regulated genes compared with all genes.
#
# 1. read the DESeq2 results table
# 2. select the up and down genes of each contrast
# 3. extract their coding sequences
# 4. count codons
# 5. Fisher's exact test per codon, BH correction
# 6. 95% confidence interval of each log2FC, by bootstrapping genes
#
# One CSV is written per contrast: codon_usage_<contrast>.csv

library(Biostrings)

################################################################################
# Settings
################################################################################
# rot20
de_file   <- "results2_rot20/DEresults_reference_no40_rot20_21jan26.csv"
contrasts <- c("g20_80SvsTotal", "g20_LPvsTotal", "g20_HPvsTotal")

# Optional: drop genes that also pass in these contrasts.
# Example, genes changed only in 80S:
#   contrasts    <- "g10F_80SvsTotal"
#   exclude_pass <- c("g10F_LPvsTotal", "g10F_HPvsTotal")
exclude_pass <- character(0)

cds_file   <- "all_human_caninical_nuc_uniq.fasta"
output_dir <- "."

log2fc_cutoff <- 0.584   # about 1.5-fold
padj_cutoff   <- 0.05

n_boot    <- 2000    # bootstrap resamples per gene set
boot_seed <- 1       # fixed seed, so reruns give the same intervals

################################################################################
# Functions
################################################################################
# Genes that pass the DESeq2 filter in the given direction ("up" or "down")
select_genes <- function(de, contrast, direction, exclude_pass) {
  keep <- de[[paste0(contrast, ".pass")]] == "yes" &
    de[[paste0(contrast, ".Direction")]] == direction
  for (other in exclude_pass) {
    keep <- keep & de[[paste0(other, ".pass")]] == "no"
  }
  de$Gene[which(keep)]
}

# In-frame codon counts, one row per gene and one column per codon.
# Stop codons are set to 0; codons with ambiguous bases are not counted.
count_codons <- function(cds) {
  counts <- trinucleotideFrequency(cds, step = 3)
  counts[, c("TAA", "TAG", "TGA")] <- 0
  counts
}

# Fisher's exact test per codon: this codon vs all other codons, set vs all genes
fisher_per_codon <- function(set, all) {
  sapply(seq_along(set), function(i) {
    fisher.test(matrix(c(set[i], sum(set) - set[i],
                         all[i], sum(all) - all[i]), nrow = 2),
                conf.int = FALSE)$p.value
  })
}

# 95% percentile interval of the log2FC. Whole genes are resampled with
# replacement, so codons of the same gene stay together. The all-genes
# frequencies are kept fixed. Stop codons get NA.
bootstrap_ci <- function(gene_counts, all) {
  set.seed(boot_seed)
  n_genes <- nrow(gene_counts)
  # times each gene is drawn: one row per resample, one column per gene
  draws  <- t(rmultinom(n_boot, size = n_genes, prob = rep(1, n_genes)))
  counts <- draws %*% gene_counts
  log2fc <- log2(sweep(counts / rowSums(counts), 2, all / sum(all), "/"))
  # type = 1 also works if a rare codon is absent from some resamples (-Inf)
  ci <- apply(log2fc, 2, function(x) {
    if (anyNA(x)) c(NA, NA) else quantile(x, c(0.025, 0.975), type = 1)
  })
  data.frame(low = ci[1, ], high = ci[2, ])
}

# Statistics for one gene set; suffix is "up" or "down"
compare_usage <- function(gene_counts, all, suffix) {
  set    <- colSums(gene_counts)
  ci     <- bootstrap_ci(gene_counts, all)
  log2fc <- log2((set / sum(set)) / (all / sum(all)))
  pvalue <- fisher_per_codon(set, all)
  padj   <- p.adjust(pvalue, method = "BH")
  out <- data.frame(
    count       = set,
    fraction    = set / sum(set),
    log2FC      = log2fc,
    log2FC_CI_low  = ci$low,
    log2FC_CI_high = ci$high,
    pvalue      = pvalue,
    padj        = padj,
    significant = ifelse(abs(log2fc) > log2fc_cutoff & padj < padj_cutoff, 1, 0),
    direction   = ifelse(log2fc > 0, "enriched", "depleted")
  )
  names(out) <- paste0(names(out), "_", suffix)
  out
}

################################################################################
# Read the input
################################################################################
de <- read.csv(de_file)

needed <- c("Gene",
            paste0(contrasts, ".pass"), paste0(contrasts, ".Direction"),
            if (length(exclude_pass) > 0) paste0(exclude_pass, ".pass"))
missing_cols <- setdiff(needed, names(de))
if (length(missing_cols) > 0) {
  stop("Columns not found in ", de_file, ": ", paste(missing_cols, collapse = ", "))
}

cds <- readDNAStringSet(cds_file)
cds_symbol <- sub(".*\\|", "", names(cds))   # ">ENSG...|SYMBOL" -> "SYMBOL"

################################################################################
# Codon usage and statistics
################################################################################
all_counts <- colSums(count_codons(cds))

for (contrast in contrasts) {
  result <- data.frame(codon        = names(all_counts),
                       count_all    = all_counts,
                       fraction_all = all_counts / sum(all_counts))

  for (direction in c("up", "down")) {
    genes   <- select_genes(de, contrast, direction, exclude_pass)
    set_cds <- cds[cds_symbol %in% genes]
    message(contrast, " ", direction, ": ", length(genes), " genes, ",
            length(set_cds), " with a coding sequence")
    if (length(set_cds) == 0) {
      stop("No sequences for ", contrast, " ", direction)
    }

    result <- cbind(result,
                    compare_usage(count_codons(set_cds), all_counts, direction))
  }

  output_file <- file.path(output_dir, paste0("codon_usage_", contrast, ".csv"))
  write.csv(result, output_file, row.names = FALSE)
  message("Written: ", output_file)
}
