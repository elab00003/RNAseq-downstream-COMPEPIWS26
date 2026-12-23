suppressPackageStartupMessages({
  library(dplyr)
  library(ComplexHeatmap)
})

## ---------------------------------------------------------------------------
## Config
## ---------------------------------------------------------------------------

degs_file         <- "/vol/COMPEPIWS/groups/rnaseq2/results/downstream/DEGs_complete.bed"
promoter_dmr_file <- "/vol/COMPEPIWS/groups/shared/WGBS/wgbs2/differential/differential_methylation_data/diffMethTable_region_cmp1_promoters.csv"
genebody_dmr_file <- "/vol/COMPEPIWS/groups/shared/WGBS/wgbs2/differential/differential_methylation_data/diffMethTable_region_cmp1_genes.csv"

out_dir <- "."

## Set TRUE to restrict heatmaps to significant DEGs only (FDR/logFC
## cutoffs below), as one of the variants explored in the original session.
filter_sig_degs <- FALSE
fdr_cutoff      <- 0.01
logfc_cutoff    <- 2

n_clusters <- 4   # row_km for the clustered heatmap in each pair

dmr_group1_label <- "Kidney"
dmr_group2_label <- "Liver"

deg_colnames <- c("Chromosome", "Start", "End", "gene_ID",
                  "negLog10FDR", "logFC", "meanCPMKidney", "meanCPMLiver",
                  "EnsemblID")

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

# Pick the first column name (from a set of plausible candidates) that
# actually exists in `df`; stop with a clear message otherwise.
resolve_col <- function(df, candidates, field_label, file_path) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) {
    stop(
      "Could not find a column for '", field_label, "' in:\n  ", file_path,
      "\nTried: ", paste(candidates, collapse = ", "),
      "\nColumns present: ", paste(colnames(df), collapse = ", "),
      "\n-> add the correct column name to the candidates list in load_dmr_region()."
    )
  }
  hit[1]
}

# Load one diffMethTable_region_cmp1_*.csv file and standardize the columns
# we need down to: symbol, meth_g1, meth_g2, fdr, diff.
load_dmr_region <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  
  symbol_col <- resolve_col(d, c("symbol", "Symbol", "gene_symbol", "external_gene_name"),
                            "gene symbol", path)
  # RnBeads sometimes names the group columns "g1"/"g2", and sometimes uses
  # the actual group label (e.g. "mean.mean.kidney"/"mean.mean.liver") -
  # try both, driven by dmr_group1_label / dmr_group2_label from the config.
  g1_col     <- resolve_col(d, c("mean.mean.g1", "mean.g1", "meth.g1", "mean.diffmeth.g1",
                                 paste0("mean.mean.", tolower(dmr_group1_label)),
                                 paste0("mean.", tolower(dmr_group1_label)),
                                 paste0("mean.mean.", dmr_group1_label)),
                            "mean methylation, group 1", path)
  g2_col     <- resolve_col(d, c("mean.mean.g2", "mean.g2", "meth.g2", "mean.diffmeth.g2",
                                 paste0("mean.mean.", tolower(dmr_group2_label)),
                                 paste0("mean.", tolower(dmr_group2_label)),
                                 paste0("mean.mean.", dmr_group2_label)),
                            "mean methylation, group 2", path)
  fdr_col    <- resolve_col(d, c("comb.p.adj.fdr", "combinedRank.p.adj.fdr", "p.adj.fdr"),
                            "adjusted p-value / FDR", path)
  diff_col   <- resolve_col(d, c("mean.mean.diff", "mean.diff", "meth.diff"),
                            "methylation difference", path)
  
  out <- data.frame(
    symbol   = d[[symbol_col]],
    meth_g1  = d[[g1_col]],
    meth_g2  = d[[g2_col]],
    meth_fdr = d[[fdr_col]],
    meth_diff = d[[diff_col]],
    stringsAsFactors = FALSE
  )
  
  out <- out[!is.na(out$symbol) & out$symbol != "", ]
  out
}

# Join a region's DMR table to the DEGs, collapse to one row per gene, and
# build the aligned methylation / expression matrices used for the heatmaps.
build_gene_matrices <- function(dmr, degs, filter_sig = FALSE,
                                fdr_cutoff = 0.01, logfc_cutoff = 2) {
  joined <- merge(dmr, degs, by.x = "symbol", by.y = "gene_ID", all.x = TRUE)
  joined <- joined[!is.na(joined$meanCPMKidney) & !is.na(joined$meanCPMLiver), ]
  
  if (filter_sig) {
    joined <- joined[joined$FDR <= fdr_cutoff & abs(joined$logFC) >= logfc_cutoff, ]
  }
  
  per_gene <- joined %>%
    group_by(symbol) %>%
    summarise(
      meth_g1       = mean(meth_g1, na.rm = TRUE),
      meth_g2       = mean(meth_g2, na.rm = TRUE),
      meanCPMKidney = first(meanCPMKidney),
      meanCPMLiver  = first(meanCPMLiver)
    ) %>%
    as.data.frame()
  
  per_gene <- per_gene[order(per_gene$meanCPMLiver), ]
  
  meth_mat <- as.matrix(per_gene[, c("meth_g1", "meth_g2")])
  rownames(meth_mat) <- per_gene$symbol
  colnames(meth_mat) <- c(dmr_group1_label, dmr_group2_label)
  
  cpm_mat <- log2(as.matrix(per_gene[, c("meanCPMKidney", "meanCPMLiver")]) + 1)
  rownames(cpm_mat) <- per_gene$symbol
  colnames(cpm_mat) <- c("Kidney", "Liver")
  
  stopifnot(identical(rownames(meth_mat), rownames(cpm_mat)))
  
  list(meth = meth_mat, cpm = cpm_mat, per_gene = per_gene)
}

# Produce the two paired heatmaps for a region: one clustered on expression
# (methylation panel follows that row order), one clustered on methylation
# (expression panel follows that row order).
make_paired_heatmaps <- function(meth_mat, cpm_mat, region_label, out_dir, n_clusters) {
  
  ## 1. Clustered on expression
  ht_expr <- Heatmap(cpm_mat, name = "log2 CPM", row_km = n_clusters,
                     cluster_columns = FALSE, show_row_names = FALSE,
                     column_title = paste(region_label, "- Expression (clustered)"))
  ht_meth <- Heatmap(meth_mat, name = "methylation", cluster_rows = FALSE,
                     cluster_columns = FALSE, show_row_names = FALSE,
                     column_title = paste(region_label, "- Methylation"))
  
  pdf(file.path(out_dir, paste0(region_label, "_clustered_by_expression.pdf")),
      width = 7, height = 9)
  draw(ht_expr + ht_meth)
  dev.off()
  
  ## 2. Clustered on methylation
  ht_meth_cl <- Heatmap(meth_mat, name = "methylation", row_km = n_clusters,
                        cluster_columns = FALSE, show_row_names = FALSE,
                        column_title = paste(region_label, "- Methylation (clustered)"))
  ht_expr_fx <- Heatmap(cpm_mat, name = "log2 CPM", cluster_rows = FALSE,
                        cluster_columns = FALSE, show_row_names = FALSE,
                        column_title = paste(region_label, "- Expression"))
  
  pdf(file.path(out_dir, paste0(region_label, "_clustered_by_methylation.pdf")),
      width = 7, height = 9)
  draw(ht_meth_cl + ht_expr_fx)
  dev.off()
  
  invisible(NULL)
}

## ---------------------------------------------------------------------------
## Run: DEGs are shared across both regions, DMRs differ
## ---------------------------------------------------------------------------

degs <- read.table(degs_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(degs) <- deg_colnames
degs$FDR <- 10^(-degs$negLog10FDR)

regions <- list(
  list(label = "promoter", file = promoter_dmr_file),
  list(label = "genebody", file = genebody_dmr_file)
)

for (region in regions) {
  message("Processing region: ", region$label)
  
  dmr  <- load_dmr_region(region$file)
  mats <- build_gene_matrices(dmr, degs,
                              filter_sig = filter_sig_degs,
                              fdr_cutoff = fdr_cutoff,
                              logfc_cutoff = logfc_cutoff)
  
  message("  genes with matched methylation + expression data: ", nrow(mats$per_gene))
  
  make_paired_heatmaps(mats$meth, mats$cpm, region$label, out_dir, n_clusters)
}

message("Plots as PDFs written to: ", normalizePath(out_dir))