# Setting directories

WORK_DIR <- "/vol/COMPEPIWS/groups/rnaseq2/workfolder"
RESULTS_DIR <- file.path(WORK_DIR, "results_downstream")
RSEM_DIR <- "/vol/COMPEPIWS/groups/rnaseq2/results/star_rsem"
setwd(WORK_DIR)

# loading libraries
library("edgeR")
library("tximport")
library("biomaRt")
library("ggplot2")
library("ComplexHeatmap")

# listing dataframe data
gene_files <- list.files(RSEM_DIR, pattern = "\\.genes\\.results$", full.names = TRUE)
gene_files

isoform_files <- list.files(RSEM_DIR, pattern = "\\.isoforms\\.results$", full.names = TRUE)
isoform_files

base_names <- sub("\\.genes\\.results$", "", basename(gene_files))
base_names

# create sample_sheet dataframe
sample_sheet <- data.frame(
  genes <- gene_files,
  isoforms <- isoform_files,
  sampleID <- base_names,
  stringsAsFactors = FALSE
)

sample_sheet
colnames(sample_sheet)

sampleID <- base_names
sampleID

timepoint <- strsplit(sample_sheet$sampleID, "_")
timepoint

sample_sheet$timepoint <- as.character(sapply(timepoint, '[', 2))
sample_sheet$timepoint

sample_sheet$replicate <- sapply(timepoint, '[', 3)
sample_sheet$replicate

sample_sheet$group <- sapply(timepoint, '[', 1)
sample_sheet$group

sample_sheet$group <- factor(sample_sheet$group)
sample_sheet

colnames(sample_sheet)

# convert vectors to characters
names(sample_sheet$genes) <- as.character(sample_sheet$genes)
names(sample_sheet$isoforms) <- as.character(sample_sheet$isoforms)
sample_sheet

genes <- sample_sheet$genes
genes

names(genes) <- sample_sheet$sampleID
names(genes)

# loading tx import
txi <- tximport(genes, type = "rsem", txIn = FALSE, txOut = FALSE)
head(txi)
names(txi)
txi$abundance
txi$counts
txi$countsFromAbundance
txi$length

design <- model.matrix(~ group, data = sample_sheet)
design

y <- DGEList(counts = txi$counts, group = sample_sheet$group)
nrow(y)

cpm_vals <- cpm(y)
cpm_vals

keep <- rowSums(cpm_vals > 0.5) >= 3
keep

n_before <- nrow(y)

y <- y[keep, , keep.lib.sizes = FALSE]

n_after  <- nrow(y)
n_before - n_after

# MDS Plot

pdf(file.path(RESULTS_DIR, "MDS_plot.pdf"))
mds <- plotMDS(y, col = as.integer(sample_sheet$group), pch = 16)
legend("topright", legend = levels(sample_sheet$group),
       col = 1:2, pch = 16)
dev.off()

mds$var.explained[1:2]              
round(mds$var.explained[1:2] * 100, 1)

y <- calcNormFactors(y)
y$samples
y

y <- estimateDisp(y, design)
fit <- glmQLFit(y,design)
qlf <- glmQLFTest(fit, coef=2)
topTags(qlf)

results <- topTags(qlf, n = Inf)$table
results$gene_ID <- rownames(results)
head(results)
dim(results)

# biomartConnection <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

mart <- useEnsembl(biomart = "genes",
                   dataset = "mmusculus_gene_ensembl",
                   mirror  = "useast")
geneAnnotation <- getBM(
  attributes = c("ensembl_gene_id", "external_gene_name", "description",
                 "chromosome_name", "start_position", "end_position"),
  mart = mart
)

# head(geneAnnotation)
# listAttributes(mart)
# head(geneAnnotation)
# head(names(results))

head(results)

merged <- merge(results, geneAnnotation,
                by.x = "gene_ID", by.y = "external_gene_name",
                all.x = TRUE)
merged

head(merged)
nrow(merged)
dim(merged)

# number of successfully annotated genes:
sum(!is.na(merged$ensembl_gene_id))

merged$FDR_safe <- merged$FDR
merged$FDR_safe[merged$FDR_safe == 0] <- 1e-10
merged$negLog10FDR <- -log10(merged$FDR_safe)


bg <- data.frame(
  chrom = paste0("chr", merged$chromosome_name),
  start = merged$start_position,
  end = merged$end_position,
  value = merged$negLog10FDR
)

# BED Graph
bg <- bg[!is.na(bg$start) & !is.na(bg$end), ]
head(bg)

write.table(bg, file.path(RESULTS_DIR, "DEGs_complete.bedGraph"),
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)


# CPM expression
cpm_out <- cpm(y)
colnames(cpm_out) <- sample_sheet$sampleID
head(cpm_out)
cpm_df <- data.frame(gene_ID = rownames(cpm_out), cpm_out, check.names = FALSE)
write.csv(cpm_df, file.path(RESULTS_DIR, "CPM_expression.csv"), row.names = FALSE)

cpm_matrix <- cpm(y)
kidney_cols <- sample_sheet$group == "kidney"
liver_cols <- sample_sheet$group == "liver"

meanCPM <- data.frame(
  gene_ID = rownames(cpm_matrix),
  meanCPMKidney = apply(cpm_matrix[, kidney_cols], 1, mean),
  meanCPMLiver = apply(cpm_matrix[, liver_cols], 1, mean)
)

# BED file for complete genes
final <- merge(merged, meanCPM, by = "gene_ID", all.x = TRUE)
bed <- data.frame(
  Chromosome    = paste0("chr", final$chromosome_name),
  Start         = final$start_position,
  End           = final$end_position,
  gene_ID       = final$gene_ID,
  negLog10FDR   = final$negLog10FDR,
  logFC         = final$logFC,
  meanCPMKidney = final$meanCPMKidney,
  meanCPMLiver  = final$meanCPMLiver,
  EnsembleID    = final$ensembl_gene_id
)
bed <- bed[!is.na(bed$Start) & !is.na(bed$End), ]

write.table(bed, file.path(RESULTS_DIR, "DEGs_complete.bed"),
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

# BED file for significantly expressed genes
bed_sig <- bed[bed$negLog10FDR >= -log10(0.01) & abs(bed$logFC) >= 2, ]
final_sig <- final[final$FDR <= 0.01 & abs(final$logFC) >= 2, ]
bed_sig <- data.frame(
  Chromosome    = paste0("chr", final_sig$chromosome_name),
  Start         = final_sig$start_position,
  End           = final_sig$end_position,
  gene_ID       = final_sig$gene_ID,
  negLog10FDR   = final_sig$negLog10FDR,
  logFC         = final_sig$logFC,
  meanCPMKidney = final_sig$meanCPMKidney,
  meanCPMLiver  = final_sig$meanCPMLiver,
  EnsembleID    = final_sig$ensembl_gene_id
)
nrow(bed_sig)
write.table(bed_sig, file.path(RESULTS_DIR, "DEGs_sig_01FDR_2FC.bed"),
sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

# Volcano plot
final$significant <- with(final, FDR <= 0.01 & abs(logFC) >= 2)
volcano <- ggplot(final, aes(x = logFC, y = negLog10FDR, color = significant)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed") +
  labs(x = "log2 fold change (liver vs kidney)",
       y = "-log10(FDR)", color = "Significant") +
  theme_bw()
ggsave(file.path(RESULTS_DIR, "volcano_plot.pdf"), volcano, width = 7, height = 6)

# Heatmap
library(pheatmap)
names(final)

sig_rows <- with(final, FDR <= 0.01 & abs(logFC) >= 2 & !is.na(meanCPMLiver))
mat <- as.matrix(final[sig_rows, c("meanCPMKidney", "meanCPMLiver")])
#rownames(mat) <- final$gene_ID[sig_rows]
mat_log <- log2(mat + 1)

pdf(file.path(RESULTS_DIR,"heatmap_sig_genes.pdf"), width = 5, height = 8)
pheatmap(mat_log,
         #show_rownames = FALSE,
         cluster_cols = FALSE,
         main = "Significant genes: mean CPM by tissue")
dev.off()

sig <- final[with(final, FDR <= 0.01 & abs(logFC) >= 2 & !is.na(gene_ID)), ]


liver_up  <- unique(sig$gene_ID[sig$logFC >= 2])
kidney_up <- unique(sig$gene_ID[sig$logFC <= -2])

length(liver_up); length(kidney_up)  

writeLines(liver_up,  file.path(RESULTS_DIR, "liver_up_genes.txt"))
writeLines(kidney_up, file.path(RESULTS_DIR, "kidney_up_genes.txt"))

cat(liver_up,  sep = "\n")
cat(kidney_up, sep = "\n")

# savehistory(file = "/vol/COMPEPIWS/groups/rnaseq2/results/downstream/downstream_rnaseq_script.R")
