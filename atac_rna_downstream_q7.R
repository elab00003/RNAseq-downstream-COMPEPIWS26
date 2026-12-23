WORK_DIR = "/vol/COMPEPIWS/groups/rnaseq2/workfolder"
setwd(WORK_DIR)
getwd()

RESULTS_DIR = "/vol/COMPEPIWS/groups/rnaseq2/results"
RESULTS_INT = file.path(WORK_DIR, "downstream/integration")

atac <- read.table(file.path(WORK_DIR, "diffTab_consensuspeaks_annotated_8969.tsv"), header=TRUE, sep="\t")
degs <- read.table(file.path(RESULTS_DIR, "downstream/DEGs_complete.bed"), header=FALSE, sep="\t")
colnames(degs) <- c("Chromosome","Start","End","gene_ID","negLog10FDR",
                    "logFC","meanCPMKidney","meanCPMLiver","EnsembleID")

idx <- match(atac$nearest_gene, degs$gene_ID)

combined <- data.frame(
  gene_name    = atac$nearest_gene,
  distance     = atac$distance_to_tss,
  logCPM_liver  = log10(degs$meanCPMLiver[idx]  + 1),
  logCPM_kidney = log10(degs$meanCPMKidney[idx] + 1),
  logFPKM_liver  = atac$meanLog10FpkmGrp2_liver,
  logFPKM_kidney = atac$meanLog10FpkmGrp1_kidney,
  logFC_expr = degs$logFC[idx],          # RNA logFC (kidney vs liver)
  logFC_acc  = atac$log2FoldChange        # ATAC logFC (kidney vs liver)
)

library(ggplot2)
p_liver <- ggplot(combined, aes(x = logFPKM_liver, y = logCPM_liver)) +
  geom_point(alpha = 0.4, color = "firebrick") +
  labs(x = "log accessibility FPKM (liver)", y = "log expression CPM (liver)",
       title = "Liver: accessibility vs expression") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "scatter_acc_expr_liver.pdf"), p_liver, create.dir = TRUE)

p_kidney <- ggplot(combined, aes(x = logFPKM_kidney, y = logCPM_kidney)) +
  geom_point(alpha = 0.4, color = "steelblue") +
  labs(x = "log accessibility FPKM (kidney)", y = "log expression CPM (kidney)",
       title = "Kidney: accessibility vs expression") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "scatter_acc_expr_kidney.pdf"), p_kidney)

cor(combined$logFPKM_liver,  combined$logCPM_liver,  use = "complete.obs")
cor(combined$logFPKM_kidney, combined$logCPM_kidney, use = "complete.obs")


promoter <- combined[abs(combined$distance) < 1000, ]
nrow(promoter)

cor(promoter$logFPKM_liver,  promoter$logCPM_liver,  use = "complete.obs")
cor(promoter$logFPKM_kidney, promoter$logCPM_kidney, use = "complete.obs")

plot <- ggplot(promoter, aes(x = logFPKM_liver, y = logCPM_liver)) +
  geom_point(alpha = 0.4, color = "firebrick") + theme_bw() +
  labs(title = "Liver promoters (<1kb): accessibility vs expression")
ggsave(file.path(RESULTS_INT, "promoter_liver_acc_expr.pdf"), plot, width = 7, height = 6)

plot_kidney <- ggplot(promoter, aes(x = logFPKM_kidney, y = logCPM_kidney)) +
  geom_point(alpha = 0.4, color = "steelblue") + theme_bw() +
  labs(title = "Kidney promoters (<1kb): accessibility vs expression")
ggsave(file.path(RESULTS_INT, "promoter_kidney_acc_expr.pdf"), plot_kidney, width = 7, height = 6)

# flag which quadrant / agreement each point is in
promoter$direction <- ifelse(promoter$logFC_acc > 0 & promoter$logFC_expr > 0, "Up in kidney",
                             ifelse(promoter$logFC_acc < 0 & promoter$logFC_expr < 0, "Up in liver",
                                    "Discordant"))

diff_cor <- ggplot(promoter, aes(x = logFC_acc, y = logFC_expr, color = direction)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("Up in kidney" = "steelblue",
                                "Up in liver"  = "firebrick",
                                "Discordant"   = "grey60")) +
  labs(x = "log2FC accessibility (kidney vs liver)",
       y = "log2FC expression (kidney vs liver)",
       color = "Direction",
       title = "Differential accessibility vs expression (promoters)") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "diff_acc_exp_promoters.pdf"), diff_cor, width = 7, height = 6)