
library(GenomicRanges)
library(dplyr)
library(ggplot2)

DATA_DIR    <- "/vol/COMPEPIWS/groups/shared"
RESULTS_DIR <- "/vol/COMPEPIWS/groups/rnaseq2/worlfolder/downstream/integration"
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)


read_seg <- function(path) {
  s <- read.table(path, header = FALSE, sep = "\t")
  colnames(s)[1:4] <- c("chr", "start", "end", "state")
  makeGRangesFromDataFrame(s, seqnames.field = "chr",
                           start.field = "start", end.field = "end",
                           keep.extra.columns = TRUE, starts.in.df.are.0based = TRUE)
}

read_peaks <- function(path) {
  p <- read.table(path, header = FALSE, sep = "\t")
  colnames(p)[1:3] <- c("chr", "start", "end")
  makeGRangesFromDataFrame(p[, 1:3], seqnames.field = "chr",
                           start.field = "start", end.field = "end",
                           starts.in.df.are.0based = TRUE)
}

# Load

dmr <- read.table(file.path(DATA_DIR, "WGBS/wgbs1/differential/diff_meth_table.csv"),
                  sep = ",", header = TRUE)
dmr_gr <- makeGRangesFromDataFrame(dmr,
                                   seqnames.field = "Chromosome",
                                   start.field = "Start", end.field = "End",
                                   keep.extra.columns = TRUE)

seg <- list(
  kidney = read_seg(file.path(DATA_DIR, "ChIP-seq/chipseq1/segmentation/kidney_15_segments.bed")),
  liver  = read_seg(file.path(DATA_DIR, "ChIP-seq/chipseq1/segmentation/liver_15_segments.bed"))
)

peaks <- list(
  kidney = read_peaks(file.path(DATA_DIR, "ATAC-seq/atacseq2/differential/diffPeaks_kidney.bed")),
  liver  = read_peaks(file.path(DATA_DIR, "ATAC-seq/atacseq2/differential/diffPeaks_liver.bed"))
)

# sanity checks 
cat("\n=== sanity checks ===\n")
cat("n DMRs:            ", length(dmr_gr), "\n")
cat("DMR chromosomes:   ", paste(seqlevelsInUse(dmr_gr), collapse = ", "), "\n")
cat("seg chromosomes:   ", paste(seqlevelsInUse(seg$kidney), collapse = ", "), "\n")
cat("median DMR width:  ", median(width(dmr_gr)), "bp\n")
for (t in names(seg))
  cat(sprintf("segmented span %-6s: %6.1f Mb\n", t, sum(width(reduce(seg[[t]])))/1e6))
for (t in names(peaks))
  cat(sprintf("diff peaks %-6s:     %6d\n", t, length(peaks[[t]])))


# Assign each DMR to exactly ONE state (largest overlap)
#    Prevents double counting when a DMR spans a state boundary.

assign_state <- function(dmr, seg_gr) {
  h  <- findOverlaps(dmr, seg_gr)                    # default: real overlap
  ov <- width(pintersect(dmr[queryHits(h)], seg_gr[subjectHits(h)]))
  data.frame(dmr   = queryHits(h),
             state = as.character(seg_gr$state[subjectHits(h)]),
             ov    = ov) %>%
    group_by(dmr) %>% slice_max(ov, n = 1, with_ties = FALSE) %>% ungroup()
}

best <- lapply(seg, function(s) assign_state(dmr_gr, s))

for (t in names(best))
  cat(sprintf("DMRs assigned a state (%s): %d / %d\n",
              t, nrow(best[[t]]), length(dmr_gr)))
# open / heterochromatin / closed

comp <- bind_rows(
  best$kidney %>% mutate(seg_used = "kidney segmentation"),
  best$liver  %>% mutate(seg_used = "liver segmentation")
  ) %>%
  mutate(class = sub("_.*", "", state),
         grp = case_when(class %in% c("Pr","Enh") ~ "Open (Pr/Enh)",
                         class == "Het"           ~ "Heterochromatin",
                         TRUE                     ~ "Closed (NS/Tx/Mix)"),
         grp = factor(grp, levels = c("Closed (NS/Tx/Mix)",
                                      "Heterochromatin",
                                      "Open (Pr/Enh)"))) %>%
  count(seg_used, grp) %>%
  group_by(seg_used) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()

cat("\n=== composition ===\n"); print(comp %>% mutate(pct = round(pct, 1)))
write.csv(comp, file.path(RESULTS_DIR, "dmr_composition.csv"), row.names = FALSE)

p1 <- ggplot(comp, aes(seg_used, pct, fill = grp)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = sprintf("%s\n%d (%.1f%%)", grp, n, pct)),
            position = position_stack(vjust = 0.5), size = 3.2, lineheight = 0.95) +
  scale_fill_manual(values = c("Open (Pr/Enh)"      = "#C44E52",
                               "Heterochromatin"    = "#8C8C00",
                               "Closed (NS/Tx/Mix)" = "#4C72B0")) +
  labs(x = NULL, y = "% of DMRs", fill = NULL,
       title = "DMR distribution across chromatin compartments",
       caption = sprintf("Same %d DMRs scored against each tissue's segmentation; chr18+19", length(dmr_gr))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        plot.caption = element_text(hjust = 0, size = 8, colour = "grey40"))

ggsave(file.path(RESULTS_DIR, "fig1_dmr_composition.png"), p1,
       width = 7, height = 5.5, dpi = 300)

#  DMR <-> differential ATAC peak overlap

res <- lapply(names(peaks), function(t) {
  h <- findOverlaps(dmr_gr, peaks[[t]])
  data.frame(tissue = t,
             direction = c("DMRs with a peak\n(of all DMRs)",
                           "Peaks in a DMR\n(of that tissue's peaks)"),
             n     = c(length(unique(queryHits(h))), length(unique(subjectHits(h)))),
             total = c(length(dmr_gr), length(peaks[[t]])))
}) %>% bind_rows() %>% mutate(pct = 100 * n / total)

# fold enrichment of DMRs in differentially accessible sequence
allpk    <- reduce(c(peaks$kidney, peaks$liver))
open     <- unique(queryHits(findOverlaps(dmr_gr, allpk)))
total_bp <- sum(width(reduce(seg$kidney)))
fold_atac <- (length(open)/length(dmr_gr)) / (sum(width(allpk))/total_bp)

cat("\n=== DMR vs ATAC ===\n"); print(res %>% mutate(pct = round(pct, 1)))
cat(sprintf("union: %d/%d DMRs (%.1f%%) in a differential peak; fold = %.1fx\n",
            length(open), length(dmr_gr), 100*length(open)/length(dmr_gr), fold_atac))
write.csv(res, file.path(RESULTS_DIR, "dmr_atac_overlap.csv"), row.names = FALSE)

p2 <- ggplot(res, aes(tissue, pct, fill = tissue)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%d / %d\n(%.1f%%)", n, total, pct)),
            vjust = -0.3, size = 3.2, lineheight = 0.95) +
  facet_wrap(~ direction, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  scale_fill_manual(values = c(kidney = "#4C72B0", liver = "#C44E52")) +
  labs(x = NULL, y = "% overlapping", fill = NULL,
       title = "DMRs and differential chromatin accessibility",
       caption = sprintf("chr18+19; n=%d DMRs; DMRs are %.1fx enriched in differentially accessible sequence",
                         length(dmr_gr), fold_atac)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold"),
        panel.grid.major.x = element_blank(),
        plot.caption = element_text(hjust = 0, size = 8, colour = "grey40"))

ggsave(file.path(RESULTS_DIR, "fig2_dmr_atac.png"), p2,
       width = 7.5, height = 4.8, dpi = 300)

cat("\nFigures written to", RESULTS_DIR, "\n")