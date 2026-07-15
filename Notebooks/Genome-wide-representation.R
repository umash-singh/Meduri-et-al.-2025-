# ==========================================
# LIBRARIES
# ==========================================
library(karyoploteR)
library(rtracklayer)
library(GenomicRanges)
library(GenomicFeatures)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

# ==========================================
# GLOBAL FONT SETTING
# ==========================================
FONT <- "DejaVu Sans Mono"
par(family = FONT, xpd = NA)

# ==========================================
# DATA IMPORT
# ==========================================
normal_file <- "../NN.bw"
nc_file     <- "../NC.bw"
cancer_file <- "../CC.bw"
cn_file     <- "../CN.bw"
cage_file   <- "../cage-peaks.bw"

normal_gr <- import(normal_file)
nc_gr     <- import(nc_file)
cancer_gr <- import(cancer_file)
cn_gr     <- import(cn_file)
cage_gr   <- import(cage_file)

normal_gr$log_score <- log10(normal_gr$score + 1)
nc_gr$log_score     <- log10(nc_gr$score + 1)
cancer_gr$log_score <- log10(cancer_gr$score + 1)
cn_gr$log_score     <- log10(cn_gr$score + 1)
cage_gr$log_score   <- log10(cage_gr$score + 1)

genes_gr <- genes(TxDb.Hsapiens.UCSC.hg38.knownGene)

# ==========================================
# EXPORT: OPEN PNG DEVICE
# 18 x 8.27 in @ 600 DPI
# ==========================================
png("genome_wide_TSS_comparison_A4_600dpi.png",
    width = 18, height = 9, units = "in", res = 600,
    family = FONT, bg = "white")

# ==========================================
# LAYOUT PARAMETERS — margins widened to prevent label cutoff
# ==========================================
pp <- getDefaultPlotParams(plot.type = 4)
pp$data1height <- 700
pp$ideogramheight <- 0
pp$leftmargin <- 0.11
pp$rightmargin <- 0.03
pp$topmargin <- 50
pp$bottommargin <- 50

# ==========================================
# INITIALIZE PLOT
# ==========================================
kp <- plotKaryotype(genome = "hg38",
                    plot.type = 4,
                    ideogram.plotter = NULL,
                    labels.plotter = NULL,
                    plot.params = pp)

# Chromosome labels WITH "chr" prefix (e.g. "chr1", "chr2", ..., "chrX", "chrY")
custom_labels <- kp$chromosomes
names(custom_labels) <- kp$chromosomes
kpAddChromosomeNames(kp, chr.names = custom_labels, cex = 0.7, family = FONT, srt=90)

# ==========================================
# TRACK 1: NN
# ==========================================
kpDataBackground(kp, r0 = 0.00, r1 = 0.15, color = "#F7F7F7")

nn_max_log <- max(normal_gr$log_score, na.rm = TRUE)

kpArea(kp, data = normal_gr, y = normal_gr$log_score,
       ymin = 0, ymax = nn_max_log,
       r0 = 0.00, r1 = 0.15,
       col = "#deebf7", border = "#08306b", lwd = 1)

kpAxis(kp, ymin = 0, ymax = nn_max_log, r0 = 0.00, r1 = 0.15,
       numticks = 3, cex = 0.45, family = FONT)

kpAddLabels(kp, labels = paste0("N•N\n[0-", round(nn_max_log, 1), "]"),
            r0 = 0.00, r1 = 0.15,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# TRACK 2: NC
# ==========================================
kpDataBackground(kp, r0 = 0.17, r1 = 0.32, color = "#F7F7F7")

nc_max_log <- max(nc_gr$log_score, na.rm = TRUE)

kpArea(kp, data = nc_gr, y = nc_gr$log_score,
       ymin = 0, ymax = nc_max_log,
       r0 = 0.17, r1 = 0.32,
       col = "#fee0d2", border = "#08306b", lwd = 1)

kpAxis(kp, ymin = 0, ymax = nc_max_log, r0 = 0.17, r1 = 0.32,
       numticks = 3, cex = 0.45, family = FONT)

kpAddLabels(kp, labels = paste0("N•C\n[0-", round(nc_max_log, 1), "]"),
            r0 = 0.17, r1 = 0.32,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# TRACK 3: CC
# ==========================================
kpDataBackground(kp, r0 = 0.34, r1 = 0.49, color = "#F7F7F7")

cc_max_log <- max(cancer_gr$log_score, na.rm = TRUE)

kpArea(kp, data = cancer_gr, y = cancer_gr$log_score,
       ymin = 0, ymax = cc_max_log,
       r0 = 0.34, r1 = 0.49,
       col = "#fee0d2", border = "#67000d", lwd = 1)

kpAxis(kp, ymin = 0, ymax = cc_max_log, r0 = 0.34, r1 = 0.49,
       numticks = 3, cex = 0.45, family = FONT)

kpAddLabels(kp, labels = paste0("C•C\n[0-", round(cc_max_log, 1), "]"),
            r0 = 0.34, r1 = 0.49,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# TRACK 4: CN
# ==========================================
kpDataBackground(kp, r0 = 0.51, r1 = 0.66, color = "#F7F7F7")

cn_max_log <- max(cn_gr$log_score, na.rm = TRUE)

kpArea(kp, data = cn_gr, y = cn_gr$log_score,
       ymin = 0, ymax = cn_max_log,
       r0 = 0.51, r1 = 0.66,
       col = "#deebf7", border = "#67000d", lwd = 1)

kpAxis(kp, ymin = 0, ymax = cn_max_log, r0 = 0.51, r1 = 0.66,
       numticks = 3, cex = 0.45, family = FONT)

kpAddLabels(kp, labels = paste0("C•N\n[0-", round(cn_max_log, 1), "]"),
            r0 = 0.51, r1 = 0.66,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# TRACK 5: RefSeq
# ==========================================
kpDataBackground(kp, r0 = 0.68, r1 = 0.83, color = "#F7F7F7")

igv_blue <- "#000080"

kpPlotDensity(kp, data = genes_gr,
              r0 = 0.68, r1 = 0.83,
              col = igv_blue, border = igv_blue,
              window.size = 1e6)

kpAddLabels(kp, labels = "RefSeq", r0 = 0.68, r1 = 0.83,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# TRACK 6: CAGE
# ==========================================
kpDataBackground(kp, r0 = 0.85, r1 = 1.00, color = "#F7F7F7")

cage_max_log <- max(cage_gr$log_score, na.rm = TRUE)

kpPoints(kp, data = cage_gr, y = cage_gr$log_score,
         ymin = 0, ymax = cage_max_log,
         r0 = 0.85, r1 = 1.00,
         col = "#4A235A", pch = 16, cex = 0.3)

kpAxis(kp, ymin = 0, ymax = cage_max_log, r0 = 0.85, r1 = 1.00,
       numticks = 3, cex = 0.45, family = FONT)

kpAddLabels(kp, labels = paste0("CAGE Peaks\n[0-", round(cage_max_log, 1), "]"),
            r0 = 0.85, r1 = 1.00,
            cex = 1, srt = 90, pos = 3, label.margin = 0.06, family = FONT)

# ==========================================
# CLOSE PNG DEVICE (writes file to disk)
# ==========================================
dev.off()