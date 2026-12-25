## make_Fig3.R  -- Fig 3: molecular characterisation and association with CT density
library(tiff)
## ---- shared settings ----
## Run from the repository root: inputs are read from results/ and figures are written to figures/ (override with FIG_IN, FIG_OUT).
FIG_IN  <- Sys.getenv("FIG_IN", "results")
OUT_DIR <- Sys.getenv("FIG_OUT", "figures"); dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
src <- function(p) if (nzchar(FIG_IN)) file.path(FIG_IN, basename(p)) else p
BLUE <- "#3B6B88"; ORANGE <- "#E3A27E"; DKOR <- "#B4562A"; RED <- "#A33A3A"; GREY <- "grey45"
## width 7.2 in = double column; 600 dpi LZW TIFF for submission, PDF for editing
save_fig <- function(name, w, h, f) {
  tiff(file.path(OUT_DIR, paste0(name, ".tif")), width = w, height = h, units = "in", res = 600, compression = "lzw", type = "cairo"); f(); dev.off()
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); f(); dev.off()
  cat("Wrote", name, "\n")
}
base_par <- function(...) par(mar = c(3.8, 4.9, 1.8, 0.6), mgp = c(2.6, 0.6, 0), tcl = -0.3, las = 1, bty = "l",
                              cex = 0.72, cex.axis = 0.95, cex.lab = 1, ...)
letter <- function(l) mtext(l, side = 3, line = 0.4, at = grconvertX(0.015, "nfc", "user"), adj = 0, font = 2, cex = 0.95)
RR <- "results"
## CPTAC and TCGA files share names; in a flat FIG_IN folder prefix them CPTAC_ / TCGA_
two <- function(co, f) if (nzchar(FIG_IN)) file.path(FIG_IN, paste0(co, "_", f)) else file.path(RR, paste0(co, "_bio_out"), f)
CT  <- src("results/Fig3D_ct_cases.tif")
P <- c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1")
de <- lapply(c(CPTAC = "CPTAC", TCGA = "TCGA"), function(k) { d <- read.csv(two(k, "GSVA_hallmark_DepHigh_vs_TRU.csv")); d[match(P, d$pathway), ] })
gn <- lapply(c(CPTAC = "CPTAC", TCGA = "TCGA"), function(k) read.csv(two(k, "key_proliferation_genes.csv")))
pt <- read.csv(src(file.path(RR, "imaging_proliferation/imaging_proliferation_perTumor.csv")))
rs <- read.csv(src(file.path(RR, "repstress/repstress_results.csv"))); rs <- rs[rs$signature == "oncoRS6", ]; rs <- rs[order(rs$cohort), ]
## partial Spearman adjusted for volume, recomputed from the per-tumour table (n - 3 df)
pr <- function(x, y, z) { e <- function(v) resid(lm(rank(v) ~ rank(z))); r <- cor(e(x), e(y)); n <- length(x); c(r, 2 * pt_(-abs(r * sqrt((n - 3) / (1 - r^2))), n - 3)) }
pt_ <- stats::pt
k <- is.finite(pt$JA) & is.finite(pt$prolif_meta) & is.finite(pt$VOL); pt <- pt[k, ]
v1 <- pr(pt$JA, pt$prolif_meta, pt$VOL); u <- suppressWarnings(cor.test(pt$JA, pt$prolif_meta, method = "spearman"))
GG_RHO <- 0.174; GG_P <- 0.11   # adjusted for volume + ground-glass category: imaging_prolif_partial.csv
cat(sprintf("unadjusted %.3f (p=%.3f); volume-adjusted %.3f (p=%.4f)\n", u$estimate, u$p.value, v1[1], v1[2]))
two_leg <- function(pos, ...) legend(pos, bty = "n", fill = c(BLUE, ORANGE), legend = c("CPTAC", "TCGA"), cex = 0.92, ...)

draw <- function() {
  layout(rbind(rep(1:2, each = 36), rep(3, 72), rep(4:5, c(53, 19))), heights = c(2.4, 2.1, 3.7)); base_par()
  M <- rbind(de$CPTAC$logFC, de$TCGA$logFC); q <- rbind(de$CPTAC$adj.P.Val, de$TCGA$adj.P.Val)
  bp <- barplot(M, beside = TRUE, col = c(BLUE, ORANGE), ylim = c(0, max(M) * 1.35), names.arg = c("E2F targets", "G2M checkpoint", "MYC targets V1"), ylab = "GSVA difference\n(proliferation-high \u2212 TRU)")
  text(bp, M, ifelse(q < 0.05, "*", ""), pos = 3, offset = 0.15, cex = 1.2); two_leg("topright", horiz = TRUE); letter("A")

  plot(pt$JA, pt$prolif_meta, pch = 21, bg = "#3B6B88AA", col = "white", cex = 1.1, ylim = range(pt$prolif_meta) + c(0, 2.3), xlab = "JointAverage (CT density feature)", ylab = "Proliferation metagene (z)")
  abline(lm(prolif_meta ~ JA, pt), col = DKOR, lwd = 1.8)
  legend("topleft", bty = "n", cex = 0.92, y.intersp = 1.05, legend = c(sprintf("n = %d; Spearman \u03c1", nrow(pt)), sprintf("Adjusted for volume: %.3f (p = %.3f)", v1[1], v1[2]), sprintf("+ ground-glass: %.3f (p = %.2f)", GG_RHO, GG_P)))
  letter("B")

  G <- c("MKI67", "CCNB1", "CDK1", "TOP2A", "E2F1", "PCNA", "CCND1", "CDK4")
  M <- t(sapply(gn, function(d) d$diff[match(G, d$gene)])); q <- t(sapply(gn, function(d) d$p_adj[match(G, d$gene)]))
  bp <- barplot(M, beside = TRUE, col = c(BLUE, ORANGE), ylim = c(min(0, M) - 0.3, max(M) * 1.2), names.arg = rep("", 8), ylab = "Expression difference\n(proliferation-high \u2212 TRU)")
  axis(1, colMeans(bp), G, font = 3, tick = FALSE, line = -0.4); abline(h = 0, col = GREY)
  text(bp, pmax(M, 0), ifelse(q < 0.05, "*", ""), pos = 3, offset = 0.15, cex = 1.2)
  text(mean(bp[, 8]), max(M[, 8]) + 0.35, "Inconsistent\nbetween cohorts", col = RED, cex = 0.9, pos = 3, offset = 0.1); two_leg("topright", horiz = TRUE); letter("C")

  par(mar = c(0, 0.3, 1.8, 0)); im <- readTIFF(CT); if (length(dim(im)) == 3) im <- im[, , 1:min(3, dim(im)[3])]
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  w <- par("pin"); s <- min(w[1] / dim(im)[2], w[2] / dim(im)[1]); dx <- s * dim(im)[2] / w[1]; dy <- s * dim(im)[1] / w[2]
  rasterImage(im, 0, 1 - dy, dx, 1, interpolate = FALSE); letter("D")

  par(mar = c(3.8, 4.9, 1.8, 0.3))
  b <- barplot(rs$adj_p_group, names.arg = rs$cohort, col = c(BLUE, ORANGE), ylim = c(0, 0.6), ylab = "Adjusted p for molecular state\n(controlling for proliferation)")
  abline(h = 0.05, lty = 2, col = RED); text(b, rs$adj_p_group, sprintf("%.2f", rs$adj_p_group), pos = 3, offset = 0.3)
  legend("topright", bty = "n", lty = 2, col = RED, legend = "p = 0.05", cex = 0.92); letter("E")
}
save_fig("Fig3_molecular", 7.2, 8.2, draw)
