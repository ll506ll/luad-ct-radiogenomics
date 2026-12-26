## make_FigS3.R  -- Fig S3: proliferation and cell-cycle genes, and replication-stress signatures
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
gn <- lapply(c(CPTAC = "CPTAC", TCGA = "TCGA"), function(k) read.csv(two(k, "key_proliferation_genes.csv")))
rs <- read.csv(src(file.path(RR, "repstress/repstress_results.csv"))); rs <- rs[rs$signature %in% c("repstress", "oncoRS6"), ]
## 95% CI of the proliferation-adjusted group coefficient, derived from the coefficient and its two-sided t-test p value
## (linear model with group and proliferation score: n - 3 degrees of freedom)
rs$df <- rs$n_DepHigh + rs$n_TRU - 3
rs$half <- qt(0.975, rs$df) * abs(rs$adj_beta_group) / qt(rs$adj_p_group / 2, rs$df, lower.tail = FALSE)
rs$lo <- rs$adj_beta_group - rs$half; rs$hi <- rs$adj_beta_group + rs$half
print(rs[, c("cohort", "signature", "adj_beta_group", "lo", "hi", "adj_p_group")], row.names = FALSE)
two_leg <- function(pos, ...) legend(pos, bty = "n", fill = c(BLUE, ORANGE), legend = c("CPTAC", "TCGA"), cex = 0.92, ...)

draw <- function() {
  layout(matrix(1:2, 1), widths = c(50, 22)); base_par()
  G <- c("MKI67", "CCNB1", "CDK1", "TOP2A", "E2F1", "PCNA", "CCND1", "CDK4")
  M <- t(sapply(gn, function(d) d$diff[match(G, d$gene)])); q <- t(sapply(gn, function(d) d$p_adj[match(G, d$gene)]))
  bp <- barplot(M, beside = TRUE, col = c(BLUE, ORANGE), ylim = c(min(0, M) - 0.3, max(M) * 1.2), names.arg = rep("", 8), ylab = "Expression difference\n(proliferation-high \u2212 TRU)")
  axis(1, colMeans(bp), G, font = 3, tick = FALSE, line = -0.4); abline(h = 0, col = GREY)
  text(bp, pmax(M, 0), ifelse(q < 0.05, "*", ""), pos = 3, offset = 0.15, cex = 1.2)
  text(mean(bp[, 8]), max(M[, 8]) + 0.35, "Inconsistent\nbetween cohorts", col = RED, cex = 0.9, pos = 3, offset = 0.1, xpd = NA); two_leg("topright", horiz = TRUE); letter("a")

  par(mar = c(3.8, 4.9, 1.8, 0.3))
  x <- match(rs$signature, c("repstress", "oncoRS6")) + ifelse(rs$cohort == "CPTAC", -0.17, 0.17); cp <- rs$cohort == "CPTAC"
  plot(NA, xlim = c(0.5, 2.5), ylim = c(-0.55, 0.55), xaxt = "n", xlab = "", ylab = "Adjusted difference, \u03b2 (95% CI)\n(proliferation-high \u2212 TRU)")
  axis(1, 1:2, c("General\nsignature", "oncoRS6"), tick = FALSE, line = 0.6, gap.axis = -1, cex.axis = 0.9); abline(h = 0, lty = 2, col = GREY)
  arrows(x, rs$lo, x, rs$hi, angle = 90, code = 3, length = 0.025, lwd = 1.5)
  points(x, rs$adj_beta_group, pch = ifelse(cp, 21, 24), bg = ifelse(cp, BLUE, ORANGE), cex = 1.4)
  text(x[rs$adj_p_group < 0.05], rs$lo[rs$adj_p_group < 0.05], "*", pos = 1, offset = 0.4, cex = 1.2)
  legend("topright", bty = "n", pch = c(21, 24), pt.bg = c(BLUE, ORANGE), legend = c("CPTAC", "TCGA"), cex = 0.92); letter("b")
}
save_fig("FigS3_genes_repstress", 7.2, 3.2, draw)
