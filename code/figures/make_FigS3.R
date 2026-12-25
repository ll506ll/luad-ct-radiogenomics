## make_FigS3.R  -- Fig S3: decision-curve analysis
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
cal  <- read.csv(src("results/calibrated_oof_per_patient.csv"))
base <- read.csv(src("results/baseline_oof_per_patient.csv"))
nb <- function(y, p, t) { ok <- is.finite(p) & y %in% 0:1; y <- y[ok]; p <- p[ok]; s <- p >= t; (sum(s & y == 1) - sum(s & y == 0) * t / (1 - t)) / length(y) }
pts <- seq(0.01, 0.50, 0.01); prev <- mean(cal$y[is.finite(cal$p_cal_oof)])
m <- sapply(pts, function(t) nb(cal$y, cal$p_cal_oof, t)); b <- sapply(pts, function(t) nb(base$y, base$p_meanHU, t)); a <- prev - (1 - prev) * pts / (1 - pts)
draw <- function() {
  base_par()
  plot(pts, m, type = "n", ylim = c(-0.1, max(m, a, b) * 1.05), xlab = "Threshold probability", ylab = "Net benefit")
  abline(h = 0, col = GREY, lty = 3); lines(pts, a, col = GREY, lty = 2, lwd = 1.3); lines(pts, b, col = DKOR, lwd = 1.8, lty = 5); lines(pts, m, col = BLUE, lwd = 2)
  legend("topright", bty = "n", cex = 0.92, legend = c("CT density feature", "Mean attenuation", "Treat all", "Treat none"), col = c(BLUE, DKOR, GREY, GREY), lty = c(1, 5, 2, 3), lwd = c(2, 1.8, 1.3, 1))
}
save_fig("FigS3_decision_curve", 3.5, 2.9, draw)
