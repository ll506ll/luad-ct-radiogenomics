## make_Fig2.R  -- Fig 2: performance of the CT modelling procedure and reproducibility of the locked density feature
suppressPackageStartupMessages(library(pROC))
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
OOF  <- src("results/nestedCV_oof_mean_per_patient.csv")
CAL  <- src("results/calibrated_oof_per_patient.csv")
ICCF <- src("results/eroded_voi_icc_results.csv")
LOCKED <- "original_glcm_JointAverage"

oof <- read.csv(OOF); y <- as.integer(oof$y); p <- as.numeric(oof$p_mean); ok <- is.finite(p) & y %in% 0:1; y <- y[ok]; p <- p[ok]
cal <- read.csv(CAL); yc <- as.integer(cal$y); pc <- as.numeric(cal$p_cal_oof); ok <- is.finite(pc) & yc %in% 0:1; yc <- yc[ok]; pc <- pc[ok]
icc <- read.csv(ICCF)
r <- roc(y, p, quiet = TRUE, direction = "<")
set.seed(42); ci <- as.numeric(ci.auc(r, method = "bootstrap", boot.n = 2000, progress = "none"))
ci[2] <- as.numeric(auc(r))   # ci.auc(method = "bootstrap") returns the bootstrap MEDIAN in [2]; report the AUROC itself
cat(sprintf("AUROC %.4f (%.4f-%.4f)\n", ci[2], ci[1], ci[3]))
if (FIG_IN == "results") write.csv(data.frame(AUROC = ci[2], lo = ci[1], hi = ci[3], method = "pROC ci.auc, stratified bootstrap, 2000 resamples, seed 42"), "results/additional/nested_auroc_ci.csv", row.names = FALSE)
sp <- seq(0, 1, 0.01)
set.seed(42); band <- ci.se(r, specificities = sp, boot.n = 2000, progress = "none")

draw <- function() {
  layout(matrix(1:3, 1)); base_par()
  plot(NA, xlim = 0:1, ylim = 0:1, xlab = "1 \u2212 Specificity", ylab = "Sensitivity")
  polygon(c(1 - sp, rev(1 - sp)), c(band[, 1], rev(band[, 3])), col = "#3B6B8833", border = NA)
  abline(0, 1, lty = 2, col = GREY); lines(1 - r$specificities, r$sensitivities, lwd = 2, col = BLUE, type = "S")
  legend("bottomright", inset = c(0, 0.05), bty = "n", cex = 0.95, legend = sprintf("AUROC %.3f\n(95%% CI: %.3f, %.3f)", ci[2], ci[1], ci[3]))
  letter("a")

  v <- icc$icc[is.finite(icc$icc)]; lk <- icc$icc[icc$feature == LOCKED][1]; lo <- min(0.7, floor(min(v) * 20) / 20)
  h <- hist(v, breaks = seq(lo, 1, 0.025), plot = FALSE)
  plot(h, col = "#AEC4D6", border = "white", main = "", xlab = "ICC(A,1), eroded VOI", ylab = "Number of features", ylim = c(0, max(h$counts) * 1.25))
  abline(v = 0.75, lty = 2, col = GREY); abline(v = lk, lwd = 2, col = DKOR)
  text(lk, max(h$counts) * 1.12, sprintf("JointAverage\n%.3f", lk), pos = 2, col = DKOR, cex = 0.95)
  text(0.75, max(h$counts) * 0.6, "0.75\nthreshold", pos = 4, col = GREY, cex = 0.9)
  letter("b")

  lp <- qlogis(pmin(pmax(pc, 1e-6), 1 - 1e-6))
  slope <- coef(glm(yc ~ lp, family = binomial()))[2]; intc <- coef(glm(yc ~ 1, offset = lp, family = binomial()))[1]
  g <- seq(min(pc), max(pc), length.out = 100)
  ob <- pmin(pmax(predict(suppressWarnings(loess(yc ~ pc, span = 0.9, degree = 1)), data.frame(pc = g)), 0), 1)
  plot(NA, xlim = 0:1, ylim = 0:1, xlab = "Predicted probability", ylab = "Observed frequency")
  abline(0, 1, lty = 2, col = GREY); lines(g, ob, lwd = 2, col = BLUE)
  rug(pc[yc == 1], side = 3, col = DKOR, ticksize = 0.03); rug(pc[yc == 0], side = 1, col = BLUE, ticksize = 0.03)
  legend("topleft", inset = c(0, 0.04), bty = "n", cex = 0.95, legend = sprintf("Slope %.2f\nIntercept %.2f\nBrier %.3f", slope, intc, mean((pc - yc)^2)))
  letter("c")
}
save_fig("Fig2_performance", 7.2, 2.6, draw)
