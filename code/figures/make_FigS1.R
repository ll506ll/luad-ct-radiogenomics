## make_FigS1.R  -- Fig S1: cross-site behaviour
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
PRED <- src("results/crosssite_predictions.csv")   # columns dir, y, p
add <- function(f) if (file.exists(src(f))) src(f) else file.path(FIG_IN, "additional", basename(f))
sg <- read.csv(add("results/additional/subgroup_auroc.csv")); WITHIN <- setNames(sg$AUROC, sg$subset)[c("Stanford", "VA")]   # panel b
## Panel c: summary of the down-sampling printed by 03e_crosssite_robustness.py
DOWN <- c(0.754, 0.737); DOWN_SD <- 0.058

d <- read.csv(PRED, fileEncoding = "UTF-8-BOM"); if (!"dir" %in% names(d)) names(d)[1] <- "dir"
D <- c("VA->Stanford", "Stanford->VA"); stopifnot(all(D %in% d$dir))
R <- lapply(D, function(k) with(d[d$dir == k, ], roc(y, p, quiet = TRUE, direction = "<")))
CI <- lapply(R, function(r) { set.seed(42); v <- as.numeric(ci.auc(r, method = "bootstrap", boot.n = 2000)); v[2] <- as.numeric(auc(r)); v })   # [2] would be the bootstrap median
for (i in 1:2) cat(D[i], sprintf("AUROC %.3f (%.3f-%.3f), %d positive / %d negative\n", CI[[i]][2], CI[[i]][1], CI[[i]][3], length(R[[i]]$cases), length(R[[i]]$controls)))
if (abs(CI[[1]][2] - DOWN[1]) > 0.002) warning("Panel c value for all VA positives does not match panel a")

draw <- function() {
  layout(matrix(1:3, 1), widths = c(1.25, 0.9, 0.95)); base_par()
  plot(NA, xlim = 0:1, ylim = c(0, 1.32), yaxt = "n", xlab = "1 \u2212 Specificity", ylab = "Sensitivity"); axis(2, seq(0, 1, 0.2)); segments(0, 0, 1, 1, lty = 3, col = GREY)
  for (i in 1:2) lines(1 - R[[i]]$specificities, R[[i]]$sensitivities, type = "S", lwd = 2, lty = c(1, 5)[i], col = c(BLUE, DKOR)[i])
  legend("topleft", bty = "n", cex = 0.88, lwd = 2, lty = c(1, 5), col = c(BLUE, DKOR), y.intersp = 1.0,
         legend = sprintf("%s: %.3f (%.3f, %.3f)", c("VA to Stanford", "Stanford to VA"), sapply(CI, `[`, 2), sapply(CI, `[`, 1), sapply(CI, `[`, 3)))
  letter("a")
  b <- barplot(WITHIN, col = c(ORANGE, BLUE), ylim = 0:1, ylab = "Within-site AUROC"); abline(h = 0.5, lty = 3, col = GREY); text(b, WITHIN, sprintf("%.3f", WITHIN), pos = 3, offset = 0.3); letter("b")
  plot(1:2, DOWN, type = "n", xlim = c(0.5, 2.5), ylim = 0:1, xaxt = "n", xlab = "VA positives in training", ylab = "AUROC in Stanford")
  abline(h = 0.5, lty = 3, col = GREY); arrows(2, DOWN[2] - DOWN_SD, 2, DOWN[2] + DOWN_SD, angle = 90, code = 3, length = 0.04, lwd = 1.5)
  points(1:2, DOWN, pch = c(21, 24), bg = c(BLUE, ORANGE), cex = 1.5); axis(1, 1:2, c("All 14", "Matched 8"), tick = FALSE, line = -0.4); text(1:2, DOWN + c(0, DOWN_SD), sprintf("%.3f", DOWN), pos = 3, offset = 0.5); letter("c")
}
save_fig("FigS1_crosssite", 7.2, 2.7, draw)
