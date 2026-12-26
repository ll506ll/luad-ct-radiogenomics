## make_Fig3.R  -- Fig 3: confounding by ground-glass content and reconstruction kernel, and external classification
## All odds ratios, p values, and AUROCs are read from results/additional/; nothing is refitted here.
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
m <- read.csv(src("results/modeling_table_88.csv"), fileEncoding = "UTF-8-BOM"); h <- read.csv(src("results/ct_series_headers_88.csv"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
add <- function(f) if (file.exists(src(f))) src(f) else file.path(FIG_IN, "additional", basename(f))
lr <- read.csv(add("results/additional/confounding_lrt.csv")); ex <- read.csv(add("results/additional/external_classification.csv"))
h <- h[match(m$PatientID, h$PatientID), ]; K <- as.character(m$include_primary) == "True"; m <- m[K, ]; h <- h[K, ]; stopifnot(nrow(m) == 84, !anyNA(h$PatientID))
JA <- m$original_glcm_JointAverage; hi <- m$label == "DepHigh"
LV <- c("0%", ">0 - 25%", "25 - 50%", "50 - 75%", "75 - < 100%", "100%"); gg <- factor(trimws(h[["%GG"]]), LV); stopifnot(!anyNA(gg))
## kernel of the segmented series, classified as in make_FigS2.R
ker <- gsub("^\\[?'?([A-Za-z0-9]+).*$", "\\1", h$kernel); SHARP <- c("LUNG", "BONE", "BONEPLUS", "B50f", "B70f", "I70f", "FC52", "YB")
kc <- factor(ifelse(ker %in% SHARP, "Sharp", "Non-sharp"), c("Non-sharp", "Sharp"))
print(table(gg, hi)); print(table(kc, hi)); print(tapply(JA, list(kc, hi), median)); print(tapply(JA, list(gg, hi), median))
## models of the density feature (JA): every combination of the three covariates
ALL <- c("none", "gg", "log_volume", "sharp", "gg + log_volume", "gg + sharp", "log_volume + sharp", "gg + log_volume + sharp"); SOL <- c("none", "log_volume", "sharp", "log_volume + sharp")
pick <- function(s, a) { d <- lr[lr$subset == s & lr$feature == "JA", ]; d <- d[match(a, d$adjusted_for), ]; stopifnot(!anyNA(d$OR)); d }
fa <- pick("all", ALL); fs <- pick("pure-solid", SOL); print(rbind(fa, fs)[, c("subset", "n", "adjusted_for", "OR", "lo", "hi", "p")], row.names = FALSE)
nm <- c("none" = "Unadjusted", "gg" = "Ground-glass", "log_volume" = "Volume", "sharp" = "Kernel", "gg + log_volume" = "Ground-glass + volume", "gg + sharp" = "Ground-glass + kernel", "log_volume + sharp" = "Volume + kernel", "gg + log_volume + sharp" = "All three")
ex <- ex[ex$analysis == "primary labels" & ex$cohort %in% c("Moffitt", "MAASTRO") & ex$feature %in% c("JA", "Mean"), ]; print(ex[, c("cohort", "n_high", "n_TRU", "feature", "AUROC", "lo", "hi")], row.names = FALSE)
fp <- function(p) ifelse(p < 0.001, "< 0.001", ifelse(p < 0.1, sprintf("%.3f", p), sprintf("%.2f", p)))
## points spread evenly within bins of similar values, so that every tumour is visible
spread <- function(v, w) { b <- round(v / 2.2); x <- numeric(length(v)); for (k in unique(b)) { i <- which(b == k); i <- i[order(v[i])]; x[i] <- (seq_along(i) - (length(i) + 1) / 2) * w }; x }
st <- function(x, y, h) points(x, y, pch = ifelse(h, 24, 21), bg = ifelse(h, "#B4562ACC", "#3B6B88AA"), col = "white", lwd = 0.6, cex = ifelse(h, 1.1, 1.15))
draw <- function() {
  layout(rbind(c(1, 1, 1, 2, 2), c(3, 3, 3, 4, 4)), widths = c(1.1, 1.1, 1.1, 0.95, 0.95), heights = c(2.7, 3.5)); base_par()
  yl <- range(JA) + c(-1, 9)
  plot(NA, xlim = c(0.5, 6.5), ylim = yl, xaxt = "n", xlab = "", ylab = "JointAverage"); title(xlab = "Ground-glass category", line = 2.5)
  axis(1, 1:6, c("0%", ">0\u201325%", "25\u201350%", "50\u201375%", "75\u2013<100%", "100%"), tick = FALSE, line = -0.4, gap.axis = -1, cex.axis = 0.9)
  axis(1, 1:6, sprintf("n = %d", table(gg)), tick = FALSE, line = 0.6, gap.axis = -1, cex.axis = 0.9)
  for (j in 1:6) for (s in c(FALSE, TRUE)) { i <- which(gg == LV[j] & hi == s); if (length(i)) st(j + ifelse(s, 0.24, ifelse(any(hi[gg == LV[j]]), -0.17, 0)) + spread(JA[i], 0.075), JA[i], s) }
  legend("topright", bty = "n", pch = c(24, 21), pt.bg = c("#B4562ACC", "#3B6B88AA"), col = "white", text.col = "black", pt.cex = 1.3, legend = c(sprintf("Proliferation-high (n = %d)", sum(hi)), sprintf("TRU (n = %d)", sum(!hi)))); letter("a")

  plot(NA, xlim = c(0.45, 2.55), ylim = yl, xaxt = "n", xlab = "", ylab = "JointAverage"); title(xlab = "Reconstruction kernel", line = 2.5)
  axis(1, 1:2, levels(kc), tick = FALSE, line = -0.4); axis(1, 1:2, sprintf("n = %d", table(kc)), tick = FALSE, line = 0.6, cex.axis = 0.9)
  for (j in 1:2) for (s in c(FALSE, TRUE)) { i <- which(kc == levels(kc)[j] & hi == s); x0 <- j + ifelse(s, 0.24, -0.2); st(x0 + spread(JA[i], 0.05), JA[i], s); segments(x0 - 0.17, median(JA[i]), x0 + 0.17, lwd = 2.2) }
  letter("b")

  par(mar = c(3.8, 11.4, 2.6, 12.6)); ya <- 14:7; ys <- 5:2 - 0.3; f <- rbind(fa, fs); y <- c(ya, ys) ; k <- log2(c(0.5, 16))
  plot(NA, xlim = k, ylim = c(1.4, 15), xaxt = "n", yaxt = "n", bty = "n", xlab = "Odds ratio per SD (log scale)", ylab = "")
  axis(1, -1:4, c("0.5", "1", "2", "4", "8", "16"), gap.axis = -1); segments(0, c(1.4, 6.4), 0, c(5.1, 14.6), lty = 2, col = GREY)
  segments(log2(f$lo), y, log2(f$hi), y, lwd = 1.5); points(log2(f$OR), y, pch = 21, bg = "black", cex = 1.3)
  L <- function(x, y, s, ...) text(grconvertX(x, "nfc", "user"), y - 0.17, s, adj = c(0, 0), xpd = NA, ...)
  L(0.03, 15.1, "All tumours (n = 84), adjusted for", font = 2, cex = 0.95); L(0.03, 6 - 0.3, "Pure-solid tumours (n = 43), adjusted for", font = 2, cex = 0.95)
  L(0.05, y, nm[f$adjusted_for]); L(0.655, y, sprintf("%.2f (%.2f, %.2f)", f$OR, f$lo, f$hi)); L(0.885, y, fp(f$p))
  L(0.655, 15.1, "OR (95% CI)", font = 2, cex = 0.95); L(0.885, 15.1, "p", font = 4, cex = 0.95); letter("c")

  par(mar = c(3.8, 4.9, 2.6, 0.6)); J <- ex$feature == "JA"; x <- match(ex$cohort, c("Moffitt", "MAASTRO")) + ifelse(J, -0.15, 0.15)
  plot(NA, xlim = c(0.45, 2.55), ylim = c(0.2, 1.16), xaxt = "n", yaxt = "n", xlab = "", ylab = "AUROC (95% CI)"); axis(2, seq(0.2, 1, 0.2)); abline(h = 0.5, lty = 2, col = GREY)
  n <- ex[J, ][match(c("Moffitt", "MAASTRO"), ex$cohort[J]), ]; axis(1, 1:2, n$cohort, tick = FALSE, line = -0.4); axis(1, 1:2, sprintf("%d / %d", n$n_high, n$n_TRU), tick = FALSE, line = 0.6, gap.axis = -1, cex.axis = 0.9)
  segments(x, ex$lo, x, ex$hi, lwd = 1.5); points(x, ex$AUROC, pch = ifelse(J, 21, 22), bg = ifelse(J, "black", "white"), cex = 1.4)
  for (i in seq_along(x)) text(x[i] + ifelse(J[i], -0.07, 0.07), ex$AUROC[i] - ifelse(abs(ex$AUROC[i] - 0.5) < 0.03, 0.025, 0), sprintf("%.3f", ex$AUROC[i]), adj = if (J[i]) 1 else 0, cex = 0.9)
  legend("topright", bty = "n", pch = c(21, 22), pt.bg = c("black", "white"), pt.cex = 1.3, legend = c("JointAverage", "Mean attenuation"), cex = 0.95); letter("d")
}
save_fig("Fig3_confounding", 7.2, 6.2, draw)
