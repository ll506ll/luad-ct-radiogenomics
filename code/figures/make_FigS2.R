## make_FigS2.R  -- Fig S2: acquisition-parameter confounding, with the kernel of the SEGMENTED series
## Panel f: AUROC of the nested-CV out-of-fold predictions (modelling procedure, not the locked feature), evaluated in each subset without refitting (as in
## mitigation_bseries_AUROC.R), so that "All" equals Table 2.
## Inputs: nestedCV_oof_mean_per_patient.csv, modeling_table_88.csv, ct_series_headers_88.csv, imaging_proliferation_perTumor.csv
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
IN <- "results"
m <- read.csv(src(file.path(IN, "modeling_table_88.csv")), fileEncoding = "UTF-8-BOM"); h <- read.csv(src(file.path(IN, "ct_series_headers_88.csv")), fileEncoding = "UTF-8-BOM")
pt <- read.csv(src(file.path(IN, "imaging_proliferation_perTumor.csv")))
oof <- read.csv(src("results/nestedCV_oof_mean_per_patient.csv"), fileEncoding = "UTF-8-BOM"); if (!"PatientID" %in% names(oof)) names(oof)[1] <- "PatientID"
h <- h[match(m$PatientID, h$PatientID), ]; stopifnot(!anyNA(h$PatientID))
ker <- gsub("^\\[?'?([A-Za-z0-9]+).*$", "\\1", h$kernel)
SHARP <- c("LUNG", "BONE", "BONEPLUS", "B50f", "B70f", "I70f", "FC52", "YB"); SOFT <- c("STANDARD", "B31f", "B40f", "B45f", "C"); stopifnot(all(ker %in% c(SHARP, SOFT)))
cl <- factor(ifelse(ker %in% SHARP, "Sharp", "Non-sharp"), c("Non-sharp", "Sharp"))
JA <- m$original_glcm_JointAverage; MIN <- m$original_firstorder_Minimum; HU <- m$original_firstorder_Mean
lab <- ifelse(as.character(h$include_primary) == "True" | h$include_primary %in% TRUE, m$label, NA)
man <- ifelse(grepl("^GE", h$manuf), "GE", ifelse(grepl("siemens", h$manuf, TRUE), "Siemens", ifelse(grepl("philips", h$manuf, TRUE), "Philips", ifelse(grepl("toshiba", h$manuf, TRUE), "Toshiba", "Not\nrecorded"))))
man[is.na(h$manuf) | h$manuf == ""] <- "Not\nrecorded"; K <- !is.na(lab)   # panels a-e: the 84 tumours with an axis label, as in the text
P <- oof$p_mean[match(m$PatientID, oof$PatientID)]; stopifnot(all(is.finite(P[K])))
B <- grepl("^B[0-9]", ker); a <- pt$prolif_meta[match(m$PatientID, pt$id)]
fp <- function(p) if (p < 0.001) "p < 0.001" else if (p < 0.1) sprintf("p = %.3f", p) else sprintf("p = %.2f", p)
strip <- function(v, g, ylab, col = BLUE, l, test = TRUE, ...) {
  g <- factor(g); L <- levels(g); set.seed(1); rg <- range(v)
  plot(NA, xlim = c(0.5, length(L) + 0.5), ylim = rg + c(0, 0.18) * diff(rg), xaxt = "n", xlab = "", ylab = "", ...); title(ylab = ylab, line = 3.4)
  axis(1, seq_along(L), sprintf("%s\n(%d)", L, table(g)), tick = FALSE, line = 0.9 + any(grepl("\n", L)) * 0.6, gap.axis = -1, cex.axis = if (length(L) > 3) 0.78 else 0.95)
  for (j in seq_along(L)) { x <- v[g == L[j]]; points(j + runif(length(x), -0.17, 0.17), x, pch = 21, bg = "#3B6B88AA", col = "white", cex = 1); segments(j - 0.28, median(x), j + 0.28, lwd = 2.5, col = DKOR) }
  if (test) { w <- if (length(L) == 2) wilcox.test(v ~ g, exact = FALSE)$p.value else kruskal.test(v, g)$p.value; mtext(fp(w), 3, -0.9, cex = 0.68); cat(l, L, "medians", round(tapply(v, g, median), 1), fp(w), "\n") }
  letter(l)
}
auc <- function(x, y) { r <- rank(x); n1 <- sum(y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * sum(!y)) }
bci <- function(f, n) { set.seed(42); quantile(replicate(2000, f(sample(n, n, TRUE))), c(.025, .975), na.rm = TRUE) }
sens <- do.call(rbind, lapply(list(All = rep(TRUE, 88), NoB = !B), function(k) {
  i <- which(k & is.finite(a)); r <- cor(JA[i], a[i], method = "spearman"); rc <- bci(function(j) cor(JA[i][j], a[i][j], method = "spearman"), length(i))
  q <- which(k & !is.na(lab)); y <- lab[q] == "DepHigh"; u <- auc(P[q], y); set.seed(42); uc <- as.numeric(pROC::ci.auc(pROC::roc(as.integer(y), P[q], quiet = TRUE, direction = "<"), method = "bootstrap", boot.n = 2000))[c(1, 3)]   # same stratified bootstrap as Fig 2a
  data.frame(n_rho = length(i), rho = r, rl = rc[1], rh = rc[2], n_auc = length(q), auc = u, al = uc[1], ah = uc[2]) }))
print(sens); T <- table(cl[!is.na(lab)], lab[!is.na(lab)]); print(T); ft <- fisher.test(T)$p.value; cat("Fisher", ft, "; B-series with label:", table(lab[B]), "\n")
draw <- function() {
  layout(matrix(1:6, 2, byrow = TRUE)); base_par()
  strip(JA[K], cl[K], "JointAverage", l = "a"); strip(MIN[K], cl[K], "Minimum attenuation (HU)", l = "b"); strip(HU[K], cl[K], "Mean attenuation (HU)", l = "c")
  q <- prop.table(T, 2)[c("Sharp", "Non-sharp"), c("DepHigh", "TRU")] * 100
  b <- barplot(q, col = c(BLUE, "grey85"), names.arg = c("Proliferation-\nhigh", "TRU"), ylim = c(0, 128), yaxt = "n", ylab = "Tumours (%)", mgp = c(2.6, 1.3, 0)); axis(2, seq(0, 100, 25))
  text(b, q[1, ] / 2, sprintf("%d/%d", T["Sharp", c("DepHigh", "TRU")], colSums(T)[c("DepHigh", "TRU")]), col = "white")
  legend("top", bty = "n", horiz = TRUE, fill = c(BLUE, "grey85"), legend = c("Sharp", "Non-sharp"), cex = 0.9); mtext(fp(ft), 3, 0.1, cex = 0.68); letter("d")
  strip(JA[K], man[K], "JointAverage", l = "e", test = FALSE)
  plot(NA, xlim = c(0.4, 4.6), ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "Estimate (95% CI)"); x <- c(1, 2, 3, 4); e <- c(sens$rho, sens$auc); lo <- c(sens$rl, sens$al); hi <- c(sens$rh, sens$ah)
  segments(x, lo, x, hi, lwd = 1.5); points(x, e, pch = c(21, 21, 24, 24), bg = rep(c(BLUE, ORANGE), 2), cex = 1.5); axis(1, x, sprintf("%s\n(%d)", c("All", "No B"), c(sens$n_rho, sens$n_auc)), tick = FALSE, line = 0.9)
  text(c(1.5, 3.5), 1, c("Spearman \u03c1", "AUROC"), cex = 0.95); abline(v = 2.5, col = "grey80"); letter("f")
}
save_fig("FigS2_acquisition", 7.2, 5.4, draw)
