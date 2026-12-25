## ============================================================
## 04d_eroded_voi_icc.R
## Reproducibility arm - eroded-VOI segmentation reproducibility (ICC)
##
## Computes per-feature absolute-agreement ICC(A,1) between original-VOI and
## eroded-VOI features (from 04c_eroded_voi_extract.py), matching Zwanenburg et al.
## (Sci Rep 2019): icc(model="twoway", type="agreement", unit="single").
## Small lesions are excluded by tumour volume; the locked signature feature is
## reported specifically.
##
## Input  : eroded_voi_features.csv (case_id, feature, original, eroded)
## Output : eroded_voi_icc_results.csv (per-feature ICC + 95% CI + n)
## Role   : reproducibility arm - eroded-VOI ICC computation
## Method : per-feature ICC(A,1) via irr::icc; volume filter >= 1000 mm^3. deterministic
## Deps   : install.packages("irr")
## Run    : Rscript 04d_eroded_voi_icc.R   (set INFILE below or run in its directory)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

LOCKED  <- "original_glcm_JointAverage"   # locked signature feature
THRESH  <- c(0.75, 0.80, 0.85)            # 0.75 = pipeline threshold, 0.85 = Crombe threshold
VOLMIN  <- 1000                            # mm^3 = 1 cm^3 (exclude small lesions, as in Crombe)
VOLFEAT <- "original_shape_VoxelVolume"
INFILE  <- "eroded_voi_features.csv"       # input from 04c (same working directory)
OUTFILE <- "eroded_voi_icc_results.csv"

suppressPackageStartupMessages(library(irr))

## ---- Read ----
stopifnot(file.exists(INFILE))
df <- read.csv(INFILE, stringsAsFactors = FALSE)
need <- c("case_id", "feature", "original", "eroded")
if (!all(need %in% names(df))) stop(paste("CSV missing columns; expected:", paste(need, collapse = ", ")))

## ---- Volume filter (>= 1 cm^3) ----
if (VOLFEAT %in% df$feature) {
  v <- df[df$feature == VOLFEAT, c("case_id", "original")]
  keep <- v$case_id[v$original >= VOLMIN]
  cat(sprintf("[filter] volume: %d/%d cases >= %g mm^3 kept; %d small lesions excluded\n",
              length(keep), nrow(v), VOLMIN, nrow(v) - length(keep)))
  df <- df[df$case_id %in% keep, ]
} else {
  cat("[filter] no original_shape_VoxelVolume in output (shape class off?); no volume filter applied\n")
}

## ---- Per-feature ICC(A,1) ----
icc_one <- function(d) {
  m <- as.matrix(d[, c("original", "eroded")])
  m <- m[stats::complete.cases(m), , drop = FALSE]
  if (nrow(m) < 3 || stats::sd(as.vector(m)) == 0)
    return(c(icc = NA, lower = NA, upper = NA, n = nrow(m)))
  ic <- irr::icc(m, model = "twoway", type = "agreement", unit = "single")
  c(icc = ic$value, lower = ic$lbound, upper = ic$ubound, n = nrow(m))
}
feats <- unique(df$feature)
res <- data.frame(feature = feats, icc = NA_real_, lower = NA_real_,
                  upper = NA_real_, n = NA_integer_, stringsAsFactors = FALSE)
for (i in seq_along(feats)) {
  r <- icc_one(df[df$feature == feats[i], ])
  res$icc[i] <- r["icc"]; res$lower[i] <- r["lower"]; res$upper[i] <- r["upper"]; res$n[i] <- r["n"]
}
res <- res[order(-res$icc), ]
write.csv(res, OUTFILE, row.names = FALSE)

## ---- Summary ----
cat("\n=== Eroded-VOI segmentation reproducibility ICC(A,1) ===\n")
cat(sprintf("features %d, cases included (median) %d\n", nrow(res), as.integer(median(res$n, na.rm = TRUE))))
for (t in THRESH) {
  k <- sum(res$icc >= t, na.rm = TRUE)
  cat(sprintf("  ICC >= %.2f : %d / %d (%.0f%%)\n", t, k, nrow(res), 100 * k / nrow(res)))
}
cat(sprintf("  ICC median %.3f  [IQR %.3f-%.3f]\n",
            median(res$icc, na.rm = TRUE),
            quantile(res$icc, .25, na.rm = TRUE), quantile(res$icc, .75, na.rm = TRUE)))

lock <- res[res$feature == LOCKED, ]
if (nrow(lock) == 0) lock <- res[grepl("JointAverage", res$feature, ignore.case = TRUE), ]
cat("\n--- Locked signature feature ---\n")
if (nrow(lock)) {
  for (i in seq_len(nrow(lock)))
    cat(sprintf("  %s : ICC = %.3f (95%% CI %.3f-%.3f, n=%d)\n",
                lock$feature[i], lock$icc[i], lock$lower[i], lock$upper[i], lock$n[i]))
} else {
  cat("  [warn] JointAverage feature not found; check feature names / extraction settings\n")
}

## Per-class median (feature-name 2nd segment: original_<class>_name)
cls <- vapply(strsplit(res$feature, "_"), function(x) if (length(x) >= 2) x[2] else x[1], character(1))
med <- tapply(res$icc, cls, function(x) median(x, na.rm = TRUE))
ge  <- tapply(res$icc, cls, function(x) sum(x >= 0.75, na.rm = TRUE))
cnt <- tapply(res$icc, cls, length)
tab <- data.frame(class = names(med), n = as.integer(cnt[names(med)]),
                  median_icc = round(as.numeric(med), 3), ge0.75 = as.integer(ge[names(med)]))
tab <- tab[order(-tab$median_icc), ]
cat("\n--- Per-class median ICC ---\n")
print(tab, row.names = FALSE)
