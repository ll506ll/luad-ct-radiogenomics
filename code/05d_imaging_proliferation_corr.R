## ============================================================
## 05d_imaging_proliferation_corr.R
## Integration - CT density vs proliferation correlation
##
## Correlates the locked CT density feature (original_glcm_JointAverage) with a
## proliferation transcriptional score computed from the same tumours' RNA-seq
## (NSCLC-Radiogenomics / GSE103584), turning the density-proliferation link
## from an inter-subtype inference into a correlation across matched tumours. Reports
## Spearman/Pearson correlations and a tumour-volume-adjusted partial Spearman.
##
## Input  : imaging feature table (PatientID + original_glcm_JointAverage +
##            original_shape_MeshVolume) + GSE103584 RNA-seq (genes x samples)
##            Sources/versions: see DATA_SOURCES.md (#NSCLC-Radiogenomics, #GSE103584)
## Output : imaging_proliferation_perTumor.csv, imaging_proliferation_corr.csv,
##          imaging_proliferation_scatter.png
## Role   : integration - density-proliferation correlation in matched tumours
## Method : per-gene z proliferation metagene; Spearman/Pearson; ppcor partial
##          Spearman adjusting for tumour volume. deterministic
## Deps   : install.packages(c("data.table","ppcor"))
## Run    : Rscript 05d_imaging_proliferation_corr.R   (set DATA_ROOT below)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressWarnings(suppressMessages({ library(data.table) }))

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

RADIO_TABLE  <- file.path(DATA_ROOT, "imaging/modeling_table.csv")   # PatientID + JointAverage + MeshVolume
ID_COL_RADIO <- "PatientID"
JA_COL       <- "original_glcm_JointAverage"
VOL_COL      <- "original_shape_MeshVolume"                          # for partial correlation; auto-skipped if absent
EXPR_PATH    <- file.path(DATA_ROOT, "GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz")  # genes x samples; tab-separated
EXPR_SEP     <- "\t"
HALLMARK_GMT <- ""                                                   # optional; "" skips the GSVA add-on
OUT_DIR      <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PROLIF_GENES <- c("MKI67","CCNB1","CDK1","TOP2A","E2F1","PCNA")      # same set as the GSVA analysis

norm_id <- function(x) toupper(gsub("[^A-Za-z0-9]", "-", trimws(as.character(x))))

## ---- Imaging feature table ----
stopifnot(file.exists(RADIO_TABLE))
radio <- fread(RADIO_TABLE)
setnames(radio, gsub("^\ufeff", "", names(radio)))          # strip BOM from header if present
if (!(ID_COL_RADIO %in% names(radio))) {
  message(sprintf("Column '%s' not found; using first column '%s' as sample ID.", ID_COL_RADIO, names(radio)[1]))
  ID_COL_RADIO <- names(radio)[1]
}
stopifnot(JA_COL %in% names(radio))
radio_df <- data.frame(
  id = norm_id(radio[[ID_COL_RADIO]]),
  JA = as.numeric(radio[[JA_COL]]),
  stringsAsFactors = FALSE
)
if (VOL_COL %in% names(radio)) radio_df$VOL <- as.numeric(radio[[VOL_COL]])
radio_df <- radio_df[is.finite(radio_df$JA), ]
cat(sprintf("Imaging: %d cases; JointAverage range %.2f..%.2f (mean %.2f)\n",
            nrow(radio_df), min(radio_df$JA), max(radio_df$JA), mean(radio_df$JA)))

## ---- Expression matrix ----
stopifnot(file.exists(EXPR_PATH))
## read .gz via a base-R connection (no external gzip / R.utils dependency)
if (grepl("\\.gz$", EXPR_PATH, ignore.case = TRUE)) {
  con <- gzfile(EXPR_PATH, "rt"); lines <- readLines(con, warn = FALSE); close(con)
  expr_raw <- fread(text = lines, sep = EXPR_SEP, header = TRUE)
} else {
  expr_raw <- fread(EXPR_PATH, sep = EXPR_SEP, header = TRUE)
}
cat(sprintf("Expression file: %d rows x %d cols\n", nrow(expr_raw), ncol(expr_raw)))

if (ncol(expr_raw) < 3) {
  stop("Expression matrix parsed to ", ncol(expr_raw), " columns; expected a gene x sample matrix.\n",
       "  Check EXPR_PATH points to the RNA-seq matrix (not a labels/results file) and EXPR_SEP is correct.")
}

gene_col <- names(expr_raw)[1]
genes <- as.character(expr_raw[[gene_col]])
mat <- as.matrix(expr_raw[, -1, with = FALSE]); storage.mode(mat) <- "numeric"
stopifnot(length(genes) == nrow(mat)); rownames(mat) <- genes

## de-duplicate gene symbols: keep the highest-variance row
if (anyDuplicated(rownames(mat))) {
  v <- apply(mat, 1, var, na.rm = TRUE)
  mat <- mat[order(v, decreasing = TRUE), , drop = FALSE]
  mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
}

## auto-orient: transpose if genes are in columns
if (sum(PROLIF_GENES %in% rownames(mat)) < 2 &&
    sum(PROLIF_GENES %in% colnames(mat)) >= 2) {
  mat <- t(mat)
}
hit <- sum(PROLIF_GENES %in% rownames(mat))
cat(sprintf("Expression: %d genes x %d samples; proliferation-gene hits %d/%d\n",
            nrow(mat), ncol(mat), hit, length(PROLIF_GENES)))
if (hit < 3) stop("Too few proliferation genes found (<3); check row names are gene symbols.")

colnames(mat) <- norm_id(colnames(mat))

## ---- ID join ----
common <- intersect(radio_df$id, colnames(mat))
cat(sprintf("Imaging n expression: %d (imaging %d / expression cols %d)\n",
            length(common), nrow(radio_df), ncol(mat)))
stopifnot(length(common) >= 10)

## ---- Proliferation score (per-gene z on matched subset) ----
sub <- mat[, common, drop = FALSE]
zrow <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
avail_genes <- intersect(PROLIF_GENES, rownames(sub))
Z <- t(apply(sub[avail_genes, , drop = FALSE], 1, zrow))
prolif_meta <- colMeans(Z, na.rm = TRUE)
mki67 <- if ("MKI67" %in% rownames(sub)) zrow(sub["MKI67", ]) else rep(NA_real_, ncol(sub))

dat <- data.frame(
  id = common,
  JA = radio_df$JA[match(common, radio_df$id)],
  prolif_meta = as.numeric(prolif_meta),
  MKI67_z = as.numeric(mki67),
  stringsAsFactors = FALSE
)
if ("VOL" %in% names(radio_df)) dat$VOL <- radio_df$VOL[match(common, radio_df$id)]

## ---- Optional GSVA E2F/G2M add-on ----
gsva_cols <- character(0)
if (nzchar(HALLMARK_GMT) && file.exists(HALLMARK_GMT) && requireNamespace("GSVA", quietly = TRUE)) {
  read_gmt <- function(path) {
    ln <- readLines(path, warn = FALSE); sets <- list()
    for (l in ln) { p <- strsplit(l, "\t")[[1]]; if (length(p) >= 3) sets[[p[1]]] <- p[-(1:2)] }
    sets
  }
  hm <- read_gmt(HALLMARK_GMT)
  want <- intersect(c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT"), names(hm))
  if (length(want)) {
    gp <- tryCatch(GSVA::gsvaParam(sub, hm[want], kcdf = "Gaussian"), error = function(e) NULL)
    gsv <- if (!is.null(gp)) tryCatch(GSVA::gsva(gp), error = function(e) NULL) else NULL
    if (!is.null(gsv)) {
      gsv <- t(gsv)[common, , drop = FALSE]
      for (w in want) { nm <- sub("HALLMARK_", "GSVA_", w); dat[[nm]] <- as.numeric(gsv[, w]); gsva_cols <- c(gsva_cols, nm) }
    }
  }
}

## ---- Correlations ----
cor_one <- function(y, name) {
  keep <- is.finite(dat$JA) & is.finite(y)
  sp <- suppressWarnings(cor.test(dat$JA[keep], y[keep], method = "spearman"))
  pe <- suppressWarnings(cor.test(dat$JA[keep], y[keep], method = "pearson"))
  data.frame(readout = name, n = sum(keep),
             spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
             pearson_r = unname(pe$estimate), pearson_p = pe$p.value)
}
res <- rbind(
  cor_one(dat$prolif_meta, "JointAverage~proliferation_metagene"),
  cor_one(dat$MKI67_z,     "JointAverage~MKI67")
)
for (gc in gsva_cols) res <- rbind(res, cor_one(dat[[gc]], paste0("JointAverage~", gc)))

## volume-adjusted partial Spearman
if ("VOL" %in% names(dat) && requireNamespace("ppcor", quietly = TRUE)) {
  d <- dat[is.finite(dat$JA) & is.finite(dat$prolif_meta) & is.finite(dat$VOL), ]
  pc <- tryCatch(ppcor::pcor.test(d$JA, d$prolif_meta, d$VOL, method = "spearman"), error = function(e) NULL)
  if (!is.null(pc)) {
    res <- rbind(res, data.frame(readout = "JointAverage~proliferation_metagene | volume (partial Spearman)",
                                 n = nrow(d), spearman_rho = pc$estimate, spearman_p = pc$p.value,
                                 pearson_r = NA, pearson_p = NA))
  }
}

print(res, row.names = FALSE, digits = 3)
fwrite(dat, file.path(OUT_DIR, "imaging_proliferation_perTumor.csv"))
fwrite(res, file.path(OUT_DIR, "imaging_proliferation_corr.csv"))

## ---- Scatter (JointAverage vs proliferation metagene, and vs MKI67) ----
png(file.path(OUT_DIR, "imaging_proliferation_scatter.png"), width = 1500, height = 700, res = 150)
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
plot(dat$JA, dat$prolif_meta, pch = 19, col = "#2c6fbb",
     xlab = "original_glcm_JointAverage (CT density)", ylab = "Proliferation metagene (z)",
     main = "Density vs proliferation (same tumours)")
abline(lm(prolif_meta ~ JA, data = dat), col = "#d1495b", lwd = 2)
sp1 <- res[1, ]
legend("topleft", bty = "n", legend = sprintf("Spearman rho=%.2f, p=%.2g\nn=%d", sp1$spearman_rho, sp1$spearman_p, sp1$n))
plot(dat$JA, dat$MKI67_z, pch = 19, col = "#2c6fbb",
     xlab = "original_glcm_JointAverage (CT density)", ylab = "MKI67 (z)",
     main = "Density vs MKI67 (same tumours)")
abline(lm(MKI67_z ~ JA, data = dat), col = "#d1495b", lwd = 2)
sp2 <- res[2, ]
legend("topleft", bty = "n", legend = sprintf("Spearman rho=%.2f, p=%.2g\nn=%d", sp2$spearman_rho, sp2$spearman_p, sp2$n))
par(op); dev.off()

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
