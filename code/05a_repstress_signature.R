## ============================================================
## 05a_repstress_signature.R
## Molecular arm - replication-stress (RS) vs proliferation coupling test
##
## Tests whether replication-stress transcriptional signatures are elevated in
## the proliferative molecular state (DepHigh = Roh-2022 S3 u S4) relative to TRU
## (S5), and whether any elevation survives adjustment for a proliferation
## metagene. Two established RS signatures are used: repstress (Takahashi 2022,
## 17 genes) and oncoRS6 (Guerrero Llobet 2022, 6 non-cell-cycle genes), each scored as
## the cohort-internal mean of per-gene z-scores.
##
## Input  : CPTAC mRNA (log2 RPKM) + CPTAC labels (axis: DepHigh/TRU; Roh S14
##            ground truth, n=82: DepHigh 26 / TRU 56)
##          TCGA  mRNA (RSEM)       + TCGA  labels (axis; Roh S1)
##            Sources/versions: see DATA_SOURCES.md (#CPTAC-LUAD, #TCGA-LUAD;
##            use the single TCGA RSEM entry listed there).
## Output : repstress_results.csv, repstress_perTumor.csv,
##          repstress_<cohort>_box.png
## Role   : molecular arm - RS vs proliferation coupling test
## Method : per-gene z-mean signature scoring; Wilcoxon + rank-biserial effect
##          size; proliferation-adjusted linear model. deterministic
## Deps   : install.packages("data.table")
## Run    : Rscript 05a_repstress_signature.R   (set DATA_ROOT below)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressWarnings(suppressMessages({ library(data.table) }))

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"     # local directory holding the datasets in DATA_SOURCES.md
RESULTS_DIR <- "results"

COHORTS <- list(
  CPTAC = list(
    EXPR   = file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt"),   # genes x samples; log2 RPKM
    LABEL  = file.path(DATA_ROOT, "CPTAC-LUAD/CPTAC_labels.csv"),         # S14 ground truth: DepHigh 26 / TRU 56
    IDCOL  = "submitter_id_modified",
    GRPCOL = "axis"
  ),
  TCGA = list(
    EXPR   = file.path(DATA_ROOT, "TCGA-LUAD/data_mrna_seq_v2_rsem.txt"), # RSEM (linear); see DATA_SOURCES #TCGA-LUAD
    LABEL  = file.path(DATA_ROOT, "TCGA-LUAD/TCGA_labels.csv"),
    IDCOL  = "Samples",
    GRPCOL = "axis",
    PATIENT_TRIM = TRUE
  )
)
OUT_DIR <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- Gene sets ----
## repstress, Takahashi 2022 (17 genes); POLD4/POLE4 enter with negative weight
REPSTRESS_POS <- c("AURKB","CCNA2","GINS1","LIG3","MTF2","ORC6","PRPS1","SRSF1",
                   "SUV39H1","TNPO2","GADD45G","POLA1","RFC5","RMI1","RRM1")
REPSTRESS_NEG <- c("POLD4","POLE4")
## oncoRS6, Guerrero Llobet 2022 (6 genes). The fallback CCDC167 is a different gene; it is not used if C8ORF33 is present
ONCORS6       <- c("NAT10","DDX27","ZNF48","C8ORF33","MOCS3","MPP6")
ONCORS6_ALIAS <- list(C8ORF33 = c("C8ORF33","CCDC167"))
## proliferation metagene (adjustment covariate; same set as the GSVA analysis)
PROLIF        <- c("MKI67","CCNB1","CDK1","TOP2A","E2F1","PCNA")

norm_id <- function(x) gsub("\\.", "-", toupper(trimws(as.character(x))))

## cohort-internal per-gene z; log2(x+1) first if data look linear
zscore_matrix <- function(mat) {
  if (suppressWarnings(max(mat, na.rm = TRUE)) > 50) mat <- log2(mat + 1)
  t(apply(mat, 1, function(v) {
    s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v)))
    (v - mean(v, na.rm = TRUE)) / s
  }))
}

## resolve a gene symbol to one present in the matrix, honouring aliases
resolve_gene <- function(g, present) {
  cand <- if (!is.null(ONCORS6_ALIAS[[g]])) ONCORS6_ALIAS[[g]] else g
  hit <- intersect(cand, present); if (length(hit)) hit[1] else NA_character_
}

## signature score = mean of per-gene z (negative-weight genes subtracted)
score_set <- function(Z, pos, neg = character(0)) {
  present <- rownames(Z)
  pos2 <- vapply(pos, resolve_gene, character(1), present = present); pos2 <- pos2[!is.na(pos2)]
  neg2 <- vapply(neg, resolve_gene, character(1), present = present); neg2 <- neg2[!is.na(neg2)]
  Zp <- Z[pos2, , drop = FALSE]
  if (length(neg2)) Zp <- rbind(Zp, -Z[neg2, , drop = FALSE])
  list(score = colMeans(Zp, na.rm = TRUE), n_used = nrow(Zp), n_pos = length(pos2), n_neg = length(neg2))
}

## rank-biserial effect size (DepHigh vs TRU); positive = higher in DepHigh
rank_biserial <- function(x, g) {
  w <- suppressWarnings(wilcox.test(x[g == "DepHigh"], x[g == "TRU"]))
  n1 <- sum(g == "DepHigh"); n2 <- sum(g == "TRU")
  2 * unname(w$statistic) / (n1 * n2) - 1
}

analyze_cohort <- function(name, cfg) {
  cat(sprintf("\n========== %s ==========\n", name))
  stopifnot(file.exists(cfg$EXPR), file.exists(cfg$LABEL))

  expr <- as.data.frame(fread(cfg$EXPR), check.names = FALSE)
  gcol <- names(expr)[1]
  expr <- expr[!duplicated(expr[[gcol]]) & !is.na(expr[[gcol]]), ]
  rownames(expr) <- toupper(expr[[gcol]]); expr[[gcol]] <- NULL
  drop_cols <- intersect(c("Entrez_Gene_Id","Entrez_Gene_ID","entrez_gene_id"), names(expr))
  if (length(drop_cols)) expr[drop_cols] <- NULL
  mat <- as.matrix(expr); storage.mode(mat) <- "double"
  colnames(mat) <- norm_id(colnames(mat))
  cat(sprintf("Expression: %d genes x %d samples\n", nrow(mat), ncol(mat)))

  lab <- as.data.frame(fread(cfg$LABEL), check.names = FALSE)
  stopifnot(cfg$IDCOL %in% names(lab), cfg$GRPCOL %in% names(lab))
  lab$.id <- norm_id(lab[[cfg$IDCOL]])
  raw <- toupper(as.character(lab[[cfg$GRPCOL]]))
  lab$.grp <- ifelse(raw %in% c("S3","S4","DEPHIGH"), "DepHigh",
              ifelse(raw %in% c("S5","TRU"), "TRU", NA))
  lab <- lab[!is.na(lab$.grp), c(".id",".grp")]

  ## TCGA expression columns are full barcodes; trim to patient level before join
  if (isTRUE(cfg$PATIENT_TRIM)) {
    trim3 <- function(x) sub("^(TCGA-[A-Z0-9]+-[A-Z0-9]+).*", "\\1", x)
    colnames(mat) <- trim3(colnames(mat))
    mat <- mat[, !duplicated(colnames(mat)), drop = FALSE]
    lab$.id <- trim3(lab$.id)
  }

  common <- intersect(colnames(mat), lab$.id)
  grp <- factor(lab$.grp[match(common, lab$.id)], levels = c("TRU","DepHigh"))
  cat(sprintf("Expression n labels: %d (DepHigh %d / TRU %d)\n",
              length(common), sum(grp == "DepHigh"), sum(grp == "TRU")))
  stopifnot(length(common) >= 20)
  mat <- mat[, common, drop = FALSE]

  Z <- zscore_matrix(mat)
  rs   <- score_set(Z, REPSTRESS_POS, REPSTRESS_NEG)
  onco <- score_set(Z, ONCORS6)
  prol <- score_set(Z, PROLIF)
  cat(sprintf("Genes used: repstress %d (+%d/-%d) | oncoRS6 %d | proliferation %d\n",
              rs$n_used, rs$n_pos, rs$n_neg, onco$n_used, prol$n_used))

  df <- data.frame(id = common, group = grp,
                   repstress = rs$score, oncoRS6 = onco$score, prolif = prol$score)

  one_sig <- function(sig) {
    x <- df[[sig]]
    p_raw <- suppressWarnings(wilcox.test(x ~ df$group))$p.value
    eff   <- rank_biserial(x, df$group)
    mdiff <- median(x[df$group == "DepHigh"], na.rm = TRUE) - median(x[df$group == "TRU"], na.rm = TRUE)
    if (sig == "prolif") {
      adj_beta <- NA_real_; adj_p <- NA_real_
    } else {
      fit <- lm(reformulate(c("group","prolif"), response = sig), data = df)
      cf  <- summary(fit)$coefficients
      rown<- grep("group", rownames(cf), value = TRUE)[1]
      adj_beta <- round(cf[rown,"Estimate"], 3); adj_p <- signif(cf[rown,"Pr(>|t|)"], 3)
    }
    data.frame(cohort = name, signature = sig,
               n_DepHigh = sum(df$group == "DepHigh"), n_TRU = sum(df$group == "TRU"),
               median_diff = round(mdiff, 3), rank_biserial = round(eff, 3),
               wilcox_p_raw = signif(p_raw, 3),
               adj_beta_group = adj_beta, adj_p_group = adj_p)
  }
  res <- rbind(one_sig("repstress"), one_sig("oncoRS6"), one_sig("prolif"))

  png(file.path(OUT_DIR, sprintf("repstress_%s_box.png", name)), width = 1400, height = 560, res = 140)
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (sig in c("repstress","oncoRS6")) {
    boxplot(df[[sig]] ~ df$group, col = c("#4f81bd","#c0504d"),
            xlab = "", ylab = paste0(sig, " (z-mean)"), main = sprintf("%s - %s", name, sig))
    rr <- res[res$signature == sig, ]
    mtext(sprintf("raw p=%.2g | adj p=%.2g", rr$wilcox_p_raw, rr$adj_p_group), 3, 0.2, cex = .8)
  }
  par(op); dev.off()

  list(res = res, perTumor = df)
}

all_res <- list(); all_pt <- list()
for (nm in names(COHORTS)) {
  out <- tryCatch(analyze_cohort(nm, COHORTS[[nm]]),
                  error = function(e) { message("  ", nm, " failed: ", conditionMessage(e)); NULL })
  if (!is.null(out)) { all_res[[nm]] <- out$res; all_pt[[nm]] <- data.frame(cohort = nm, out$perTumor) }
}

res_tab <- do.call(rbind, all_res)
print(res_tab, row.names = FALSE)
fwrite(res_tab, file.path(OUT_DIR, "repstress_results.csv"))
if (length(all_pt)) fwrite(do.call(rbind, all_pt), file.path(OUT_DIR, "repstress_perTumor.csv"))

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
