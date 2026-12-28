## ============================================================
## 07c_depmap_dependency.R
## Dependency arm - proliferation vs CRISPR gene dependency (DepMap LUAD)
##
## In DepMap LUAD cell lines, correlates a proliferation expression score with
## CRISPR gene-effect for replication-stress / checkpoint genes (WEE1, ATR,
## CHEK1, CHEK2) and for CDK4/6-cyclinD1 (CDK4, CDK6, CCND1), plus reference
## genes. rho < 0 indicates that higher proliferation tracks with greater
## dependency on the gene. A composite of WEE1, ATR, and CHEK1 (mean gene effect,
## not standardised) was added after the single-gene results were seen (post hoc,
## exploratory; Supplementary Methods S10).
##
## Input  : DepMap CRISPRGeneEffect.csv, expression TPM matrix, Model.csv
##            Sources/version (release): see DATA_SOURCES.md (#DepMap)
## Output : depmap_dependency_results.csv
## Role   : dependency arm - proliferation-linked CRISPR dependency
## Method : proliferation z-score; Spearman correlation with gene-effect;
##          high/low-proliferation median split (Wilcoxon). deterministic
## Deps   : install.packages("data.table")
## Run    : Rscript 07c_depmap_dependency.R   (set DATA_ROOT below)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md (record the
##          DepMap release used).
## ============================================================
suppressPackageStartupMessages(library(data.table))

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"
DEPMAP_DIR  <- file.path(DATA_ROOT, "DepMap")            # single release; record it in DATA_SOURCES.md
GE_FILE     <- file.path(DEPMAP_DIR, "CRISPRGeneEffect.csv")
EXP_FILE    <- file.path(DEPMAP_DIR, "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
MODEL_FILE  <- file.path(DEPMAP_DIR, "Model.csv")
OUT_DIR     <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PROLIF    <- c("MKI67","PCNA","CCNB1","E2F1","TOP2A","CDK1","BUB1","CCNA2","CDC20","AURKA")
REPSTRESS <- c("WEE1","ATR","CHEK1","CHEK2")
CDK46     <- c("CDK4","CDK6","CCND1")
CONTEXT   <- c("CDK2","CCNE1","RB1","MYC")
COMPOSITE <- c("WEE1","ATR","CHEK1")                       # post hoc

strip_sym <- function(x) sub(" \\(.*$", "", x)             # "GENE (1234)" -> "GENE"

## ---- Model: LUAD cell lines ----
model <- fread(MODEL_FILE)
dis_col  <- intersect(c("OncotreePrimaryDisease","primary_disease"), names(model))[1]
code_col <- intersect(c("OncotreeCode","oncotree_code"), names(model))[1]
id_col   <- intersect(c("ModelID","depmap_id","DepMap_ID"), names(model))[1]
luad_ids <- model[[id_col]][
  (code_col %in% names(model) & grepl("^LUAD$", model[[code_col]], ignore.case=TRUE)) |
  (dis_col  %in% names(model) & grepl("Lung Adenocarcinoma", model[[dis_col]], ignore.case=TRUE))]
luad_ids <- unique(na.omit(luad_ids))
cat(sprintf("LUAD cell lines in Model: %d\n", length(luad_ids)))

## ---- Gene-effect ----
ge <- fread(GE_FILE); setnames(ge, 1, "ModelID")
gem <- as.matrix(ge[,-1]); rownames(gem) <- ge$ModelID; colnames(gem) <- strip_sym(colnames(gem))

## composite: unweighted mean of the gene-effect scores; NA if any of the three is missing
stopifnot(all(COMPOSITE %in% colnames(gem)))
gem <- cbind(gem, WEE1_ATR_CHEK1_mean = rowMeans(gem[, COMPOSITE]))

## ---- Expression ----
ex <- fread(EXP_FILE); setnames(ex, 1, "ModelID")
exm <- as.matrix(ex[,-1]); rownames(exm) <- ex$ModelID; colnames(exm) <- strip_sym(colnames(exm))

## ---- Intersection ----
common <- Reduce(intersect, list(luad_ids, rownames(gem), rownames(exm)))
cat(sprintf("LUAD n gene-effect n expression = %d lines\n", length(common)))
if (length(common) < 15) stop("Too few usable LUAD cell lines; check Model columns/IDs.")

## ---- Proliferation score: mean z of proliferation genes ----
pg <- intersect(PROLIF, colnames(exm))
Ez <- scale(exm[common, pg, drop=FALSE])
prolif <- rowMeans(Ez, na.rm=TRUE)
cat(sprintf("Proliferation score uses %d/%d genes: %s\n", length(pg), length(PROLIF), paste(pg, collapse=",")))

## ---- Correlation + high/low median split ----
hi <- prolif >= median(prolif); lo <- !hi
one <- function(g){
  if (!g %in% colnames(gem)) return(NULL)
  y <- gem[common, g]; ok <- is.finite(y) & is.finite(prolif)
  ct <- suppressWarnings(cor.test(prolif[ok], y[ok], method="spearman"))
  wp <- suppressWarnings(wilcox.test(y[hi], y[lo])$p.value)
  data.frame(gene=g, rho=unname(ct$estimate), p_cor=ct$p.value,
             ge_hi=median(y[hi], na.rm=TRUE), ge_lo=median(y[lo], na.rm=TRUE), p_split=wp)
}
report <- function(genes, label){
  cat(sprintf("\n%s\n", label))
  cat(sprintf("%-7s %6s %9s %8s %8s %9s\n","gene","rho","p_cor","ge_hi","ge_lo","p_split"))
  for (g in genes){ r <- one(g); if (is.null(r)) { cat(sprintf("%-7s (not in table)\n", g)); next }
    cat(sprintf("%-7s %+6.2f %9.3g %8.2f %8.2f %9.3g\n", r$gene, r$rho, r$p_cor, r$ge_hi, r$ge_lo, r$p_split)) }
}
report(REPSTRESS, "Replication stress / checkpoint: WEE1 / ATR / CHEK1 / CHEK2")
report(CDK46,     "CDK4/6-cyclinD1: CDK4 / CDK6 / CCND1")
report(CONTEXT,   "Reference: CDK2 / CCNE1 / RB1 / MYC")

cmp <- one("WEE1_ATR_CHEK1_mean")
cat(sprintf("\nPost hoc composite, mean of WEE1 / ATR / CHEK1: rho %+.2f, p %.3g; median split p %.3g\n", cmp$rho, cmp$p_cor, cmp$p_split))

res_all <- do.call(rbind, lapply(c(REPSTRESS, CDK46, CONTEXT, "WEE1_ATR_CHEK1_mean"), one))
if (!is.null(res_all)) fwrite(res_all, file.path(OUT_DIR, "depmap_dependency_results.csv"))

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
