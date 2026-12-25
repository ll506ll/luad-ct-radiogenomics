## ============================================================
## 07a_oncoPredict_gdsc2.R
## Drug-sensitivity arm - GDSC2-imputed CDK4/6 inhibitor sensitivity
##
## Imputes GDSC2 drug sensitivity (calcPhenotype) for TCGA and CPTAC tumours and
## compares DepHigh vs TRU for CDK4/6 inhibitors, placing them within the whole-
## drug DepHigh-vs-TRU effect ranking as a specificity check. Effect size is the
## rank-biserial statistic (positive = more sensitive in DepHigh).
##
## Input  : GDSC2 training expression + response (.rds);
##          TCGA mRNA (RSEM) / CPTAC mRNA (log2 RPKM) + labels (axis)
##            Sources/versions: see DATA_SOURCES.md (#oncoPredict-training,
##            #TCGA-LUAD, #CPTAC-LUAD)
## Output : out/<cohort>/calcPhenotype_Output/DrugPredictions.csv (per cohort)
## Role   : drug-sensitivity arm - GDSC2 CDK4/6i sensitivity vs whole-drug ranking
## Method : oncoPredict calcPhenotype (ridge; batchCorrect=standardize;
##          powerTransform; removeLowVaryingGenes=0.2); rank-biserial effect. deterministic
## Deps   : BiocManager::install("oncoPredict"); install.packages("data.table")
## Run    : Rscript 07a_oncoPredict_gdsc2.R   (set DATA_ROOT below)
## Env    : R 4.4.2, oncoPredict 1.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
suppressPackageStartupMessages({ library(oncoPredict); library(data.table) })

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT <- "SET_ME"
TRAIN_DIR <- file.path(DATA_ROOT, "oncoPredict/Training Data")
OUT_ROOT  <- "results/oncoPredict_gdsc2"
EXPR <- list(
  TCGA  = file.path(DATA_ROOT, "TCGA-LUAD/data_mrna_seq_v2_rsem.txt"),
  CPTAC = file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt"))
LAB  <- list(
  TCGA  = file.path(DATA_ROOT, "TCGA-LUAD/TCGA_labels.csv"),      # Samples / axis
  CPTAC = file.path(DATA_ROOT, "CPTAC-LUAD/CPTAC_labels.csv"))    # submitter_id_modified / axis
COHORTS <- c("TCGA", "CPTAC")
CDK46   <- c("Palbociclib", "Ribociclib", "Abemaciclib")

## ---- Training data (read once) ----
GDSC2_Expr <- readRDS(file.path(TRAIN_DIR, "GDSC2_Expr (RMA Normalized and Log Transformed).rds"))
GDSC2_Res  <- exp(readRDS(file.path(TRAIN_DIR, "GDSC2_Res.rds")))   # stored as log(IC50); back to linear

## ---- Test-expression loader: genes x samples, de-duplicated, numeric, auto-log ----
load_expr <- function(path){
  df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  gcol <- intersect(c("Hugo_Symbol","Gene","gene","GeneSymbol","symbol"), names(df))[1]
  if (is.na(gcol)) { rn <- df[[1]]; df <- df[,-1,drop=FALSE] } else { rn <- df[[gcol]]; df[[gcol]] <- NULL }
  if ("Entrez_Gene_Id" %in% names(df)) df[["Entrez_Gene_Id"]] <- NULL
  m <- as.matrix(df); mode(m) <- "numeric"; rownames(m) <- rn
  m <- m[!is.na(rownames(m)) & rownames(m) != "", , drop=FALSE]
  if (any(duplicated(rownames(m)))) {                       # keep highest-variance row per symbol
    m <- m[order(apply(m,1,var,na.rm=TRUE), decreasing=TRUE), , drop=FALSE]
    m <- m[!duplicated(rownames(m)), , drop=FALSE]
  }
  m <- m[rowSums(is.na(m)) == 0, , drop=FALSE]
  if (max(m, na.rm=TRUE) > 50) m <- log2(m + 1)            # linear -> log2
  cat(sprintf("  Test expression: %d genes x %d samples, range %.1f..%.1f\n", nrow(m), ncol(m), min(m), max(m)))
  m
}

## ---- Rank-biserial effect (positive = more sensitive in DepHigh, i.e. lower IC50) ----
rbc_sens <- function(x_dep, x_tru){
  w <- suppressWarnings(as.numeric(wilcox.test(x_dep, x_tru)$statistic))
  2 * (1 - w / (length(x_dep) * length(x_tru))) - 1
}

run_cohort <- function(cohort){
  cat(sprintf("\n##################### %s #####################\n", cohort))
  expr <- load_expr(EXPR[[cohort]])
  lab  <- read.csv(LAB[[cohort]], stringsAsFactors = FALSE)
  if (cohort == "TCGA") {
    lab_id <- lab$Samples;                                norm_pred <- function(s) substr(s, 1, 12)
  } else {
    lab_id <- gsub("\\.","-", lab$submitter_id_modified); norm_pred <- function(s) gsub("\\.","-", s)
  }
  lab_axis <- lab$axis; names(lab_axis) <- lab_id

  out_dir <- file.path(OUT_ROOT, cohort); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  oldwd <- getwd(); on.exit(setwd(oldwd), add = TRUE); setwd(out_dir)
  calcPhenotype(trainingExprData = GDSC2_Expr, trainingPtype = GDSC2_Res, testExprData = expr,
                batchCorrect = "standardize", powerTransformPhenotype = TRUE,
                removeLowVaryingGenes = 0.2, removeLowVaringGenesFrom = "rawData",
                minNumSamples = 10, printOutput = TRUE)
  setwd(oldwd)

  pred <- fread(file.path(out_dir, "calcPhenotype_Output", "DrugPredictions.csv"), data.table = FALSE)
  colnames(pred)[1] <- "sample"
  pred$key  <- norm_pred(pred$sample); pred$axis <- lab_axis[pred$key]
  pred <- pred[pred$axis %in% c("DepHigh","TRU"), ]
  cat(sprintf("\nMatched to labels: %d (DepHigh %d / TRU %d)\n",
              nrow(pred), sum(pred$axis=="DepHigh"), sum(pred$axis=="TRU")))
  if (nrow(pred) < 10) { cat("  too few matched; skipping\n"); return(invisible()) }

  drug_cols <- setdiff(colnames(pred), c("sample","key","axis"))
  eff <- sapply(drug_cols, function(d) rbc_sens(pred[[d]][pred$axis=="DepHigh"],
                                                pred[[d]][pred$axis=="TRU"]))
  eff <- sort(eff, decreasing = TRUE)

  cdk_cols <- grep(paste(CDK46, collapse="|"), drug_cols, ignore.case = TRUE, value = TRUE)
  cat(sprintf("\nCDK4/6 inhibitors found: %s\n", if (length(cdk_cols)) paste(cdk_cols, collapse=", ") else "(none)"))
  cat(sprintf("CDK4/6i predicted IC50, DepHigh vs TRU (%s):\n", cohort))
  for (d in cdk_cols) {
    x <- pred[[d]]; dep <- x[pred$axis=="DepHigh"]; tru <- x[pred$axis=="TRU"]
    p <- suppressWarnings(wilcox.test(dep, tru)$p.value)
    idx <- match(d, names(eff)); r <- as.numeric(eff[idx]); rank_pct <- 100 * idx / length(eff)
    dir <- if (median(dep) < median(tru)) "more sensitive in DepHigh" else "more resistant in DepHigh"
    cat(sprintf("%-16s median IC50 Dep=%.3f / TRU=%.3f, Wilcoxon p=%.3g, effect r=%.2f, rank top %.0f%%  -> %s\n",
                d, median(dep), median(tru), p, r, rank_pct, dir))
  }
  cat(sprintf("\nTop 8 DepHigh-most-sensitive drugs of %d (%s):\n", length(eff), cohort))
  print(round(head(eff, 8), 2))

  fwrite(data.table(drug = names(eff), effect_r = as.numeric(eff)),
         file.path(out_dir, "DepHigh_vs_TRU_drug_effect.csv"))
}

for (co in COHORTS) run_cohort(co)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
