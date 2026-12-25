## ============================================================
## 07b_oncoPredict_ctrp2.R
## Drug-sensitivity arm - CTRP2 triangulation of replication-stress sensitivity
##
## Independent replication of the GDSC2 drug-sensitivity analysis using the CTRP2
## panel. Imputes CTRP2 sensitivity (calcPhenotype) for TCGA and CPTAC and ranks
## DepHigh vs TRU effect across drugs, focusing on replication-stress / DNA-damage
## / checkpoint / anti-mitotic agents; CDK4/6 inhibitors serve as a negative
## control. Effect size is the rank-biserial statistic (positive = more sensitive
## in DepHigh). Parallel to 07a; only the training panel differs.
##
## Input  : CTRP2 training expression (TPM) + response (.rds);
##          TCGA mRNA (RSEM) / CPTAC mRNA (log2 RPKM) + labels (axis)
##            Sources/versions: see DATA_SOURCES.md (#oncoPredict-training,
##            #TCGA-LUAD, #CPTAC-LUAD)
## Output : out/<cohort>/calcPhenotype_Output/DrugPredictions.csv,
##          DepHigh_vs_TRU_drug_effect.csv (per cohort)
## Role   : drug-sensitivity arm - CTRP2 triangulation
## Method : oncoPredict calcPhenotype (ridge; batchCorrect=standardize;
##          powerTransform; removeLowVaryingGenes=0.2); rank-biserial effect.
##          CTRP2 expression is TPM -> log2(x+1); CTRP2 response is not exp-ed
##          (ranking is invariant to monotone transforms). deterministic
## Deps   : BiocManager::install("oncoPredict"); install.packages("data.table")
## Run    : Rscript 07b_oncoPredict_ctrp2.R   (set DATA_ROOT below)
##          CTRP2 is large (545 drugs x ~51847 genes); if "protection stack
##          overflow" occurs, start R with --max-ppsize=500000 or set
##          options(expressions = 5e5).
## Env    : R 4.4.2, oncoPredict 1.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
suppressPackageStartupMessages({ library(oncoPredict); library(data.table) })

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT <- "SET_ME"
TRAIN_DIR <- file.path(DATA_ROOT, "oncoPredict/Training Data")
OUT_ROOT  <- "results/oncoPredict_ctrp2"
EXPR <- list(
  TCGA  = file.path(DATA_ROOT, "TCGA-LUAD/data_mrna_seq_v2_rsem.txt"),
  CPTAC = file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt"))
LAB  <- list(
  TCGA  = file.path(DATA_ROOT, "TCGA-LUAD/TCGA_labels.csv"),
  CPTAC = file.path(DATA_ROOT, "CPTAC-LUAD/CPTAC_labels.csv"))
COHORTS <- c("TCGA", "CPTAC")

## ---- CTRP2 training data (prefer a log2 version; otherwise log2 the TPM matrix) ----
ctrp_expr_file <- {
  cand <- c("CTRP2_Expr (TPM, log2(x+1) Transformed).rds",
            "CTRP2_Expr (TPM, not log transformed).rds",
            "CTRP2_Expr (RPKM, not log transformed).rds")
  hit <- cand[file.exists(file.path(TRAIN_DIR, cand))]
  if (!length(hit)) stop("No CTRP2_Expr*.rds under TRAIN_DIR; check DATA_ROOT.")
  hit[1]
}
cat("CTRP2 expression file:", ctrp_expr_file, "\n")
CTRP2_Expr <- readRDS(file.path(TRAIN_DIR, ctrp_expr_file))
CTRP2_Expr <- as.matrix(CTRP2_Expr); mode(CTRP2_Expr) <- "numeric"
if (!grepl("log2", ctrp_expr_file) || max(CTRP2_Expr, na.rm = TRUE) > 50) {
  CTRP2_Expr <- log2(CTRP2_Expr + 1)
}
CTRP2_Res <- readRDS(file.path(TRAIN_DIR, "CTRP2_Res.rds"))   # not exp-ed (ranking is monotone-invariant)
cat(sprintf("CTRP2 training: %d genes x %d cell lines; response %d cell lines x %d drugs\n",
            nrow(CTRP2_Expr), ncol(CTRP2_Expr), nrow(CTRP2_Res), ncol(CTRP2_Res)))

## ---- Test-expression loader (same as 07a) ----
load_expr <- function(path){
  df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  gcol <- intersect(c("Hugo_Symbol","Gene","gene","GeneSymbol","symbol"), names(df))[1]
  if (is.na(gcol)) { rn <- df[[1]]; df <- df[,-1,drop=FALSE] } else { rn <- df[[gcol]]; df[[gcol]] <- NULL }
  if ("Entrez_Gene_Id" %in% names(df)) df[["Entrez_Gene_Id"]] <- NULL
  m <- as.matrix(df); mode(m) <- "numeric"; rownames(m) <- rn
  m <- m[!is.na(rownames(m)) & rownames(m) != "", , drop=FALSE]
  if (any(duplicated(rownames(m)))) {
    m <- m[order(apply(m,1,var,na.rm=TRUE), decreasing=TRUE), , drop=FALSE]
    m <- m[!duplicated(rownames(m)), , drop=FALSE]
  }
  m <- m[rowSums(is.na(m)) == 0, , drop=FALSE]
  if (max(m, na.rm=TRUE) > 50) m <- log2(m + 1)
  cat(sprintf("  Test expression: %d genes x %d samples, range %.1f..%.1f\n", nrow(m), ncol(m), min(m), max(m)))
  m
}

## ---- Rank-biserial effect (positive = more sensitive in DepHigh) ----
rbc_sens <- function(x_dep, x_tru){
  w <- suppressWarnings(as.numeric(wilcox.test(x_dep, x_tru)$statistic))
  2 * (1 - w / (length(x_dep) * length(x_tru))) - 1
}

## replication-stress / DNA-damage / checkpoint / anti-mitotic keywords (CTRP names carry BRD codes)
RS_KEYWORDS <- c("ATR","AZD6738","ceralasertib","VE-821","VE-822","berzosertib","M6620",
                 "CHK1","CHEK1","AZD7762","MK-8776","SCH900776","prexasertib","LY2606368","rabusertib",
                 "WEE1","MK-1775","adavosertib","AZD1775",
                 "topotecan","SN-38","SN38","irinotecan","camptothecin","etoposide","teniposide",
                 "gemcitabine","cytarabine","clofarabine",
                 "paclitaxel","docetaxel","vinorelbine","vincristine","vinblastine",
                 "BI-2536","BI2536","GW843682","PLK1","alisertib","MLN8237","aurora","tozasertib","VX-680",
                 "olaparib","talazoparib","PARP","triptolide","actinomycin","mitomycin","cisplatin","carboplatin",
                 "doxorubicin","epirubicin")
CDK46 <- c("Palbociclib","Ribociclib","Abemaciclib","PD-0332991","LEE011")   # negative control

run_cohort <- function(cohort){
  cat(sprintf("\n##################### %s (CTRP2) #####################\n", cohort))
  expr <- load_expr(EXPR[[cohort]])
  lab  <- read.csv(LAB[[cohort]], stringsAsFactors = FALSE)
  if (cohort == "TCGA") { lab_id <- lab$Samples; norm_pred <- function(s) substr(s, 1, 12)
  } else { lab_id <- gsub("\\.","-", lab$submitter_id_modified); norm_pred <- function(s) gsub("\\.","-", s) }
  lab_axis <- lab$axis; names(lab_axis) <- lab_id

  out_dir <- file.path(OUT_ROOT, cohort); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  oldwd <- getwd(); on.exit(setwd(oldwd), add = TRUE); setwd(out_dir)
  calcPhenotype(trainingExprData = CTRP2_Expr, trainingPtype = CTRP2_Res, testExprData = expr,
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

  report <- function(d){
    x <- pred[[d]]; dep <- x[pred$axis=="DepHigh"]; tru <- x[pred$axis=="TRU"]
    p <- suppressWarnings(wilcox.test(dep, tru)$p.value)
    idx <- match(d, names(eff)); r <- as.numeric(eff[idx]); rank_pct <- 100*idx/length(eff)
    dir <- if (median(dep) < median(tru)) "more sensitive in DepHigh" else "more resistant in DepHigh"
    cat(sprintf("%-28s p=%.2g, effect r=%+.2f, rank top %.0f%%  -> %s\n", d, p, r, rank_pct, dir))
  }
  rs_cols  <- grep(paste(RS_KEYWORDS, collapse="|"), drug_cols, ignore.case = TRUE, value = TRUE)
  cdk_cols <- grep(paste(CDK46, collapse="|"), drug_cols, ignore.case = TRUE, value = TRUE)

  cat(sprintf("\nReplication-stress / DNA-damage / anti-mitotic (%d drugs matched), %s:\n", length(rs_cols), cohort))
  if (length(rs_cols)) invisible(lapply(rs_cols[order(match(rs_cols, names(eff)))], report)) else cat("(none matched; see Top list)\n")
  cat(sprintf("\nCDK4/6i negative control (%d), %s:\n", length(cdk_cols), cohort))
  if (length(cdk_cols)) invisible(lapply(cdk_cols, report)) else cat("(CTRP2 has no CDK4/6i)\n")
  cat(sprintf("\nTop 15 DepHigh-most-sensitive drugs of %d (%s):\n", length(eff), cohort))
  print(round(head(eff, 15), 2))

  fwrite(data.table(drug = names(eff), effect_r = as.numeric(eff)),
         file.path(out_dir, "DepHigh_vs_TRU_drug_effect.csv"))
}

for (co in COHORTS) run_cohort(co)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
