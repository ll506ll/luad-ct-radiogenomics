## ============================================================
## 08b_survival_adjusted.R
## Survival arm - stage-adjusted robustness (external Lung1)
##
## Robustness check for the density score as a prognostic factor: in the external
## Lung1 cohort, fits a multivariable Cox model (score + ordinal stage) to test
## whether the score carries independent prognostic information after adjusting
## for stage. A stage-only univariable Cox is reported for context.
##
## Input  : surv_Lung1_51.csv (id, score, time, event) + Lung1 clinical table (stage)
##            Sources/versions: see DATA_SOURCES.md (#Lung1)
## Output : survival_adjusted_results.csv, console summaries
## Role   : survival arm - stage-adjusted robustness
## Method : ordinal stage mapping; univariable and multivariable Cox. deterministic
## Deps   : install.packages("survival")
## Run    : Rscript 08b_survival_adjusted.R   (set DATA_ROOT below)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
suppressPackageStartupMessages(library(survival))

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"
SURV_CSV <- file.path(DATA_ROOT, "Lung1/surv_Lung1_51.csv")
CLIN_CSV <- file.path(DATA_ROOT, "Lung1/NSCLC-Radiomics-Lung1.clinical-version3-Oct-2019.csv")
OUT_DIR  <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

s <- read.csv(SURV_CSV)
c <- read.csv(CLIN_CSV)

## locate PatientID and Overall-stage columns
pid_col   <- names(c)[grepl("patient.?id", names(c), ignore.case=TRUE)][1]
stage_col <- names(c)[grepl("overall", names(c), ignore.case=TRUE) & grepl("stage", names(c), ignore.case=TRUE)][1]
cat("Columns: PatientID =", pid_col, "; stage =", stage_col, "\n")
cat("Raw stage values:", paste(sort(unique(as.character(c[[stage_col]]))), collapse=" / "), "\n")

## Roman-numeral stage -> ordinal 1..4 (IIIa/IIIb -> 3, IV -> 4)
to_ord <- function(x){
  r <- toupper(sub("^\\s*([IVX]+).*$", "\\1", as.character(x)))
  as.numeric(c(I=1, II=2, III=3, IV=4)[r])
}
c$stage_ord <- to_ord(c[[stage_col]])

c2 <- data.frame(id = as.character(c[[pid_col]]), stage_ord = c$stage_ord)
d  <- merge(s, c2, by = "id")
d  <- d[!is.na(d$score) & !is.na(d$time) & d$time > 0, ]
cat(sprintf("\nMerged n=%d, events=%d, stage available n=%d\n",
            nrow(d), sum(d$event==1), sum(!is.na(d$stage_ord))))
cat("Stage ordinal distribution:\n"); print(table(d$stage_ord, useNA="ifany"))

dd <- d[!is.na(d$stage_ord), ]

## 1) stage univariable (context / model validity in this cohort)
cox_st <- coxph(Surv(time, event) ~ stage_ord, data = dd); ss <- summary(cox_st)
cat(sprintf("\n=== Stage univariable Cox (n=%d) ===\n", nrow(dd)))
cat(sprintf("stage HR (per +1 stage)=%.2f (95%% CI %.2f-%.2f), p=%.3g\n",
    ss$coef["stage_ord","exp(coef)"], ss$conf.int["stage_ord","lower .95"],
    ss$conf.int["stage_ord","upper .95"], ss$coef["stage_ord","Pr(>|z|)"]))

## 2) multivariable: score + stage
cox_mv <- coxph(Surv(time, event) ~ score + stage_ord, data = dd); sm <- summary(cox_mv)
cat(sprintf("\n=== Multivariable Cox: score + stage (n=%d, events=%d) ===\n", nrow(dd), sum(dd$event==1)))
cat(sprintf("adjusted score HR=%.2f (95%% CI %.2f-%.2f), p=%.3g\n",
    sm$coef["score","exp(coef)"], sm$conf.int["score","lower .95"],
    sm$conf.int["score","upper .95"], sm$coef["score","Pr(>|z|)"]))
cat(sprintf("adjusted stage HR=%.2f (95%% CI %.2f-%.2f), p=%.3g\n",
    sm$coef["stage_ord","exp(coef)"], sm$conf.int["stage_ord","lower .95"],
    sm$conf.int["stage_ord","upper .95"], sm$coef["stage_ord","Pr(>|z|)"]))
cat(sprintf("model C-index=%.3f\n", concordance(cox_mv)$concordance))

out <- rbind(
  data.frame(model="stage_univariable", term="stage_ord", n=nrow(dd),
             HR=round(ss$coef["stage_ord","exp(coef)"],3),
             CI_low=round(ss$conf.int["stage_ord","lower .95"],3),
             CI_high=round(ss$conf.int["stage_ord","upper .95"],3),
             p=signif(ss$coef["stage_ord","Pr(>|z|)"],3)),
  data.frame(model="multivariable_score+stage", term="score", n=nrow(dd),
             HR=round(sm$coef["score","exp(coef)"],3),
             CI_low=round(sm$conf.int["score","lower .95"],3),
             CI_high=round(sm$conf.int["score","upper .95"],3),
             p=signif(sm$coef["score","Pr(>|z|)"],3)),
  data.frame(model="multivariable_score+stage", term="stage_ord", n=nrow(dd),
             HR=round(sm$coef["stage_ord","exp(coef)"],3),
             CI_low=round(sm$conf.int["stage_ord","lower .95"],3),
             CI_high=round(sm$conf.int["stage_ord","upper .95"],3),
             p=signif(sm$coef["stage_ord","Pr(>|z|)"],3))
)
write.csv(out, file.path(OUT_DIR, "survival_adjusted_results.csv"), row.names = FALSE)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
