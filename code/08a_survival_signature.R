## ============================================================
## 08a_survival_signature.R
## Survival arm - density signature vs overall survival (internal + external)
##
## Evaluates the locked CT density score as an overall-survival predictor in the
## internal cohort (NSCLC-Radiogenomics) and an external cohort (Lung1), using a
## continuous Cox model (HR per +1 training SD; the score is frozen-standardised
## (raw-32.44)/8.91) and Harrell's C-index. Kaplan-Meier / log-rank use a frozen
## training-median cutpoint (0.1218), not an optimised cutpoint, to avoid
## small-sample cutpoint-optimisation bias. An external sensitivity analysis
## excludes LUNG1-089.
##
## Input  : surv_internal88.csv, surv_Lung1_51.csv (columns: id, score, time, event)
##            Sources/versions: see DATA_SOURCES.md (#NSCLC-Radiogenomics, #Lung1)
## Output : survival_signature_results.csv, per-cohort console summaries
## Role   : survival arm - density signature prognostic evaluation
## Method : continuous Cox (HR per +1 training SD); Harrell C-index; frozen-median
##          KM/log-rank. deterministic
## Deps   : install.packages("survival")
## Run    : Rscript 08a_survival_signature.R   (set DATA_ROOT below)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
suppressPackageStartupMessages(library(survival))

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"
TRAIN_MEDIAN <- 0.1218   # frozen cutpoint = median standardised score of the 84 training cases
OUT_DIR <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cohorts <- list(
  "internal_NSCLC-Radiogenomics" = file.path(DATA_ROOT, "NSCLC-Radiogenomics/surv_internal88.csv"),
  "external_Lung1"               = file.path(DATA_ROOT, "Lung1/surv_Lung1_51.csv")
)

analyze <- function(name, path) {
  if (!file.exists(path)) { cat(sprintf("\n[skip] %s: not found %s\n", name, path)); return(invisible()) }
  d <- read.csv(path)
  need <- c("score","time","event")
  if (!all(need %in% names(d))) { cat(sprintf("\n[skip] %s: missing %s\n", name,
        paste(setdiff(need, names(d)), collapse=","))); return(invisible()) }
  d <- d[!is.na(d$score) & !is.na(d$time) & !is.na(d$event) & d$time > 0, ]
  n  <- nrow(d); ev <- sum(d$event == 1)

  cox <- coxph(Surv(time, event) ~ score, data = d)
  s   <- summary(cox)
  hr  <- s$coefficients["score","exp(coef)"]
  ci  <- s$conf.int["score", c("lower .95","upper .95")]
  p   <- s$coefficients["score","Pr(>|z|)"]
  cc  <- concordance(cox); cidx <- cc$concordance; cidx_se <- sqrt(cc$var)

  grp <- factor(ifelse(d$score >= TRAIN_MEDIAN, "High", "Low"), levels = c("Low","High"))
  lr  <- survdiff(Surv(time, event) ~ grp, data = d)
  lr_p <- 1 - pchisq(lr$chisq, df = length(lr$n) - 1)
  km  <- survfit(Surv(time, event) ~ grp, data = d)
  med <- summary(km)$table[, "median"]
  nm_med <- function(x) ifelse(is.na(x), "not reached", as.character(round(x)))

  cat(sprintf("\n=== %s ===\n", name))
  cat(sprintf("n=%d, events=%d\n", n, ev))
  cat(sprintf("score: mean=%.2f, sd=%.2f, range %.2f..%.2f\n",
              mean(d$score), sd(d$score), min(d$score), max(d$score)))
  cat(sprintf("Continuous Cox: HR (per +1 training SD)=%.2f (95%% CI %.2f-%.2f), p=%.3g\n",
              hr, ci[1], ci[2], p))
  cat(sprintf("Harrell C-index=%.3f (SE %.3f)\n", cidx, cidx_se))
  cat(sprintf("Frozen-median KM: High n=%d / Low n=%d, log-rank p=%.3g\n",
              sum(grp=="High"), sum(grp=="Low"), lr_p))
  cat(sprintf("Median survival (days): Low=%s, High=%s\n", nm_med(med["grp=Low"]), nm_med(med["grp=High"])))

  data.frame(cohort=name, n=n, events=ev, HR=round(hr,3),
             CI_low=round(ci[1],3), CI_high=round(ci[2],3), p=signif(p,3),
             C_index=round(cidx,3), C_SE=round(cidx_se,3), logrank_p=signif(lr_p,3))
}

res <- list()
for (nm in names(cohorts)) res[[nm]] <- analyze(nm, cohorts[[nm]])

## external sensitivity analysis: exclude LUNG1-089
lp <- cohorts[["external_Lung1"]]; sens_row <- NULL
if (file.exists(lp)) {
  d <- read.csv(lp); d <- d[d$id != "LUNG1-089" & d$time > 0 & !is.na(d$score), ]
  if (nrow(d) > 0) {
    cox <- coxph(Surv(time, event) ~ score, data = d); s <- summary(cox)
    cat(sprintf("\n=== external_Lung1 sensitivity (exclude LUNG1-089, n=%d) ===\n", nrow(d)))
    cat(sprintf("Continuous Cox: HR=%.2f (95%% CI %.2f-%.2f), p=%.3g\n",
        s$coefficients["score","exp(coef)"], s$conf.int["score","lower .95"],
        s$conf.int["score","upper .95"], s$coefficients["score","Pr(>|z|)"]))
    sens_row <- data.frame(cohort="external_Lung1_excl_LUNG1-089", n=nrow(d), events=sum(d$event==1),
                    HR=round(s$coefficients["score","exp(coef)"],3),
                    CI_low=round(s$conf.int["score","lower .95"],3),
                    CI_high=round(s$conf.int["score","upper .95"],3),
                    p=signif(s$coefficients["score","Pr(>|z|)"],3),
                    C_index=NA, C_SE=NA, logrank_p=NA)
  }
}

rows <- Filter(Negate(is.null), lapply(res, function(x) x))
big  <- do.call(rbind, c(rows, list(sens_row)))
if (!is.null(big)) write.csv(big, file.path(OUT_DIR, "survival_signature_results.csv"), row.names = FALSE)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
