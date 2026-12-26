# internal_survival_m_stage.R
# Post hoc sensitivity analysis of the internal survival cohort: N and M categories of the 88 patients,
# and the Cox model of the density score after exclusion of patients with M1 disease.
# Input : results/surv_internal88.csv; results/modeling_table_88.csv;
#         DATA_ROOT/NSCLC-Radiogenomics/NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv
# Output: results/additional/internal_survival_excluding_M1.csv
library(survival)
ROOT <- Sys.getenv("DATA_ROOT", "SET_ME")
s <- read.csv("results/surv_internal88.csv")
m <- read.csv("results/modeling_table_88.csv")
cl <- read.csv(file.path(ROOT, "NSCLC-Radiogenomics", "NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv"), check.names = FALSE)
i <- match(s$id, cl[["Case ID"]])
s$N <- cl[["Pathological N stage"]][i]
s$M <- cl[["Pathological M stage"]][i]
on_axis <- s$id %in% m$PatientID[m$label %in% c("DepHigh", "TRU")]
cat("N category, all 88:\n"); print(table(s$N, useNA = "ifany"))
cat("M category, all 88:\n"); print(table(s$M, useNA = "ifany"))
cat("N and M category, 84 used for classification:\n"); print(table(s$N[on_axis])); print(table(s$M[on_axis]))
k <- s[s$M == "M0", ]
f <- summary(coxph(Surv(time, event) ~ score, data = k))
out <- data.frame(cohort = "internal, M1 excluded", n = f$n, events = f$nevent, HR = f$conf.int[1], CI_low = f$conf.int[3],
                  CI_high = f$conf.int[4], p = f$coefficients[5])
print(out)
write.csv(out, "results/additional/internal_survival_excluding_M1.csv", row.names = FALSE)
