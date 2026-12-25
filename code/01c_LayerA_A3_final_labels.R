## ============================================================
## 01c_LayerA_A3_final_labels.R
## Label upstream - finalize binary labels + confidence / inclusion flags
##
## Continuation of A2 (01b): consumes the in-session data.frame g88 (A2 output:
## per-sample SSP projection with columns Sample, pred, axis, margin) and derives
## the final binary label table (DepHigh/TRU), a low-confidence flag, and a
## primary-inclusion flag (S1/S2 dropped from the binary axis).
##
## Input  : g88 (produced by 01b in the same session)
## Output : A3_final_labels_88.csv (full 88-row label table; intermediate)
## Role   : label upstream - final label table and inclusion flags
## Method : low-confidence = margin < 0.10; primary axis = {DepHigh, TRU}. deterministic
## Deps   : data.table (loaded by 01b)
## Run    : run after 01b in the same R session
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

## ---- 1. Flags ----
g88$lowconf         <- g88$margin < 0.10                  ## low-confidence call
g88$include_primary <- g88$axis %in% c("DepHigh", "TRU")  ## S1/S2 off binary axis -> drop from primary
g88$label           <- ifelse(g88$include_primary, g88$axis, NA)

## ---- 2. Report ----
cat("=== Label composition ===\n")
print(table(axis = g88$axis, lowconf = g88$lowconf))
cat("\nPrimary cohort (S1/S2 excluded):", sum(g88$include_primary),
    "| DepHigh:", sum(g88$label == "DepHigh", na.rm = TRUE),
    "TRU:",       sum(g88$label == "TRU",     na.rm = TRUE), "\n")
cat("Low-confidence within primary:", sum(g88$include_primary & g88$lowconf),
    "(reserved for sensitivity-analysis exclusion)\n")

## ---- 3. Export ----
out <- g88[, c("Sample", "pred", "axis", "margin", "lowconf", "label", "include_primary")]
fwrite(out, "A3_final_labels_88.csv")
