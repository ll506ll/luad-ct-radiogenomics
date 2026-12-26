## ============================================================
## 03f_calibration_dca.R
## Imaging arm - calibration and decision-curve analysis of the classifier
##
## Assesses probability calibration and clinical net benefit of the locked
## classifier using its cross-validated out-of-fold predictions. Calibration is
## summarised by the calibration slope and intercept (weak/Cox calibration) and
## the Brier score; a calibration curve (loess) is plotted. Decision-curve
## analysis reports net benefit across threshold probabilities against the
## treat-all and treat-none references.
##
## Input  : calibrated_oof_per_patient.csv (from 03c; columns: PatientID, y, p_cal_oof)
##            CV-OOF Platt-calibrated probabilities; y=1 DepHigh, 0 TRU
## Output : calibration_metrics.csv, calibration_curve.png,
##          decision_curve.csv, decision_curve.png
## Role   : imaging arm - calibration and decision-curve analysis
## Method : calibration slope/intercept via logistic regression of y on logit(p);
##          Brier score; loess calibration curve; net benefit
##          NB(pt) = TP/n - FP/n * pt/(1-pt). deterministic
## Deps   : base R (stats, graphics)
## Run    : Rscript 03f_calibration_dca.R   (run in the folder holding the 03b output)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

INFILE  <- "calibrated_oof_per_patient.csv"   # from 03c (CV-OOF Platt-calibrated)
OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(INFILE))
d <- read.csv(INFILE)
stopifnot(all(c("y", "p_cal_oof") %in% names(d)))
y <- as.integer(d$y)
p <- as.numeric(d$p_cal_oof)
ok <- is.finite(p) & y %in% c(0L, 1L)
y <- y[ok]; p <- p[ok]
n <- length(y)
cat(sprintf("n=%d, events=%d, predicted-risk range %.3f..%.3f\n", n, sum(y == 1), min(p), max(p)))

## ---- Calibration slope / intercept (weak calibration) ----
## logit(p), clipped to avoid +/-Inf at 0/1
eps <- 1e-6
lp  <- qlogis(pmin(pmax(p, eps), 1 - eps))
## slope: logistic regression y ~ lp (ideal slope = 1)
fit_slope <- glm(y ~ lp, family = binomial())
slope <- unname(coef(fit_slope)["lp"])
## intercept (calibration-in-the-large): y ~ offset(lp), ideal intercept = 0
fit_int <- glm(y ~ 1, offset = lp, family = binomial())
intercept <- unname(coef(fit_int)[1])
brier <- mean((p - y)^2)

cal <- data.frame(metric = c("calibration_slope", "calibration_intercept", "Brier_score", "n", "events"),
                  value  = c(round(slope, 3), round(intercept, 3), round(brier, 4), n, sum(y == 1)))
cat("\n=== Calibration ===\n"); print(cal, row.names = FALSE)
write.csv(cal, file.path(OUT_DIR, "calibration_metrics.csv"), row.names = FALSE)

## ---- Calibration curve (loess: observed vs predicted) ----
o <- order(p)
lo <- suppressWarnings(loess(y ~ p, span = 0.9, degree = 1))
grid <- seq(min(p), max(p), length.out = 100)
obs  <- pmin(pmax(predict(lo, newdata = data.frame(p = grid)), 0), 1)
png(file.path(OUT_DIR, "calibration_curve.png"), width = 1200, height = 1100, res = 150)
plot(grid, obs, type = "l", lwd = 2, col = "#2c6fbb",
     xlim = c(0, 1), ylim = c(0, 1), xlab = "Predicted probability", ylab = "Observed frequency",
     main = "Calibration curve (calibrated OOF)")
abline(0, 1, lty = 2, col = "grey50")
rug(p[y == 1], side = 3, col = "#c0504d"); rug(p[y == 0], side = 1, col = "#4f81bd")
legend("topleft", bty = "n",
       legend = sprintf("slope=%.2f  intercept=%.2f  Brier=%.3f", slope, intercept, brier))
dev.off()

## ---- Decision-curve analysis (net benefit) ----
prev <- mean(y)
pts  <- seq(0.01, 0.50, by = 0.01)   # clinically relevant range; predicted risk maxes ~0.87
nb_model <- sapply(pts, function(pt){
  pred_pos <- p >= pt
  tp <- sum(pred_pos & y == 1); fp <- sum(pred_pos & y == 0)
  tp / n - fp / n * (pt / (1 - pt))
})
nb_all <- sapply(pts, function(pt) prev - (1 - prev) * (pt / (1 - pt)))   # treat-all
nb_none <- rep(0, length(pts))                                            # treat-none

## non-radiomics baseline (mean CT attenuation), ARISE rec. 12
BASE <- "baseline_oof_per_patient.csv"   # from 03h (mean-HU CV-OOF calibrated prob)
nb_base <- NULL
if (file.exists(BASE)) {
  b <- read.csv(BASE)
  if (all(c("y","p_meanHU") %in% names(b))) {
    yb <- as.integer(b$y); pb <- as.numeric(b$p_meanHU); okb <- is.finite(pb) & yb %in% c(0L,1L)
    yb <- yb[okb]; pb <- pb[okb]; nb <- length(yb)
    nb_base <- sapply(pts, function(pt){ pos <- pb >= pt; sum(pos & yb==1)/nb - sum(pos & yb==0)/nb*(pt/(1-pt)) })
  }
}

dca <- data.frame(threshold = pts,
                  net_benefit_model = round(nb_model, 4),
                  net_benefit_meanHU = if (!is.null(nb_base)) round(nb_base,4) else NA,
                  net_benefit_all   = round(nb_all, 4),
                  net_benefit_none  = nb_none)
write.csv(dca, file.path(OUT_DIR, "decision_curve.csv"), row.names = FALSE)

png(file.path(OUT_DIR, "decision_curve.png"), width = 1300, height = 1000, res = 150)
ylim <- c(min(-0.02, min(nb_model)), max(nb_model, nb_all))
plot(pts, nb_model, type = "l", lwd = 2, col = "#2c6fbb", ylim = ylim,
     xlab = "Threshold probability", ylab = "Net benefit", main = "Decision curve (calibrated OOF)")
if (!is.null(nb_base)) lines(pts, nb_base, lwd = 2, col = "#e08214", lty = 1)
lines(pts, nb_all, lwd = 1.5, col = "grey40", lty = 2)
lines(pts, nb_none, lwd = 1.5, col = "grey70", lty = 3)
if (!is.null(nb_base)) {
  legend("topright", bty = "n", lwd = c(2,2,1.5,1.5), lty = c(1,1,2,3),
         col = c("#2c6fbb","#e08214","grey40","grey70"),
         legend = c("L1 model, locked penalty","Mean attenuation","Treat all","Treat none"))
} else {
  legend("topright", bty = "n", lwd = c(2, 1.5, 1.5), lty = c(1, 2, 3),
         col = c("#2c6fbb", "grey40", "grey70"), legend = c("Model", "Treat all", "Treat none"))
}
dev.off()

cat(sprintf("\nWrote calibration_metrics.csv / calibration_curve.png / decision_curve.csv / decision_curve.png to %s\n", OUT_DIR))

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
