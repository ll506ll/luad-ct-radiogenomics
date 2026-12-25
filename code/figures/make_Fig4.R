## make_Fig4.R  -- Fig 4: predicted vulnerabilities and survival
suppressPackageStartupMessages(library(survival))
## ---- shared settings ----
## Run from the repository root: inputs are read from results/ and figures are written to figures/ (override with FIG_IN, FIG_OUT).
FIG_IN  <- Sys.getenv("FIG_IN", "results")
OUT_DIR <- Sys.getenv("FIG_OUT", "figures"); dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
src <- function(p) if (nzchar(FIG_IN)) file.path(FIG_IN, basename(p)) else p
BLUE <- "#3B6B88"; ORANGE <- "#E3A27E"; DKOR <- "#B4562A"; RED <- "#A33A3A"; GREY <- "grey45"
## width 7.2 in = double column; 600 dpi LZW TIFF for submission, PDF for editing
save_fig <- function(name, w, h, f) {
  tiff(file.path(OUT_DIR, paste0(name, ".tif")), width = w, height = h, units = "in", res = 600, compression = "lzw", type = "cairo"); f(); dev.off()
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); f(); dev.off()
  cat("Wrote", name, "\n")
}
base_par <- function(...) par(mar = c(3.8, 4.9, 1.8, 0.6), mgp = c(2.6, 0.6, 0), tcl = -0.3, las = 1, bty = "l",
                              cex = 0.72, cex.axis = 0.95, cex.lab = 1, ...)
letter <- function(l) mtext(l, side = 3, line = 0.4, at = grconvertX(0.015, "nfc", "user"), adj = 0, font = 2, cex = 0.95)
RR <- "results"
drug <- read.csv(src(file.path(RR, "drug/drug_mechanism_panel.csv"))); dep <- read.csv(src(file.path(RR, "drug/depmap_dependency_results.csv")))
s <- read.csv(src("results/surv_Lung1_51.csv")); s <- s[is.finite(s$score) & is.finite(s$time) & s$time > 0, ]
TRAIN_MEDIAN <- 0.1218
W <- c("ATR", "Chk1", "Wee1", "Taxane", "CDK4/6i"); d <- drug[drug$cohort == "TCGA" & drug$class %in% W, ]
## CTRP2 lists drug combinations such as "BRD9876:MK-1775 (4:1 mol/mol)"; keep single agents only, as in Table S4
combo <- apply(d, 1, function(x) any(grepl(":", x, fixed = TRUE))); cat("Combinations removed:", sum(combo), "\n"); d <- d[!combo, ]
print(d[order(match(d$class, W), d$db), ], row.names = FALSE)   # check the drugs that enter panel A
draw <- function() {
  layout(matrix(1:3, 1), widths = c(1.1, 1.05, 1.15)); base_par()
  plot(NA, xlim = c(0.5, 5.5), ylim = c(-0.45, 1.05), xaxt = "n", xlab = "", ylab = "Rank-biserial effect size (TCGA)")
  abline(h = 0, col = GREY); axis(1, 1:5, c(W[1:4], "CDK4/6"), tick = FALSE, line = -0.2, las = 2, cex.axis = 0.9)
  for (j in 1:5) for (k in 1:2) {
    v <- sort(d$rbc_r[d$class == W[j] & d$db == c("GDSC2", "CTRP2")[k]]); x <- j + c(-0.18, 0.18)[k]
    if (!length(v)) text(x, 0.03, "n/a", srt = 90, adj = 0, cex = 0.85, col = GREY)
    else points(x + (seq_along(v) - mean(seq_along(v))) * min(0.06, 0.25 / length(v)), v, pch = c(21, 24)[k], bg = c(BLUE, ORANGE)[k], cex = 1.15)
  }
  legend("topright", bty = "n", pch = c(21, 24), pt.bg = c(BLUE, ORANGE), legend = c("GDSC2", "CTRP2"), cex = 0.95, horiz = TRUE); letter("A")

  G <- c("ATR", "CHEK1", "WEE1", "CHEK2", "CDK4", "CDK6", "CCND1"); i <- match(G, dep$gene); rho <- dep$rho[i]; p <- dep$p_cor[i]
  b <- barplot(rho, col = c(rep(BLUE, 3), "#9DB8C9", rep("grey80", 3)), ylim = c(-0.42, 0.2), ylab = "Spearman \u03c1, gene effect\nvs proliferation (n = 51)")
  axis(1, b, G, font = 3, tick = FALSE, las = 2, line = -0.6, cex.axis = 0.9); abline(h = 0, col = GREY)
  text(b, pmin(rho, 0), ifelse(p < 0.05, "*", ""), pos = 1, offset = 0.3, cex = 1.3)
  legend("topleft", bty = "n", fill = c(BLUE, "#9DB8C9", "grey80"), legend = c("Pre-specified checkpoint", "Not pre-specified", "CDK4/6 control"), cex = 0.88); letter("B")

  g <- factor(ifelse(s$score >= TRAIN_MEDIAN, "High", "Low"), c("Low", "High")); S <- Surv(s$time / 365.25 * 12, s$event); fit <- survfit(S ~ g)
  cx <- summary(coxph(S ~ s$score)); lr <- survdiff(S ~ g); lp <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  par(mar = c(6.2, 4.9, 1.8, 0.6)); tk <- seq(0, 144, 36)
  plot(fit, col = c(BLUE, DKOR), lty = c(1, 5), lwd = 1.8, mark.time = TRUE, xaxt = "n", xlim = c(0, 144), xlab = "Time (months)", ylab = "Overall survival"); axis(1, tk)
  legend("topright", bty = "n", cex = 0.92, legend = c(sprintf("HR %.2f (%.2f\u2013%.2f)", cx$conf.int[1], cx$conf.int[3], cx$conf.int[4]), sprintf("Cox p = %.2f", cx$coefficients[1, 5]), sprintf("Log-rank p = %.2f", lp)))
  legend(20, 0.62, bty = "n", cex = 0.92, lwd = 1.8, lty = c(1, 5), col = c(BLUE, DKOR), legend = c("Low density", "High density"))
  nr <- sapply(levels(g), function(l) sapply(tk, function(t) sum(s$time[g == l] / 365.25 * 12 >= t)))
  mtext("At risk", 1, 3.5, at = -8, adj = 1, cex = 0.62); for (k in 1:2) { mtext(levels(g)[k], 1, 3.5 + k * 0.85, at = -8, adj = 1, cex = 0.62, col = c(BLUE, DKOR)[k]); mtext(nr[, k], 1, 3.5 + k * 0.85, at = tk, cex = 0.62) }
  letter("C")
}
save_fig("Fig4_vulnerability_survival", 7.2, 3.0, draw)
