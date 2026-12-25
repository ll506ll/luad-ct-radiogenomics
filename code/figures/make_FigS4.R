## make_FigS4.R  -- Fig S4: single-cell and spatial context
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
comp <- read.csv(src(file.path(RR, "GSE131907_sc/sc_compartment_proliferation.csv")))
corr <- read.csv(src(file.path(RR, "spatial_EMTAB13530/spatial_density_prolif_corr.csv")))
draw <- function() {
  layout(matrix(1:2, 1)); base_par()
  o <- c(Malignant = "Malignant", "Normal\nepithelial" = "Epi_normal", Immune = "Immune", Stromal = "Stroma"); o <- o[o %in% comp$compartment]
  i <- match(o, comp$compartment); M <- rbind(comp$TOP2Apos_pct[i], comp$MKI67pos_pct[i])
  barplot(M, beside = TRUE, col = c(BLUE, ORANGE), ylim = c(0, max(M) * 1.15), names.arg = rep("", length(o)), ylab = "Positive cells (%)") -> b; mtext(names(o), 1, ifelse(grepl("\n", names(o)), 1.3, 0.6), at = colMeans(b), cex = 0.65)
  legend("topright", bty = "n", fill = c(BLUE, ORANGE), legend = expression(italic(TOP2A)*"+", italic(MKI67)*"+"), cex = 0.95); letter("A")
  cs <- corr[order(corr$rho_density), ]; s <- cs$p_density < 0.05
  b <- barplot(cs$rho_density, names.arg = sub("_T1$", "", cs$sample), col = ifelse(s, BLUE, "grey80"), ylim = c(-0.1, max(cs$rho_density) * 1.25), xlab = "Tissue section", ylab = "Spearman \u03c1, transcript density\nvs proliferation")
  abline(h = 0, col = GREY); legend("topleft", bty = "n", fill = c(BLUE, "grey80"), legend = c("p < 0.05", "Not significant"), cex = 0.95); letter("B")
}
save_fig("FigS4_singlecell_spatial", 7.2, 2.9, draw)
