## ============================================================
## 06c_sc_proliferation_RS.R
## Single-cell arm - proliferation/RS module scores by cell type (GSE131907)
##
## Scores proliferation, repstress and oncoRS6 modules per cell and summarises
## them by cell type, tests epithelial vs rest, and examines a cycling
## subpopulation within epithelium. Provided as a module-score view that
## complements the positive-fraction analysis (06b); the two are read together.
##
## Input  : GSE131907_LUAD.rds (from 06a)
##            Sources/versions: see DATA_SOURCES.md (#GSE131907)
## Output : sc_celltype_median_scores.csv, sc_epithelial_scored.rds,
##          sc_prolif_by_celltype.png, sc_repstress_by_celltype.png
## Role   : single-cell arm - module-score cell-type attribution
## Method : AddModuleScore per module; Wilcoxon epithelial vs rest; cycling subset. stochastic
## Deps   : install.packages(c("Seurat","ggplot2"))
## Run    : Rscript 06c_sc_proliferation_RS.R   (set DATA_ROOT below)
## Env    : R 4.4.2, Seurat 5.5.0. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(Seurat) })
set.seed(42)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

OBJ_PATH     <- file.path(DATA_ROOT, "GSE131907/GSE131907_LUAD.rds")
CELLTYPE_COL <- "Cell_type"
MALIG_COL    <- NA       # no malignant annotation column; approximate by EPITHELIAL_LABELS
EPITHELIAL_LABELS <- c("Epithelial cells","Epithelial","tumor","Tumor","Malignant")
OUT_DIR      <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PROLIF    <- c("MKI67","CCNB1","CDK1","TOP2A","E2F1","PCNA")
REPSTRESS <- c("AURKB","CCNA2","GINS1","LIG3","MTF2","ORC6","PRPS1","SRSF1",
               "SUV39H1","TNPO2","GADD45G","POLA1","RFC5","RMI1","RRM1")
ONCORS6   <- c("NAT10","DDX27","ZNF48","C8ORF33","MOCS3","MPP6")
CYCLING   <- c("MKI67","TOP2A","UBE2C","CCNB1","CDK1")

obj <- readRDS(OBJ_PATH)
DefaultAssay(obj) <- "RNA"
stopifnot(CELLTYPE_COL %in% colnames(obj@meta.data))
cat(sprintf("Loaded: %d cells x %d genes\n", ncol(obj), nrow(obj)))
cat("Cell types:\n"); print(table(obj@meta.data[[CELLTYPE_COL]]))
obj <- NormalizeData(obj, verbose = FALSE)

present <- function(g) g[g %in% rownames(obj)]
score_one <- function(genes, name){
  g <- present(genes)
  obj <<- AddModuleScore(obj, features = list(g), name = name, ctrl = 50)
  obj@meta.data[[name]] <<- obj@meta.data[[paste0(name, "1")]]
  obj@meta.data[[paste0(name, "1")]] <<- NULL
}
score_one(PROLIF,    "prolif")
score_one(REPSTRESS, "repstress")
score_one(ONCORS6,   "oncoRS6")

## ---- (a) attribution by cell type ----
ct <- obj@meta.data[[CELLTYPE_COL]]
attr_tab <- do.call(rbind, lapply(c("prolif","repstress","oncoRS6"), function(s){
  agg <- tapply(obj@meta.data[[s]], ct, median, na.rm = TRUE)
  data.frame(signature = s, t(agg), check.names = FALSE)
}))
cat("\nMedian module score by cell type:\n"); print(attr_tab, row.names = FALSE)
write.csv(attr_tab, file.path(OUT_DIR, "sc_celltype_median_scores.csv"), row.names = FALSE)

## epithelial vs rest (one-sided Wilcoxon)
is_epi <- if (!is.na(MALIG_COL) && MALIG_COL %in% colnames(obj@meta.data)) {
  grepl("malign|tumor", tolower(as.character(obj@meta.data[[MALIG_COL]])))
} else { ct %in% EPITHELIAL_LABELS }
cat(sprintf("\nEpithelial/tumour cells: %d; rest: %d\n", sum(is_epi), sum(!is_epi)))
for (s in c("prolif","repstress","oncoRS6")){
  v <- obj@meta.data[[s]]
  p <- suppressWarnings(wilcox.test(v[is_epi], v[!is_epi], alternative = "greater")$p.value)
  cat(sprintf("  %-9s epithelial median %.3f vs rest %.3f, one-sided Wilcoxon p=%.2g\n",
              s, median(v[is_epi], na.rm = TRUE), median(v[!is_epi], na.rm = TRUE), p))
}

## ---- (b) cycling subpopulation within epithelium ----
epi <- subset(obj, cells = colnames(obj)[is_epi])
epi <- AddModuleScore(epi, features = list(present(CYCLING)), name = "cycling", ctrl = 50)
epi$cycling <- epi$cycling1
thr <- quantile(epi$cycling, 0.80, na.rm = TRUE); epi$is_cycling <- epi$cycling > thr
cat(sprintf("\nCycling subpopulation (top 20%%): %d / %d (%.1f%%)\n",
            sum(epi$is_cycling), ncol(epi), 100 * mean(epi$is_cycling)))
for (s in c("repstress","oncoRS6")){
  v <- epi@meta.data[[s]]
  p <- suppressWarnings(wilcox.test(v[epi$is_cycling], v[!epi$is_cycling], alternative = "greater")$p.value)
  cat(sprintf("  %-9s cycling median %.3f vs non-cycling %.3f, one-sided p=%.2g\n",
              s, median(v[epi$is_cycling], na.rm = TRUE), median(v[!epi$is_cycling], na.rm = TRUE), p))
}

## ---- Figures ----
if (requireNamespace("ggplot2", quietly = TRUE)){
  library(ggplot2)
  png(file.path(OUT_DIR, "sc_prolif_by_celltype.png"), width = 1500, height = 620, res = 140)
  print(VlnPlot(obj, features = "prolif", group.by = CELLTYPE_COL, pt.size = 0) + NoLegend()); dev.off()
  png(file.path(OUT_DIR, "sc_repstress_by_celltype.png"), width = 1500, height = 620, res = 140)
  print(VlnPlot(obj, features = "repstress", group.by = CELLTYPE_COL, pt.size = 0) + NoLegend()); dev.off()
}

saveRDS(epi, file.path(OUT_DIR, "sc_epithelial_scored.rds"))

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
