## ============================================================
## 06b_sc_malignant_cycling.R
## Single-cell arm - cycling-cell fraction by compartment (GSE131907)
##
## Assigns cells to compartments (malignant = Cell_subtype tS1/tS2/tS3; normal
## epithelium; immune; stroma) and compares the fraction of cycling cells
## (TOP2A+, MKI67+) between malignant and reference compartments (Fisher tests).
## A proliferation module score is reported as a secondary readout.
##
## Input  : GSE131907_LUAD.rds (from 06a) + cell annotation (.txt.gz, for Cell_subtype)
##            Sources/versions: see DATA_SOURCES.md (#GSE131907)
## Output : sc_compartment_proliferation.csv
## Role   : single-cell arm - malignant cycling-cell enrichment
## Method : compartment assignment; positive-fraction Fisher tests; AddModuleScore. stochastic
## Deps   : install.packages(c("Seurat","data.table"))
## Run    : Rscript 06b_sc_malignant_cycling.R   (set DATA_ROOT below)
## Env    : R 4.4.2, Seurat 5.5.0. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(Seurat); library(data.table) })
set.seed(42)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

OBJ     <- file.path(DATA_ROOT, "GSE131907/GSE131907_LUAD.rds")
ANNO    <- file.path(DATA_ROOT, "GSE131907/GSE131907_Lung_Cancer_cell_annotation.txt.gz")
OUT_DIR <- RESULTS_DIR
MALIG_SUBTYPES <- c("tS1","tS2","tS3")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(OBJ); DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)

anno <- fread(ANNO, data.table = FALSE)
bc <- intersect(c("Index","Barcode"), colnames(anno))[1]; rownames(anno) <- anno[[bc]]
obj$Cell_subtype <- anno[colnames(obj), "Cell_subtype"]

## ---- Compartment assignment ----
mal <- obj$Cell_subtype %in% MALIG_SUBTYPES
comp <- rep(NA_character_, ncol(obj))
comp[obj$Cell_type %in% c("Fibroblasts","Endothelial cells")] <- "Stroma"
comp[obj$Cell_type %in% c("T lymphocytes","B lymphocytes","NK cells",
                          "Myeloid cells","MAST cells")] <- "Immune"
comp[obj$Cell_type == "Epithelial cells"] <- "Epi_normal"
comp[mal] <- "Malignant"
obj$compartment <- comp
cat("Compartment sizes:\n"); print(table(obj$compartment, useNA = "ifany"))

## ---- Proliferation module ----
PROLIF <- c("MKI67","CCNB1","CDK1","TOP2A","E2F1","PCNA")
pres <- function(g) g[g %in% rownames(obj)]
obj <- AddModuleScore(obj, list(pres(PROLIF)), name = "prolif", ctrl = 50); obj$prolif <- obj$prolif1

## ---- Positive fractions (raw counts > 0) ----
cnt <- GetAssayData(obj, layer = "counts")
posfrac <- function(g) if (g %in% rownames(cnt)) (cnt[g, ] > 0) else rep(NA, ncol(obj))
obj$MKI67pos <- posfrac("MKI67"); obj$TOP2Apos <- posfrac("TOP2A")

agg <- function(x, f) tapply(x, obj$compartment, f)
tabM <- data.frame(
  compartment = names(table(obj$compartment)),
  n           = as.integer(table(obj$compartment)),
  MKI67pos_pct = round(100 * agg(obj$MKI67pos, mean), 2),
  TOP2Apos_pct = round(100 * agg(obj$TOP2Apos, mean), 2),
  prolif_med   = round(agg(obj$prolif, median), 3))
cat("\nPositive fractions and proliferation module by compartment:\n"); print(tabM, row.names = FALSE)

## Fisher test of a positive-fraction flag between two compartments
fish <- function(a, b, flag){
  sel <- obj$compartment %in% c(a, b)
  m <- table(factor(obj$compartment[sel], levels = c(a, b)), obj@meta.data[[flag]][sel])
  ft <- fisher.test(m)
  cat(sprintf("  %s vs %s [%s]: %.2f%% vs %.2f%%, p=%.2g, OR=%.2f\n", a, b, flag,
              100 * mean(obj@meta.data[[flag]][obj$compartment == a], na.rm = TRUE),
              100 * mean(obj@meta.data[[flag]][obj$compartment == b], na.rm = TRUE),
              ft$p.value, unname(ft$estimate)))
}
cat("\nTOP2A+ tests:\n")
fish("Malignant", "Epi_normal", "TOP2Apos")
fish("Malignant", "Immune",     "TOP2Apos")
cat("\nMKI67+ tests:\n")
fish("Malignant", "Epi_normal", "MKI67pos")
fish("Malignant", "Immune",     "MKI67pos")

## Proliferation module: malignant vs normal epithelium (one-sided Wilcoxon)
mv <- obj$prolif[obj$compartment == "Malignant"]; nv <- obj$prolif[obj$compartment == "Epi_normal"]
cat(sprintf("\nProliferation module malignant vs normal epithelium: median %.3f vs %.3f, one-sided Wilcoxon p=%.2g\n",
            median(mv), median(nv), suppressWarnings(wilcox.test(mv, nv, alternative = "greater")$p.value)))

## Within malignant: do high-proliferation cells carry the RS programme
REPS <- c("AURKB","CCNA2","GINS1","LIG3","MTF2","ORC6","PRPS1","SRSF1","SUV39H1",
          "TNPO2","GADD45G","POLA1","RFC5","RMI1","RRM1")
obj <- AddModuleScore(obj, list(pres(REPS)), name = "reps", ctrl = 50); obj$reps <- obj$reps1
malc <- obj@meta.data[obj$compartment == "Malignant", ]
thr <- quantile(malc$prolif, .8, na.rm = TRUE); hi <- malc$prolif > thr
cat(sprintf("Within malignant, top-20%% proliferation vs rest, repstress: median %.3f vs %.3f, one-sided p=%.2g\n",
            median(malc$reps[hi]), median(malc$reps[!hi]),
            suppressWarnings(wilcox.test(malc$reps[hi], malc$reps[!hi], alternative = "greater")$p.value)))

write.csv(tabM, file.path(OUT_DIR, "sc_compartment_proliferation.csv"), row.names = FALSE)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
