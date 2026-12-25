## ============================================================
## 01d_LayerA_A5_protein_mrna_bridge.R
## Label upstream - protein <-> mRNA concordance bridge (CPTAC)
##
## Concordance gate for the mRNA-based labelling: over shared CPTAC samples,
## computes per-gene protein-vs-mRNA Spearman correlation for the subtype marker
## genes and compares their median against a random-gene background, justifying
## the use of the mRNA proxy for subtype assignment.
##
## Input  : CPTAC protein quantification (data_protein_quantification.txt);
##          Roh 2022 Table S10 markers; cmat = CPTAC mRNA matrix from 01b
##            Sources/versions: see DATA_SOURCES.md (#CPTAC-LUAD, #Roh2022-supp)
## Output : marker vs background median rho (console)
## Role   : label upstream - proteomics concordance gate for the mRNA proxy
## Method : per-gene Spearman over shared samples; background = 2000 random genes.
##          Spearman is rank-based (invariant to log). stochastic
## Deps   : install.packages(c("data.table","readxl"))
## Run    : run after 01b in the same R session (uses cmat)
## Env    : R 4.4.2. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

library(data.table); library(readxl)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT <- "SET_ME"
prot_f <- file.path(DATA_ROOT, "CPTAC-LUAD/data_protein_quantification.txt")
supp   <- file.path(DATA_ROOT, "Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx")
markers <- unique(read_excel(supp, sheet = "Table S10")$Marker.genes)

## cmat = CPTAC mRNA matrix produced in 01b. Reload only if the session was cleared:
# cp   <- fread(file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt"))
# cp   <- cp[!is.na(Hugo_Symbol) & Hugo_Symbol != ""][!duplicated(Hugo_Symbol)]
# cmat <- as.matrix(cp[, setdiff(names(cp), c("Hugo_Symbol", "Entrez_Gene_Id")), with = FALSE])
# rownames(cmat) <- cp$Hugo_Symbol

## ---- 1. Load protein matrix, auto-detect gene column ----
pr     <- fread(prot_f)
numcol <- sapply(pr, is.numeric)
idcol  <- names(pr)[which(!numcol)[1]]
cat("Protein gene column:", idcol, "| samples:", sum(numcol), "\n")
pmat <- as.matrix(pr[, names(pr)[numcol], with = FALSE]); rownames(pmat) <- pr[[idcol]]
pmat <- pmat[!is.na(rownames(pmat)) & rownames(pmat) != "" & !duplicated(rownames(pmat)), , drop = FALSE]
cat("Protein matrix:", nrow(pmat), "proteins x", ncol(pmat), "samples\n")
cat("Marker hit rate in protein:", round(mean(markers %in% rownames(pmat)), 2), "\n")

## ---- 2. Fix row names GENE|GENE -> gene symbol ----
rownames(pmat) <- sub("\\|.*", "", rownames(pmat))
pmat <- pmat[!duplicated(rownames(pmat)), , drop = FALSE]
cat("Marker hit after fix:", round(mean(markers %in% rownames(pmat)), 2), "\n")

## ---- 3. Align samples ----
norms <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
colnames(pmat) <- norms(colnames(pmat))
M <- cmat; colnames(M) <- norms(colnames(M))
shared <- intersect(colnames(pmat), colnames(M))
cat("Shared samples:", length(shared), "\n")
if (length(shared) < 5) { cat("Samples not aligned; check formats:\n"); print(head(colnames(pmat))); print(head(colnames(M))) }

## ---- 4. Per-gene protein <-> mRNA Spearman ----
spr <- function(genes) {
  genes <- genes[genes %in% rownames(pmat) & genes %in% rownames(M)]
  sapply(genes, function(g) suppressWarnings(cor(pmat[g, shared], M[g, shared], method = "spearman", use = "pairwise")))
}
gg   <- intersect(markers, intersect(rownames(pmat), rownames(M)))
allg <- intersect(rownames(pmat), rownames(M)); set.seed(1); bg <- sample(allg, min(2000, length(allg)))
rho    <- spr(gg)
rho_bg <- spr(bg)

## ---- 5. Report ----
cat("\n=== Protein-mRNA concordance ===\n")
cat("Comparable marker genes:", length(gg), "| shared samples:", length(shared), "\n")
cat("Marker median rho:", round(median(rho, na.rm = TRUE), 3),
    " | rho>0.3:", round(mean(rho > 0.3, na.rm = TRUE), 2),
    " | rho>0.5:", round(mean(rho > 0.5, na.rm = TRUE), 2), "\n")
cat("Background median rho:", round(median(rho_bg, na.rm = TRUE), 3), " (all-gene reference)\n")
