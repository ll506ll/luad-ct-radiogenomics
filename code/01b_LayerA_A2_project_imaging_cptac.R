## ============================================================
## 01b_LayerA_A2_project_imaging_cptac.R
## Label upstream - project subtype labels onto imaging cohort (GSE103584) + CPTAC
##
## Reuses the A1-validated ssGSEA-max projector to assign binary labels
## (DepHigh = S3 u S4 vs TRU = S5) to the 88-case imaging cohort (GSE103584), and
## checks projector stability on CPTAC against the author Table S14 labels.
##
## Input  : Roh 2022 Table S10 markers; GSE103584 RNA-seq; CPTAC log2 RPKM;
##          Roh Table S14 (CPTAC author labels)
##            Sources/versions: see DATA_SOURCES.md (#Roh2022-supp, #GSE103584, #CPTAC-LUAD)
## Output : GSE103584_88_subtype_labels.csv (intermediate); CPTAC agreement (console)
## Role   : label upstream - imaging/CPTAC label projection and cross-cohort check
## Method : GSVA ssgseaParam; subtype = argmax; margin = (top - 2nd) of min-max
##          scaled scores. deterministic
## Deps   : install.packages(c("data.table","readxl","dplyr")); BiocManager::install("GSVA")
## Run    : Rscript 01b_LayerA_A2_project_imaging_cptac.R   (set DATA_ROOT below)
## Env    : R 4.4.2, GSVA 2.0.7. No data redistributed here; see DATA_SOURCES.md.
## ============================================================
library(data.table); library(readxl); library(GSVA); library(dplyr)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
supp_xlsx   <- file.path(DATA_ROOT, "Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx")
gse_f       <- file.path(DATA_ROOT, "GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz")
cptac_rna_f <- file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt")   # RPKM, already on a log2 scale (not z-score)

## ---- Marker gene sets ----
s10 <- read_excel(supp_xlsx, sheet = "Table S10")
gene_sets <- split(s10$Marker.genes, s10$Subtype)

## ---- Projector (same as A1): returns pred + confidence margin + 5 scores ----
project_subtypes <- function(mat, gene_sets) {
  mat <- mat[!is.na(rownames(mat)) & rownames(mat) != "", , drop = FALSE]
  mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
  sc  <- gsva(ssgseaParam(mat, gene_sets))
  pred  <- rownames(sc)[apply(sc, 2, which.max)]
  ## margin = (top - 2nd) after per-sample min-max scaling of the 5 scores
  conf <- apply(sc, 2, function(v){ v <- (v-min(v))/(max(v)-min(v)+1e-9); s <- sort(v, decreasing=TRUE); s[1]-s[2] })
  data.frame(Sample = colnames(sc), pred = pred, margin = round(conf,3),
             t(round(sc,3)), check.names = FALSE, stringsAsFactors = FALSE)
}
bin <- function(x) ifelse(x %in% c("S3","S4"), "DepHigh", ifelse(x == "S5", "TRU", "other(S1/S2)"))

## ============================================================
## 1) GSE103584 -> imaging-cohort labels
## ============================================================
g <- read.delim(gzfile(gse_f), row.names = 1, check.names = FALSE)
g <- as.matrix(g)
cat("GSE103584:", nrow(g), "genes x", ncol(g), "samples\n")
g[is.na(g)] <- min(g, na.rm = TRUE)      ## NA = not detected -> global min so ssGSEA can rank
cat("GSE hit rate:\n"); print(round(sapply(gene_sets, function(x) mean(x %in% rownames(g))),3))
## if hit rate <0.9, enable alias map:
# library(limma); rownames(g) <- ifelse(is.na(alias2SymbolTable(rownames(g),"Hs")), rownames(g), alias2SymbolTable(rownames(g),"Hs"))

proj_g <- project_subtypes(g, gene_sets)
proj_g$axis <- bin(proj_g$pred)

## Restrict to the 88 core cases (public NSCLC-Radiogenomics LUAD IDs with SEG + RNA)
core88 <- paste0("R01-", sprintf("%03d", c(
  3,5,6,12,13,14,15,16,17,21,22,23,24,26,28,32,33,34,35,37,43,48,51,52,54,56,57,59,60,61,
  62,63,66,67,68,72,76,77,78,79,80,81,83,84,89,91,94,96,97,98,99,100,103,104,105,106,107,
  109,110,111,112,113,115,116,117,120,122,123,125,126,127,128,129,130,131,132,133,134,136,
  137,138,139,140,141,142,144,145,146)))
cat("core88 count:", length(core88), "(expect 88)\n")
g88 <- proj_g[proj_g$Sample %in% core88, ]
cat("\n=== 88-core cohort: label distribution ===\n")
print(table(g88$axis))
cat("Binary class balance (DepHigh : TRU):\n"); print(round(prop.table(table(g88$axis[g88$axis!="other(S1/S2)"])),3))
cat("Low-confidence (margin<0.1):", sum(g88$margin < 0.1), "\n")
fwrite(g88, "GSE103584_88_subtype_labels.csv")   ## intermediate output (not committed to repo)
cat("Wrote GSE103584_88_subtype_labels.csv\n")

## ============================================================
## 2) CPTAC -> agreement vs author S14 labels (cross-cohort check)
## ============================================================
## data_mrna_seq_rpkm.txt is already on a log2 scale (range about -10 to 15); skip any z-score file
cp <- fread(cptac_rna_f)
cp <- cp[!is.na(Hugo_Symbol) & Hugo_Symbol != ""][!duplicated(Hugo_Symbol)]
cmat <- as.matrix(cp[, setdiff(names(cp), c("Hugo_Symbol","Entrez_Gene_Id")), with = FALSE])
rownames(cmat) <- cp$Hugo_Symbol; storage.mode(cmat) <- "numeric"
print(summary(as.vector(cmat)))
## no further transformation: the values are already log2-transformed, and ssGSEA uses ranks within each sample
fin <- min(cmat[is.finite(cmat)], na.rm = TRUE)
cmat[!is.finite(cmat)] <- fin           ## missing values (64,233 of 18,086 x 110; 3.2%) -> matrix minimum so ssGSEA can rank

proj_c <- project_subtypes(cmat, gene_sets)

s14 <- read_excel(supp_xlsx, sheet = "Table S14")
cat("S14 columns:\n"); print(names(s14))
id14  <- "submitter_id_modified"
lab14 <- "Subtypes"
t14 <- data.frame(Sample = s14[[id14]], truth = s14[[lab14]], stringsAsFactors = FALSE)

norm_c <- function(x) toupper(gsub("\\.", "-", x))
proj_c$key <- norm_c(proj_c$Sample); t14$key <- norm_c(t14$Sample)
mc <- merge(proj_c, t14, by = "key")
mc <- mc[mc$truth %in% c("S1","S2","S3","S4","S5"), ]
cat("\nCPTAC matched:", nrow(mc), "\n")
cat("CPTAC 5-class agreement:", round(mean(mc$pred == mc$truth), 3), "\n")
mc$pb <- bin(mc$pred); mc$tb <- bin(mc$truth)
mcb <- mc[mc$tb %in% c("DepHigh","TRU") & mc$pb %in% c("DepHigh","TRU"), ]
cat("CPTAC binary-axis agreement:", round(mean(mcb$pb == mcb$tb), 3), "\n")
