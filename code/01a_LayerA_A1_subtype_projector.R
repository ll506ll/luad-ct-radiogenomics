## ============================================================
## 01a_LayerA_A1_subtype_projector.R
## Label upstream - subtype projector (ssGSEA-max SSP) + TCGA self-check
##
## Builds the single-sample subtype projector: scores the five Roh-2022 subtypes
## by ssGSEA on TCGA-LUAD and calls each sample by argmax, then checks agreement
## against the author labels (5-class and the binary DepHigh = S3 u S4 vs TRU =
## S5 axis). The validated projector is reused in A2.
##
## Input  : TCGA-LUAD RSEM matrix (cBioPortal pan-can atlas 2018);
##          Roh 2022 (CAN-22-0432) supplement: Table S10 (S1-S5 markers) +
##          Table S1 (author subtype labels = truth)
##            Sources/versions: see DATA_SOURCES.md (#TCGA-LUAD, #Roh2022-supp)
## Output : confusion matrix + 5-class / binary-axis agreement (console)
## Role   : label upstream - subtype projector and self-check
## Method : GSVA ssgseaParam on log2(RSEM+1); subtype = argmax of 5 scores;
##          agreement = mean(pred == truth). deterministic
## Deps   : install.packages(c("data.table","readxl","dplyr")); BiocManager::install("GSVA")
## Run    : Rscript 01a_LayerA_A1_subtype_projector.R   (set DATA_ROOT below)
## Env    : R 4.4.2, GSVA 2.0.7. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

library(data.table); library(readxl); library(GSVA); library(dplyr)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT  <- "SET_ME"
tcga_rna_f <- file.path(DATA_ROOT, "TCGA-LUAD/data_mrna_seq_v2_rsem.txt")               # cBioPortal RSEM
supp_xlsx  <- file.path(DATA_ROOT, "Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx")

## ---- TCGA expression matrix (cBioPortal RSEM) ----
rna <- fread(tcga_rna_f)
rna <- rna[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
rna <- rna[!duplicated(Hugo_Symbol)]
samp_cols <- setdiff(names(rna), c("Hugo_Symbol","Entrez_Gene_Id"))
mat <- as.matrix(rna[, ..samp_cols]); rownames(mat) <- rna$Hugo_Symbol
storage.mode(mat) <- "numeric"
mat <- log2(mat + 1)                    ## RSEM linear -> log2
cat("TCGA matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")

## ---- Marker gene sets (Table S10) ----
s10 <- read_excel(supp_xlsx, sheet = "Table S10")
gene_sets <- split(s10$Marker.genes, s10$Subtype)        ## S1..S5, 100 each
hit <- sapply(gene_sets, function(g) mean(g %in% rownames(mat)))
print(round(hit, 3))                    ## marker hit rate; if <0.9 enable alias map below

## ---- (optional) alias map if hit rate is low ----
# library(limma)
# fix <- function(g){ a <- alias2SymbolTable(g, species="Hs"); ifelse(is.na(a), g, a) }
# gene_sets <- lapply(gene_sets, fix)

## ---- ssGSEA scoring ----
sc <- gsva(ssgseaParam(mat, gene_sets))

## ---- Call subtype = argmax score ----
pred <- data.frame(
  Sample = colnames(sc),
  pred   = rownames(sc)[apply(sc, 2, which.max)],
  stringsAsFactors = FALSE
)

## ---- Read author labels (Table S1) and compare ----
s1 <- read_excel(supp_xlsx, sheet = "Table S1")
cat("S1 columns:\n"); print(names(s1))
id_col  <- names(s1)[1]                    ## sample-ID column
lab_col <- "Subtypes"                      ## label column

truth <- data.frame(Sample = s1[[id_col]], truth = s1[[lab_col]], stringsAsFactors = FALSE)

## Align TCGA barcodes: unify separator, trim to 12-char patient level (TCGA-XX-XXXX)
norm_id <- function(x) toupper(substr(gsub("\\.", "-", x), 1, 12))
pred$key  <- norm_id(pred$Sample)
truth$key <- norm_id(truth$Sample)

m <- merge(pred, truth, by = "key")
cat("\nMatched samples:", nrow(m), "\n")
cat("Confusion (row=pred, col=author):\n"); print(table(pred = m$pred, truth = m$truth))
cat("\n5-class agreement:", round(mean(m$pred == m$truth), 3), "\n")
for (s in sort(unique(m$truth))) {
  idx <- m$truth == s
  cat(sprintf("  %s: recall %.2f (n=%d)\n", s, mean(m$pred[idx] == s), sum(idx)))
}

bin <- function(x) ifelse(x %in% c("S3","S4"),"DepHigh", ifelse(x=="S5","TRU", NA))
m$pb <- bin(m$pred); m$tb <- bin(m$truth)
mb <- m[!is.na(m$tb) & !is.na(m$pb), ]
print(table(pred=mb$pb, truth=mb$tb))
cat("Binary-axis agreement:", round(mean(mb$pb==mb$tb),3), "\n")
