## ============================================================
## 05c_bio_density_proliferation_TCGA.R
## Molecular arm - proliferation programme in DepHigh vs TRU (TCGA)
##
## TCGA-LUAD replication of the CPTAC proliferation-grounding analysis. Same
## pipeline (GSVA Hallmark enrichment + key proliferation genes), with TCGA
## RSEM expression and Roh S1 labels. Includes automatic detection of linear
## vs log expression scale and TCGA barcode alignment to patient level.
##
## Input  : TCGA mRNA (RSEM) + TCGA labels (axis; Roh S1) + Hallmark GMT
##            Sources/versions: see DATA_SOURCES.md (#TCGA-LUAD, #MSigDB-Hallmark)
## Output : GSVA_hallmark_scores.csv, GSVA_hallmark_DepHigh_vs_TRU.csv,
##          key_proliferation_genes.csv, Fig_proliferation_GSVA.pdf
## Role   : molecular arm - TCGA proliferation-programme grounding
## Method : GSVA (gsvaParam, Gaussian kcdf) + limma; per-gene t-tests. deterministic
## Deps   : BiocManager::install(c("GSVA","limma")); install.packages("data.table")
## Run    : Rscript 05c_bio_density_proliferation_TCGA.R   (set DATA_ROOT below)
## Env    : R 4.4.2, GSVA 2.0.7. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(GSVA); library(limma); library(data.table) })

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

EXPR_PATH  <- file.path(DATA_ROOT, "TCGA-LUAD/data_mrna_seq_v2_rsem.txt")  # RSEM; see DATA_SOURCES #TCGA-LUAD
LABEL_PATH <- file.path(DATA_ROOT, "TCGA-LUAD/TCGA_labels.csv")            # Samples + Subtypes + axis
GMT_PATH   <- file.path(DATA_ROOT, "MSigDB/h.all.v2024.1.Hs.symbols.gmt")
ID_COL     <- "Samples"
LABEL_COL  <- "axis"
FORCE_LOG  <- NA            # NA = auto-detect scale; TRUE = force log2(x+1); FALSE = no log
OUT_DIR    <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- 1) Expression ----
expr <- as.data.frame(fread(EXPR_PATH), check.names = FALSE)
gene_col <- names(expr)[1]
expr <- expr[!duplicated(expr[[gene_col]]) & !is.na(expr[[gene_col]]) & expr[[gene_col]] != "", ]
rownames(expr) <- expr[[gene_col]]; expr[[gene_col]] <- NULL
drop_cols <- intersect(c("Entrez_Gene_Id","Entrez_Gene_ID","entrez_gene_id"), names(expr))
if (length(drop_cols)) expr[drop_cols] <- NULL
mat <- as.matrix(expr); storage.mode(mat) <- "double"
cat(sprintf("Expression: %d genes x %d samples\n", nrow(mat), ncol(mat)))

## ---- 1b) Detect scale; log2 if linear ----
neg <- mean(mat < 0, na.rm = TRUE); mx <- max(mat, na.rm = TRUE); mn <- min(mat, na.rm = TRUE)
do_log <- if (!is.na(FORCE_LOG)) FORCE_LOG else (neg < 0.001 && mx > 50)
if (do_log) {
  cat(sprintf("Linear scale detected (max=%.1f, neg=%.3f%%); applying log2(x+1)\n", mx, 100*neg))
  mat <- log2(pmax(mat, 0) + 1)
} else if (neg > 0.001 && mn > -15 && mx < 25) {
  cat(sprintf("Log scale detected (range %.1f..%.1f); no log applied\n", mn, mx))
} else {
  cat(sprintf("Ambiguous scale (range %.2f..%.2f, neg=%.1f%%): verify input is linear/log RSEM\n", mn, mx, 100*neg))
}

## ---- 2) Labels + TCGA barcode alignment ----
lab <- as.data.frame(fread(LABEL_PATH), check.names = FALSE)
stopifnot(ID_COL %in% names(lab), LABEL_COL %in% names(lab))
## TCGA: trim to TCGA-XX-XXXX; non-TCGA falls back to dot->dash
norm_id <- function(x){
  x <- toupper(trimws(as.character(x)))
  ifelse(grepl("^TCGA", x),
         sub("^(TCGA-[A-Z0-9]+-[A-Z0-9]+).*", "\\1", x),
         gsub("\\.", "-", x))
}
lab$.id  <- norm_id(lab[[ID_COL]])
raw <- toupper(as.character(lab[[LABEL_COL]]))
lab$.grp <- ifelse(raw %in% c("S3","S4","DEPHIGH"), "DepHigh",
             ifelse(raw %in% c("S5","TRU"), "TRU", NA))
lab <- lab[!is.na(lab$.grp), c(".id",".grp")]
lab <- lab[!duplicated(lab$.id), ]

## If the matrix carries normal-adjacent samples (-11 etc.), restrict to tumours
## before trimming (uncomment if applicable to the input matrix):
# mat <- mat[, !grepl("-1[0-9][A-Z]?$", colnames(mat)), drop = FALSE]
colnames(mat) <- norm_id(colnames(mat))
mat <- mat[, !duplicated(colnames(mat)), drop = FALSE]  # keep first barcode on collision

common <- intersect(colnames(mat), lab$.id)
cat(sprintf("Expression n labels: %d\n", length(common)))
mat <- mat[, common, drop = FALSE]
grp <- factor(lab$.grp[match(common, lab$.id)], levels = c("TRU","DepHigh"))
cat("Group sizes: "); print(table(grp))

## ---- 3) Hallmark gene sets ----
read_gmt <- function(path){
  lines <- readLines(path, warn = FALSE); lines <- lines[nchar(trimws(lines)) > 0]
  sp <- strsplit(lines, "\t")
  gs <- lapply(sp, function(x) unique(x[-(1:2)]))
  names(gs) <- vapply(sp, `[`, character(1), 1); gs
}
gs <- read_gmt(GMT_PATH)
cat(sprintf("Hallmark gene sets: %d\n", length(gs)))

## ---- 3.5) Drop genes with NA (GSVA requires a complete matrix) ----
ok <- rowSums(!is.finite(mat)) == 0
cat(sprintf("Genes with NA removed: %d -> %d (dropped %d)\n", nrow(mat), sum(ok), nrow(mat)-sum(ok)))
mat <- mat[ok, , drop = FALSE]

## ---- 4) GSVA ----
gpar <- gsvaParam(exprData = mat, geneSets = gs, minSize = 5, maxSize = 500, kcdf = "Gaussian")
es <- gsva(gpar, verbose = FALSE)
fwrite(data.table(pathway = rownames(es), as.data.frame(es)),
       file.path(OUT_DIR, "GSVA_hallmark_scores.csv"))

## ---- 5) limma: DepHigh vs TRU ----
design <- model.matrix(~ grp)
fit <- eBayes(lmFit(es, design))
tt  <- topTable(fit, coef = "grpDepHigh", number = Inf, sort.by = "t"); tt$pathway <- rownames(tt)
fwrite(tt, file.path(OUT_DIR, "GSVA_hallmark_DepHigh_vs_TRU.csv"))
prolif <- c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_MYC_TARGETS_V1")
ctrl   <- c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_HYPOXIA")
cat("\nProliferation Hallmarks (DepHigh vs TRU):\n")
print(tt[match(prolif, tt$pathway), c("pathway","logFC","t","P.Value","adj.P.Val")])
cat("\nControl Hallmarks:\n")
print(tt[match(ctrl, tt$pathway), c("pathway","logFC","t","P.Value","adj.P.Val")])
cat("\nTop 10 DepHigh-enriched pathways:\n")
print(head(tt[order(-tt$t), c("pathway","logFC","t","adj.P.Val")], 10))

## ---- 6) Key proliferation genes (CCND1/CDK4 reported alongside) ----
key <- c("MKI67","PCNA","CCNB1","E2F1","TOP2A","CDK1","CCND1","CDK4"); key <- key[key %in% rownames(mat)]
gene_res <- rbindlist(lapply(key, function(g){
  x <- mat[g, ]; t2 <- t.test(x[grp=="DepHigh"], x[grp=="TRU"])
  data.table(gene=g, DepHigh_mean=mean(x[grp=="DepHigh"]), TRU_mean=mean(x[grp=="TRU"]),
             diff=mean(x[grp=="DepHigh"])-mean(x[grp=="TRU"]), t=unname(t2$statistic), p=t2$p.value)
}))
gene_res[, p_adj := p.adjust(p, "BH")]
fwrite(gene_res, file.path(OUT_DIR, "key_proliferation_genes.csv"))
cat("\nKey proliferation genes DepHigh vs TRU:\n"); print(gene_res)

## ---- 7) Figure ----
pdf(file.path(OUT_DIR, "Fig_proliferation_GSVA.pdf"), width = 7, height = 5)
op <- par(mfrow = c(1, length(prolif)), mar = c(4,4,3,1))
for (p in prolif) if (p %in% rownames(es)){
  boxplot(es[p, ] ~ grp, col = c("#4f81bd","#c0504d"), main = sub("HALLMARK_","",p), ylab="GSVA score", xlab="")
  mtext(sprintf("p=%.2g", tt$P.Value[tt$pathway==p]), side=3, line=0.2, cex=0.8)
}
par(op); dev.off()

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
