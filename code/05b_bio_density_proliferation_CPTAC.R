## ============================================================
## 05b_bio_density_proliferation_CPTAC.R
## Molecular arm - proliferation programme in DepHigh vs TRU (CPTAC)
##
## Quantifies Hallmark pathway enrichment (GSVA) and key proliferation-gene
## expression in the proliferative molecular state (DepHigh) versus TRU, in the
## CPTAC-LUAD cohort. Proliferation Hallmarks (E2F/G2M/MYC) are contrasted with
## EMT/hypoxia as specificity controls; CCND1/CDK4 are reported alongside the
## core proliferation genes.
##
## Input  : CPTAC mRNA (log2 RPKM) + CPTAC labels (axis; Roh S14 ground truth,
##            n=82: DepHigh 26 / TRU 56) + Hallmark gene sets (MSigDB GMT)
##            Sources/versions: see DATA_SOURCES.md (#CPTAC-LUAD, #MSigDB-Hallmark)
## Output : GSVA_hallmark_scores.csv, GSVA_hallmark_DepHigh_vs_TRU.csv,
##          key_proliferation_genes.csv, Fig_proliferation_GSVA.pdf
## Role   : molecular arm - CPTAC proliferation-programme grounding
## Method : GSVA (gsvaParam, Gaussian kcdf) + limma; per-gene t-tests. deterministic
## Deps   : BiocManager::install(c("GSVA","limma")); install.packages("data.table")
## Run    : Rscript 05b_bio_density_proliferation_CPTAC.R   (set DATA_ROOT below)
## Env    : R 4.4.2, GSVA 2.0.7. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(GSVA); library(limma); library(data.table) })

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

EXPR_PATH  <- file.path(DATA_ROOT, "CPTAC-LUAD/data_mrna_seq_rpkm.txt")   # genes x samples; log2 RPKM
LABEL_PATH <- file.path(DATA_ROOT, "CPTAC-LUAD/CPTAC_labels.csv")         # S14 ground truth: DepHigh 26 / TRU 56
GMT_PATH   <- file.path(DATA_ROOT, "MSigDB/h.all.v2024.1.Hs.symbols.gmt") # Hallmark v2024.1 (50 sets)
ID_COL     <- "submitter_id_modified"
LABEL_COL  <- "axis"
OUT_DIR    <- RESULTS_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- 1) Expression ----
expr <- as.data.frame(fread(EXPR_PATH), check.names = FALSE)
gene_col <- names(expr)[1]
expr <- expr[!duplicated(expr[[gene_col]]) & !is.na(expr[[gene_col]]), ]
rownames(expr) <- expr[[gene_col]]; expr[[gene_col]] <- NULL
drop_cols <- intersect(c("Entrez_Gene_Id","Entrez_Gene_ID","entrez_gene_id"), names(expr))
if (length(drop_cols)) expr[drop_cols] <- NULL
mat <- as.matrix(expr); storage.mode(mat) <- "double"
cat(sprintf("Expression: %d genes x %d samples (log2 RPKM)\n", nrow(mat), ncol(mat)))

## ---- 2) Labels -> DepHigh/TRU ----
lab <- as.data.frame(fread(LABEL_PATH), check.names = FALSE)
stopifnot(ID_COL %in% names(lab), LABEL_COL %in% names(lab))
norm_id <- function(x) gsub("\\.", "-", toupper(trimws(as.character(x))))
lab$.id  <- norm_id(lab[[ID_COL]])
raw <- toupper(as.character(lab[[LABEL_COL]]))
lab$.grp <- ifelse(raw %in% c("S3","S4","DEPHIGH"), "DepHigh",
             ifelse(raw %in% c("S5","TRU"), "TRU", NA))
lab <- lab[!is.na(lab$.grp), c(".id",".grp")]
colnames(mat) <- norm_id(colnames(mat))

common <- intersect(colnames(mat), lab$.id)
cat(sprintf("Expression n labels: %d\n", length(common)))
mat <- mat[, common, drop = FALSE]
grp <- factor(lab$.grp[match(common, lab$.id)], levels = c("TRU","DepHigh"))
cat("Group sizes: "); print(table(grp))

## ---- 3) Hallmark gene sets (read GMT directly) ----
read_gmt <- function(path){
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nchar(trimws(lines)) > 0]
  sp <- strsplit(lines, "\t")
  gs <- lapply(sp, function(x) unique(x[-(1:2)]))     # drop name + url columns
  names(gs) <- vapply(sp, `[`, character(1), 1)
  gs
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
tt  <- topTable(fit, coef = "grpDepHigh", number = Inf, sort.by = "t")
tt$pathway <- rownames(tt)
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
key <- c("MKI67","PCNA","CCNB1","E2F1","TOP2A","CDK1","CCND1","CDK4")
key <- key[key %in% rownames(mat)]
gene_res <- rbindlist(lapply(key, function(g){
  x <- mat[g, ]; tt2 <- t.test(x[grp=="DepHigh"], x[grp=="TRU"])
  data.table(gene=g, DepHigh_mean=mean(x[grp=="DepHigh"]),
             TRU_mean=mean(x[grp=="TRU"]),
             diff=mean(x[grp=="DepHigh"])-mean(x[grp=="TRU"]),
             t=unname(tt2$statistic), p=tt2$p.value)
}))
gene_res[, p_adj := p.adjust(p, "BH")]
fwrite(gene_res, file.path(OUT_DIR, "key_proliferation_genes.csv"))
cat("\nKey proliferation genes DepHigh vs TRU:\n"); print(gene_res)

## ---- 7) Figure: proliferation-pathway scores ----
pdf(file.path(OUT_DIR, "Fig_proliferation_GSVA.pdf"), width = 7, height = 5)
op <- par(mfrow = c(1, length(prolif)), mar = c(4,4,3,1))
for (p in prolif){
  if (p %in% rownames(es)){
    boxplot(es[p, ] ~ grp, col = c("#4f81bd","#c0504d"),
            main = sub("HALLMARK_","",p), ylab = "GSVA score", xlab = "")
    mtext(sprintf("p=%.2g", tt$P.Value[tt$pathway==p]), side = 3, line = 0.2, cex = 0.8)
  }
}
par(op); dev.off()

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
