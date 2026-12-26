## ============================================================
## projector_accuracy.R
## Agreement of the subtype projector with the published labels in TCGA and CPTAC (Supplementary Methods S1)
##
## Repeats 01a and the CPTAC part of 01b with the same steps and settings, and adds what they do not print:
## full confusion tables, recall by subtype, the number of tumours projected off the axis, and exact intervals.
##
## Input  : TCGA-LUAD and CPTAC-LUAD expression files and the Roh et al. supplementary tables (DATA_SOURCES.md);
##          chosen in a dialog, or given as environment variables TCGA_RSEM, CPTAC_RPKM, ROH_XLSX
## Output : results/additional/projector_accuracy.txt
## Deps   : data.table, readxl, GSVA
## Run    : Rscript code/additional/projector_accuracy.R   (from the repository root)
## ============================================================
library(data.table); library(readxl); library(GSVA)

## ---- Pick the three input files (environment variables skip the dialogs) ----
pick <- function(var, what) {
  p <- Sys.getenv(var)
  if (p == "") {
    message("Please choose: ", what)
    p <- if (.Platform$OS.type == "windows") utils::choose.files(caption = what, multi = FALSE) else file.choose()
  }
  if (length(p) != 1 || !file.exists(p)) stop("No file chosen for: ", what)
  p
}
tcga_f  <- pick("TCGA_RSEM",  "1/3  TCGA-LUAD: data_mrna_seq_v2_rsem.txt")
cptac_f <- pick("CPTAC_RPKM", "2/3  CPTAC-LUAD: data_mrna_seq_rpkm.txt")
supp_f  <- pick("ROH_XLSX",   "3/3  Roh2022: can-22-0432_supplementary_tables_suppst1-st25.xlsx")

## ---- Shared steps ----
read_matrix <- function(f) {
  d <- fread(f)
  d <- d[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
  d <- d[!duplicated(Hugo_Symbol)]
  m <- as.matrix(d[, setdiff(names(d), c("Hugo_Symbol", "Entrez_Gene_Id")), with = FALSE])
  rownames(m) <- d$Hugo_Symbol
  storage.mode(m) <- "numeric"
  m
}
project <- function(mat, gene_sets) {
  sc <- gsva(ssgseaParam(mat, gene_sets), verbose = FALSE)
  data.frame(Sample = colnames(sc), pred = rownames(sc)[apply(sc, 2, which.max)])
}
subtypes <- c("S1", "S2", "S3", "S4", "S5")
axis_of  <- function(x) ifelse(x %in% c("S3", "S4"), "DepHigh", ifelse(x == "S5", "TRU", "off-axis"))
rate <- function(label, k, n) {
  ci <- binom.test(k, n)$conf.int
  cat(sprintf("%-58s %d/%d = %.3f (95%% CI %.3f to %.3f)\n", label, k, n, k / n, ci[1], ci[2]))
}
report <- function(m) {
  cat("Rows matched to a published S1-S5 label:", nrow(m), "| unique patients:", length(unique(m$key)), "\n\n")
  cat("Confusion table (row = projector, column = published):\n")
  print(table(pred = factor(m$pred, subtypes), truth = factor(m$truth, subtypes)))
  cat("\nRecall by published subtype:\n")
  for (s in subtypes) {
    i <- m$truth == s
    if (any(i)) cat(sprintf("  %s: %d/%d = %.2f\n", s, sum(m$pred[i] == s), sum(i), mean(m$pred[i] == s)))
  }
  pb <- axis_of(m$pred); tb <- axis_of(m$truth)
  on_truth <- tb != "off-axis"
  on_both  <- on_truth & pb != "off-axis"
  cat("\nBinary axis (row = projector, column = published):\n")
  print(table(pred = pb, truth = tb))
  cat("\n")
  rate("Five-class agreement", sum(m$pred == m$truth), nrow(m))
  rate("Binary agreement, both labels on the axis (as reported)", sum(pb[on_both] == tb[on_both]), sum(on_both))
  rate("Binary agreement, off-axis predictions counted as wrong", sum(pb[on_truth] == tb[on_truth]), sum(on_truth))
  cat("On-axis cases projected to S1/S2 and left out:", sum(on_truth & !on_both), "of", sum(on_truth), "\n")
}

## ---- Run ----
out <- file.path("results", "additional", "projector_accuracy.txt"); dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
sink(out, split = TRUE)
tryCatch({
  cat(R.version.string, "| GSVA", as.character(packageVersion("GSVA")), "\n")
  cat("File sizes (bytes): TCGA", file.size(tcga_f), "| CPTAC", file.size(cptac_f), "| Roh", file.size(supp_f), "\n")
  s10 <- read_excel(supp_f, sheet = "Table S10")
  gene_sets <- split(s10$Marker.genes, s10$Subtype)

  cat("\n================ TCGA-LUAD (01a) ================\n")
  mat <- log2(read_matrix(tcga_f) + 1)
  cat("Matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")
  cat("Marker hit rate:\n"); print(round(sapply(gene_sets, function(g) mean(g %in% rownames(mat))), 3))
  pred <- project(mat, gene_sets)
  s1 <- read_excel(supp_f, sheet = "Table S1")
  norm_tcga <- function(x) toupper(substr(gsub("\\.", "-", x), 1, 12))
  pred$key <- norm_tcga(pred$Sample)
  m <- merge(pred, data.frame(key = norm_tcga(s1[[1]]), truth = s1$Subtypes), by = "key")
  report(m[m$truth %in% subtypes, ])

  cat("\n================ CPTAC-LUAD (01b, part 2) ================\n")
  cmat <- read_matrix(cptac_f)
  cat("Matrix:", nrow(cmat), "genes x", ncol(cmat), "samples | non-finite values:", sum(!is.finite(cmat)), "\n")
  print(summary(as.vector(cmat)))
  cmat[!is.finite(cmat)] <- min(cmat[is.finite(cmat)])
  cat("Marker hit rate:\n"); print(round(sapply(gene_sets, function(g) mean(g %in% rownames(cmat))), 3))
  pred <- project(cmat, gene_sets)
  s14 <- read_excel(supp_f, sheet = "Table S14")
  norm_cptac <- function(x) toupper(gsub("\\.", "-", x))
  pred$key <- norm_cptac(pred$Sample)
  m <- merge(pred, data.frame(key = norm_cptac(s14$submitter_id_modified), truth = s14$Subtypes), by = "key")
  report(m[m$truth %in% subtypes, ])
  cat("\nFinished.\n")
}, finally = sink())
message("Saved: ", normalizePath(out))
