## ============================================================
## infer_subtypes.R
## Imputes the Roh et al. subtypes in the external cohorts (Supplementary Methods S7)
##
## Same projector as 01a/01b: ssGSEA of the five marker-gene sets, highest score wins. S3 and S4 = proliferation-high
## (DepHigh), S5 = TRU, S1 and S2 excluded. Sensitivity labels: each gene centred on its cohort median before scoring.
##
## Input  : results/additional/external_expression_<cohort>.csv (from export_external_expression.py);
##          results/marker_symbol_to_entrez.csv (marker symbols mapped with MyGene.info);
##          DATA_ROOT/Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx (Table S10)
## Output : results/additional/external_subtypes_<cohort>.csv
## Deps   : GSVA, readxl
## Run    : Rscript code/additional/infer_subtypes.R   (from the repository root)
## ============================================================
suppressPackageStartupMessages(library(GSVA))
DATA_ROOT <- Sys.getenv("DATA_ROOT", "SET_ME")
OUT <- "results/additional"

s10 <- as.data.frame(readxl::read_excel(
  file.path(DATA_ROOT, "Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx"), sheet = "Table S10"))[, 1:2]
names(s10) <- c("subtype", "symbol")
s10 <- s10[!is.na(s10$subtype), ]
map <- read.csv("results/marker_symbol_to_entrez.csv", colClasses = "character")
s10$entrez <- map$entrez_id[match(s10$symbol, map$symbol)]

top    <- function(a) rownames(a)[apply(a, 2, which.max)]
margin <- function(a) apply(a, 2, function(v) { v <- sort(v, decreasing = TRUE); v[1] - v[2] })
state  <- function(v) ifelse(v %in% c("S3", "S4"), "DepHigh", ifelse(v == "S5", "TRU", NA))
PROLIF <- c(MKI67 = "4288", TOP2A = "7153", CCNB1 = "891", BIRC5 = "332", AURKA = "6790", CDK1 = "983")

for (cohort in c("Moffitt", "MAASTRO")) {
  m  <- as.matrix(read.csv(file.path(OUT, paste0("external_expression_", cohort, ".csv")), row.names = 1, check.names = FALSE))
  gs <- lapply(split(s10$entrez, s10$subtype), function(g) unique(intersect(g, rownames(m))))
  raw     <- gsva(ssgseaParam(m, gs), verbose = FALSE)
  centred <- gsva(ssgseaParam(m - apply(m, 1, median), gs), verbose = FALSE)
  o <- data.frame(id = colnames(m), subtype = top(raw), margin = margin(raw), subtype_centred = top(centred))
  o$state <- state(o$subtype); o$state_centred <- state(o$subtype_centred)
  write.csv(o, file.path(OUT, paste0("external_subtypes_", cohort, ".csv")), row.names = FALSE)

  cat("\n", cohort, "\n"); print(table(o$state, useNA = "a")); print(table(o$state_centred, useNA = "a"))
  k <- !is.na(o$state); r <- rank(rowMeans(scale(t(m[PROLIF, ])))[k]); y <- o$state[k] == "DepHigh"
  cat("Six-gene proliferation score, AUROC between states:",
      round((sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)), 3), "\n")
}
