## ============================================================
## subtype_centring_check.R
## Effect of gene-wise median centring on the imputed subtypes of the imaging cohort (Table S12 notes)
##
## Applies the projector used in the paper (ssGSEA, highest score) to the 96 lung adenocarcinomas of GSE103584,
## (a) as in 01b and (b) after log2(x + 1) and gene-wise median centring across the 96 tumours.
##
## Input  : DATA_ROOT/GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz; NSCLC-Radiogenomics clinical CSV; Roh 2022 Table S10
## Output : results/additional/subtype_labels_96.csv
## Deps   : GSVA, readxl
## Run    : Rscript code/additional/subtype_centring_check.R   (from the repository root)
## ============================================================
suppressPackageStartupMessages(library(GSVA))
DATA_ROOT <- Sys.getenv("DATA_ROOT", "SET_ME")
OUT <- "results/additional"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

g  <- as.matrix(read.delim(gzfile(file.path(DATA_ROOT, "GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz")), row.names = 1, check.names = FALSE))
cl <- read.csv(file.path(DATA_ROOT, "NSCLC-Radiogenomics/NSCLCR01Radiogenomic_DATA_LABELS_2018-05-22_1500-shifted.csv"), check.names = FALSE)
s10 <- as.data.frame(readxl::read_excel(
  file.path(DATA_ROOT, "Roh2022/can-22-0432_supplementary_tables_suppst1-st25.xlsx"), sheet = "Table S10"))[, 1:2]
s10 <- s10[!is.na(s10[[1]]), ]
gs  <- split(s10[[2]], s10[[1]])

histology <- trimws(cl[[grep("^Histology", names(cl))[1]]])
ids <- intersect(cl[["Case ID"]][histology == "Adenocarcinoma"], colnames(g))
stopifnot(length(ids) == 96)
g[is.na(g)] <- min(g, na.rm = TRUE)

top   <- function(a) rownames(a)[apply(a, 2, which.max)]
state <- function(v) ifelse(v %in% c("S3", "S4"), "DepHigh", ifelse(v == "S5", "TRU", "S1/S2"))
as_in_paper <- top(gsva(ssgseaParam(g, gs), verbose = FALSE)[, ids])
l <- log2(g[, ids] + 1); keep <- apply(l, 1, sd) > 0
centred <- top(gsva(ssgseaParam((l - apply(l, 1, median))[keep, ], gs), verbose = FALSE))

o <- data.frame(PatientID = ids, subtype = as_in_paper, state = state(as_in_paper),
                subtype_centred = centred, state_centred = state(centred))
write.csv(o, file.path(OUT, "subtype_labels_96.csv"), row.names = FALSE)
print(table(as_in_paper = o$state, centred = o$state_centred))
