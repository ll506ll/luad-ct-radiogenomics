## ============================================================
## subtype_centroid_crosscheck.R
## Nearest-centroid TRU/PP/PI subtypes of the imaging cohort (Table S12)
##
## Assigns the 96 lung adenocarcinomas of GSE103584 to the centroids of Wilkerson et al. 2012 (bronchioid = TRU,
## magnoid = PP, squamoid = PI) by the highest Pearson correlation, after log2(x + 1), undetected = 0, and gene-wise
## median centring across the 96 tumours.
##
## Input  : DATA_ROOT/GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz; DATA_ROOT/OncoSubtype/luad_centroids.rda;
##          results/additional/subtype_labels_96.csv (from subtype_centring_check.R)
## Output : results/additional/subtype_centroid_96.csv (read by subtype_auroc.py)
## Run    : Rscript code/additional/subtype_centroid_crosscheck.R   (from the repository root)
## ============================================================
DATA_ROOT <- Sys.getenv("DATA_ROOT", "SET_ME")
OUT <- "results/additional"

load(file.path(DATA_ROOT, "OncoSubtype/luad_centroids.rda")); C <- as.matrix(luad_centroids)
stopifnot(identical(tolower(colnames(C)), c("bronchioid", "magnoid", "squamoid")))
x <- as.matrix(read.delim(gzfile(file.path(DATA_ROOT, "GSE103584/GSE103584_R01_NSCLC_RNAseq.txt.gz")), row.names = 1, check.names = FALSE))
o <- read.csv(file.path(OUT, "subtype_labels_96.csv"))
h <- intersect(rownames(C), rownames(x)); cat("Centroid genes matched:", length(h), "of", nrow(C), "\n")
z <- log2(x[h, o$PatientID] + 1); z[is.na(z)] <- 0

nearest <- function(y) c("TRU", "PP", "PI")[max.col(cor(y, C[h, ]), "first")]
o$centroid_subtype           <- nearest(z - apply(z, 1, median))
o$centroid_subtype_uncentred <- nearest(z)
write.csv(o, file.path(OUT, "subtype_centroid_96.csv"), row.names = FALSE)
print(table(centred = o$centroid_subtype)); print(table(uncentred = o$centroid_subtype_uncentred))
