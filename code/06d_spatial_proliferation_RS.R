## ============================================================
## 06d_spatial_proliferation_RS.R
## Spatial arm - proliferation vs local density in LUAD Visium sections
##
## For each LUAD Visium section, assigns spots to niches by marker module score,
## compares proliferation/RS module scores between tumour niche and the rest,
## and correlates local transcript density within the tumour niche (nCount; not CT density) with
## the proliferation module score. All sections are reported.
##
## Input  : E-MTAB-13530 LUAD Visium sections (filtered_feature_bc_matrix.h5 +
##            spatial tar per sample)
##            Sources/versions: see DATA_SOURCES.md (#E-MTAB-13530)
## Output : spatial_niche_scores.csv, spatial_tumor_vs_rest_wilcox.csv,
##          spatial_density_prolif_corr.csv
## Role   : spatial arm - proliferation vs local density
## Method : per-spot module scores; niche by max module; Wilcoxon; Spearman
##          density-proliferation correlation within tumour niche. stochastic
## Deps   : install.packages(c("Seurat","data.table","hdf5r"))
## Run    : Rscript 06d_spatial_proliferation_RS.R   (set DATA_ROOT below)
## Env    : R 4.4.2, Seurat 5.5.0. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(Seurat); library(data.table) })
set.seed(42)

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"
RESULTS_DIR <- "results"

DIR     <- file.path(DATA_ROOT, "E-MTAB-13530")
SAMPLES <- c("P10_T1","P15_T1","P16_T1","P24_T1","P25_T1")   # 5 LUAD sections, one per patient
WORK    <- file.path(DATA_ROOT, "E-MTAB-13530/spatial_work") # extraction cache
OUT_DIR <- RESULTS_DIR
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PROLIF    <- c("MKI67","CCNB1","CDK1","TOP2A","E2F1","PCNA")
REPSTRESS <- c("AURKB","CCNA2","GINS1","LIG3","MTF2","ORC6","PRPS1","SRSF1",
               "SUV39H1","TNPO2","GADD45G","POLA1","RFC5","RMI1","RRM1")
ONCORS6   <- c("NAT10","DDX27","ZNF48","C8ORF33","MOCS3","MPP6")
MARK <- list(Tumor  = c("EPCAM","MUC1","KRT19","KRT8","KRT18"),
             Stroma = c("COL1A1","COL3A1","DCN","LUM"),
             Immune = c("PTPRC","LYZ","CD3E","CD68"),
             Normal = c("SFTPC","SFTPB","SCGB1A1","AGER"))

read_pos <- function(sdir){
  f <- list.files(sdir, pattern = "tissue_positions.*\\.csv$", recursive = TRUE, full.names = TRUE)
  stopifnot(length(f) >= 1); f <- f[1]
  hdr <- grepl("tissue_positions\\.csv$", f)
  p <- fread(f, header = hdr)
  if (!hdr) setnames(p, c("barcode","in_tissue","array_row","array_col",
                          "pxl_row_in_fullres","pxl_col_in_fullres"))
  setnames(p, 1, "barcode"); p
}

per_spot <- function(s){
  h5  <- file.path(DIR, paste0(s, "-filtered_feature_bc_matrix.h5"))
  tar <- file.path(DIR, paste0(s, "-spatial.tar"))
  stopifnot(file.exists(h5), file.exists(tar))
  sdir <- file.path(WORK, s); dir.create(sdir, showWarnings = FALSE, recursive = TRUE)
  if (length(list.files(sdir, recursive = TRUE)) == 0) untar(tar, exdir = sdir)
  pos <- read_pos(sdir)
  mat <- Read10X_h5(h5); if (is.list(mat)) mat <- mat[["Gene Expression"]]
  obj <- CreateSeuratObject(mat, assay = "Spatial", project = s)
  pos <- pos[match(colnames(obj), pos$barcode), ]
  obj$array_row <- pos$array_row; obj$array_col <- pos$array_col
  obj <- subset(obj, subset = nCount_Spatial > 0)
  obj <- NormalizeData(obj, verbose = FALSE)
  present <- function(g) g[g %in% rownames(obj)]
  add <- function(genes, name){
    obj <<- AddModuleScore(obj, list(present(genes)), name = name, ctrl = 50, assay = "Spatial")
    obj@meta.data[[name]] <<- obj@meta.data[[paste0(name, "1")]]
    obj@meta.data[[paste0(name, "1")]] <<- NULL
  }
  add(PROLIF, "prolif"); add(REPSTRESS, "repstress"); add(ONCORS6, "oncoRS6")
  for (n in names(MARK)) add(MARK[[n]], paste0("nm_", n))
  nm <- as.matrix(obj@meta.data[, paste0("nm_", names(MARK))])
  obj$niche <- names(MARK)[max.col(nm, ties.method = "first")]
  obj$sample <- s
  obj
}

niche_tab <- list(); wilcox_tab <- list(); corr_tab <- list()
for (s in SAMPLES){
  cat("==", s, "==\n")
  o <- tryCatch(per_spot(s), error = function(e){ message("  failed: ", conditionMessage(e)); NULL })
  if (is.null(o)) next
  md <- o@meta.data
  a <- aggregate(cbind(prolif, repstress, oncoRS6) ~ niche, md, median)
  a$n <- as.integer(table(md$niche)[a$niche]); a$sample <- s; niche_tab[[s]] <- a
  isT <- md$niche == "Tumor"
  w <- sapply(c("prolif","repstress","oncoRS6"), function(v)
        suppressWarnings(wilcox.test(md[[v]][isT], md[[v]][!isT], alternative = "greater")$p.value))
  med <- sapply(c("prolif","repstress","oncoRS6"), function(v)
        median(md[[v]][isT]) - median(md[[v]][!isT]))
  wilcox_tab[[s]] <- data.frame(sample = s, n_tumor = sum(isT),
        d_prolif = med["prolif"],       p_prolif = w["prolif"],
        d_repstress = med["repstress"], p_repstress = w["repstress"],
        d_oncoRS6 = med["oncoRS6"],     p_oncoRS6 = w["oncoRS6"])
  tum <- md[isT, ]
  if (nrow(tum) >= 30){
    cN <- suppressWarnings(cor.test(tum$nCount_Spatial, tum$prolif, method = "spearman"))
    cT <- suppressWarnings(cor.test(tum$nm_Tumor,        tum$prolif, method = "spearman"))
    corr_tab[[s]] <- data.frame(sample = s, n_tumor = nrow(tum),
        rho_density = unname(cN$estimate),    p_density = cN$p.value,
        rho_diffMarker = unname(cT$estimate), p_diffMarker = cT$p.value)
  }
}
NT <- do.call(rbind, niche_tab); WT <- do.call(rbind, wilcox_tab); CT <- do.call(rbind, corr_tab)
rownames(WT) <- rownames(CT) <- NULL

cat("\nPer-sample niche median scores:\n"); print(NT, row.names = FALSE)
cat("\nTumour vs rest (one-sided Wilcoxon; d = median difference):\n"); print(WT, row.names = FALSE)
cat("\nTranscript density vs proliferation, tumour niche (Spearman):\n"); print(CT, row.names = FALSE)
cat(sprintf("\nSections (n=%d): proliferation tumour>rest & p<0.05: %d/%d; density-proliferation positive & p<0.05: %d/%d\n",
            length(unique(WT$sample)),
            sum(WT$d_prolif > 0 & WT$p_prolif < 0.05), nrow(WT),
            sum(CT$rho_density > 0 & CT$p_density < 0.05), nrow(CT)))

write.csv(NT, file.path(OUT_DIR, "spatial_niche_scores.csv"), row.names = FALSE)
write.csv(WT, file.path(OUT_DIR, "spatial_tumor_vs_rest_wilcox.csv"), row.names = FALSE)
write.csv(CT, file.path(OUT_DIR, "spatial_density_prolif_corr.csv"), row.names = FALSE)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
