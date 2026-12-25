## ============================================================
## 06a_build_GSE131907_seurat.R
## Single-cell arm - build the GSE131907 LUAD Seurat object
##
## Assembles a QC-filtered Seurat object for the primary-tumour (tLung) cells of
## GSE131907, attaching the authors' cell-type annotation. Produces the object
## consumed by the downstream single-cell scripts. No clustering is performed;
## cell-type labels come from the published annotation.
##
## Input  : GSE131907 raw UMI matrix (.rds.gz) + cell annotation (.txt.gz)
##            Sources/versions: see DATA_SOURCES.md (#GSE131907)
## Output : GSE131907_LUAD.rds   (intermediate object for 06b/06c)
## Role   : single-cell arm - Seurat object construction
## Method : origin filter (tLung) + CreateSeuratObject + QC + NormalizeData. deterministic
## Deps   : install.packages(c("Seurat","data.table"))
## Run    : Rscript 06a_build_GSE131907_seurat.R   (set DATA_ROOT below)
## Env    : R 4.4.2, Seurat 5.5.0. No data redistributed here; see DATA_SOURCES.md.
## ============================================================

suppressMessages({ library(Seurat); library(data.table) })

## ---- Configuration: set DATA_ROOT to the local data root ----
DATA_ROOT   <- "SET_ME"

ANNO <- file.path(DATA_ROOT, "GSE131907/GSE131907_Lung_Cancer_cell_annotation.txt.gz")
RDS  <- file.path(DATA_ROOT, "GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz")
OUT  <- file.path(DATA_ROOT, "GSE131907/GSE131907_LUAD.rds")   # intermediate consumed by 06b/06c
KEEP_ORIGIN <- c("tLung")   # primary tumour only

## robust read of a doubly-gzipped .rds (outer gzip + inner compressed rds)
read_rds_gz <- function(path){
  if (grepl("\\.gz$", path, ignore.case=TRUE)){
    tmp <- tempfile(fileext=".rds")
    inn <- gzfile(path, "rb"); out <- file(tmp, "wb")
    repeat { b <- readBin(inn, "raw", n=1e7); if(!length(b)) break; writeBin(b, out) }
    close(inn); close(out)
    obj <- readRDS(tmp); unlink(tmp); obj
  } else readRDS(path)
}

## ---- Annotation ----
anno <- fread(ANNO, data.table = FALSE)
bc_col   <- intersect(c("Index","Barcode","barcode","cell"), colnames(anno))[1]
orig_col <- intersect(c("Sample_Origin","Origin","Sample_origin"), colnames(anno))[1]
ct_col   <- intersect(c("Cell_type","Cell_type.refined","cell_type"), colnames(anno))[1]
samp_col <- intersect(c("Sample","SampleName","Sample.Name"), colnames(anno))[1]
stopifnot(!is.na(bc_col), !is.na(ct_col))
rownames(anno) <- anno[[bc_col]]

if (!is.na(orig_col)) {
  keep_cells <- anno[[bc_col]][ anno[[orig_col]] %in% KEEP_ORIGIN ]
} else { keep_cells <- anno[[bc_col]] }
cat(sprintf("Cells kept by origin %s: %d\n", paste(KEEP_ORIGIN, collapse="/"), length(keep_cells)))

## ---- Expression matrix ----
mat <- read_rds_gz(RDS)
cat(sprintf("Raw matrix: %d genes x %d cells\n", nrow(mat), ncol(mat)))
mat <- mat[, colnames(mat) %in% keep_cells, drop = FALSE]
cat(sprintf("After origin filter: %d genes x %d cells\n", nrow(mat), ncol(mat)))

## ---- Build object + attach annotation ----
obj <- CreateSeuratObject(counts = mat, project = "GSE131907_LUAD",
                          min.cells = 3, min.features = 200)
md <- anno[colnames(obj), , drop = FALSE]
obj$Cell_type <- md[[ct_col]]
if (!is.na(samp_col)) obj$Sample <- md[[samp_col]]
if (!is.na(orig_col)) obj$Sample_Origin <- md[[orig_col]]
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj <- subset(obj, subset = nFeature_RNA > 500 & nCount_RNA > 1000 &
                            nCount_RNA < 20000 & percent.mt < 10)
obj <- NormalizeData(obj, verbose = FALSE)
cat(sprintf("After QC: %d cells\n", ncol(obj)))
print(table(obj$Cell_type))
saveRDS(obj, OUT)

cat("\n----- sessionInfo -----\n"); print(sessionInfo())
