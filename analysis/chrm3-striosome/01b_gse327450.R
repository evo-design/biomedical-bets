# Extract per-nucleus metadata and marker-gene counts from the GSE327450 spiny-neuron Seurat object (author labels).
# Usage (from the repository root): Rscript analysis/chrm3-striosome/01b_gse327450.R <DATA>
# Writes <DATA>/chrm3-striosome/work/cells_GSE327450.tsv.gz. Needs R with SeuratObject and Matrix.
suppressMessages({library(SeuratObject); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
data <- if (length(args) >= 1) args[1] else "data"
f <- file.path(data, "chrm3-striosome", "dl", "geo", "GSE327450_MSN.rds")
o <- readRDS(f)
md <- o@meta.data
a <- o@assays[[if ("RNA" %in% names(o@assays)) "RNA" else names(o@assays)[1]]]
if (inherits(a, "Assay5")) {
  ly <- grep("^counts", names(a@layers), value = TRUE)[1]
  cnt <- a@layers[[ly]]
  rn <- Features(a, layer = ly)
  cn <- Cells(a, layer = ly)
} else {
  cnt <- a@counts; rn <- rownames(cnt); cn <- colnames(cnt)
}
stopifnot(all(cnt@x[1:min(100000, length(cnt@x))] == round(cnt@x[1:min(100000, length(cnt@x))])))
genes <- c("CHRM3", "DRD1", "DRD2", "PENK", "TAC1", "ADORA2A", "KCNIP1", "EPHA4", "OPRM1", "CALB1", "PDYN", "PTPRQ",
           "PDE10A", "PPP1R1B", "SEMA5B", "CRYM")
present <- genes[genes %in% rn]
cat("missing genes:", setdiff(genes, rn), "\n")
lib <- Matrix::colSums(cnt)
sub <- as.matrix(Matrix::t(cnt[match(present, rn), , drop = FALSE]))
colnames(sub) <- present
keep <- intersect(c("Celltype", "Class", "donor", "region", "disease_state", "doublet_score", "library_name"), colnames(md))
out <- data.frame(cell = cn, lib = lib, sub, md[match(cn, rownames(md)), keep, drop = FALSE], check.names = FALSE)
out <- out[order(out$cell), ]
dir.create(file.path(data, "chrm3-striosome", "work"), showWarnings = FALSE, recursive = TRUE)
gz <- gzfile(file.path(data, "chrm3-striosome", "work", "cells_GSE327450.tsv.gz"), "w")
write.table(out, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
cat("GSE327450 nuclei:", nrow(out), "\n")
print(table(out$Celltype, out$region))
