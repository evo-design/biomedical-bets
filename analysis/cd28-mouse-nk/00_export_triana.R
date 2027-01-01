#!/usr/bin/env Rscript
# Export AB and RNA count matrices and cell metadata from Triana et al. 2021 Seurat .rds files.
# Usage: Rscript 00_export_triana.R <input.rds> <outdir>
suppressMessages({
  library(SeuratObject)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript 00_export_triana.R <input.rds> <outdir>")
in_rds <- args[1]
outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(in_rds)
obj <- tryCatch(UpdateSeuratObject(obj), error = function(e) obj)
md <- obj@meta.data
write.table(cbind(cell = rownames(md), md), file.path(outdir, "meta.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

for (an in c("AB", "RNA")) {
  as <- obj@assays[[an]]
  if (is.null(as)) next
  m <- attr(as, "counts", exact = TRUE)
  if (!inherits(m, "dgCMatrix")) m <- as(as(m, "CsparseMatrix"), "generalMatrix")
  prefix <- file.path(outdir, paste0(an, "_counts"))
  writeMM(m, paste0(prefix, ".mtx"))
  system2("gzip", c("-fn", paste0(prefix, ".mtx")))
  writeLines(rownames(m), paste0(prefix, "_features.txt"))
  writeLines(colnames(m), paste0(prefix, "_cells.txt"))
}
cat("exported", in_rds, "->", outdir, "\n")
