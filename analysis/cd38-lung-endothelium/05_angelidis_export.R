# Export the Angelidis et al. 2019 single-cell counts (GEO GSE124872, RData with one dgCMatrix, genes x cells) to
# Matrix Market with gene and cell names, so that the Python step can read them.
#   Rscript 05_angelidis_export.R <GSE124872_raw_counts_single_cell.RData.gz> <output directory>
# Needs R with the Matrix package.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
e <- new.env()
# the GEO file is a gzip of an RData file, so decompress it to a temporary file before load()
con <- gzfile(args[1], "rb")
raw <- readBin(con, "raw", n = 2e9)
close(con)
tmp <- tempfile(fileext = ".RData")
writeBin(raw, tmp)
nm <- load(tmp, envir = e)
unlink(tmp)
stopifnot(length(nm) == 1)
m <- get(nm, envir = e)
stopifnot(inherits(m, "dgCMatrix"))
dir.create(args[2], showWarnings = FALSE, recursive = TRUE)
writeLines(rownames(m), file.path(args[2], "genes.txt"))
writeLines(colnames(m), file.path(args[2], "cells.txt"))
invisible(writeMM(m, file.path(args[2], "matrix.mtx")))
cat("exported", nrow(m), "genes x", ncol(m), "cells\n")
