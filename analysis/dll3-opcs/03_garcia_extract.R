# Garcia et al. 2022 (GEO GSE173731), epilepsy-surgery temporal lobe: per-nucleus total counts and the counts of DLL3 and the typing
# markers, written as a gzipped TSV. Usage: Rscript 03_garcia_extract.R COUNTS.rds META.rds OUT_CELLS.tsv.gz OUT_META.tsv.gz
suppressMessages(library(Matrix))
a <- commandArgs(trailingOnly = TRUE)
genes <- c("DLL3", "PDGFRA", "VCAN", "CSPG4", "PCDH15", "LHFPL3", "MBP", "PLP1", "MOBP", "ST18", "MOG", "GFAP", "AQP4",
           "SLC1A2", "GJA1", "ALDH1L1", "SNAP25", "RBFOX3", "SYT1", "NRGN", "GRIN2B", "P2RY12", "CSF1R", "CX3CR1", "C3",
           "CLDN5", "FLT1", "VWF", "PECAM1", "PDGFRB", "RGS5", "KCNJ8", "ABCC9", "ACTA2", "MYH11", "TAGLN", "COL1A2", "DCN",
           "LUM", "CEMIP", "CD3E", "PTPRC", "CD247")
m <- readRDS(a[1])
cat("class", class(m), "dim", dim(m), "\n")
if (ncol(m) == 0) stop("empty matrix")
miss <- setdiff(genes, rownames(m))
if (length(miss) > 0) stop(paste("genes missing:", paste(miss, collapse = ",")))
tot <- Matrix::colSums(m)
df <- data.frame(cell = colnames(m), total = tot, as.matrix(t(m[genes, , drop = FALSE])), check.names = FALSE)
write.table(df, gzfile(a[3]), sep = "\t", quote = FALSE, row.names = FALSE)
meta <- readRDS(a[2])
meta$cell <- rownames(meta)
write.table(meta, gzfile(a[4]), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", nrow(df), "nuclei and", nrow(meta), "metadata rows\n")
