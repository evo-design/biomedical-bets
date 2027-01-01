# VIPerturb-seq K562 genome-wide objects (Bradu, Blair et al. 2026; Zenodo 18460279): per-cell UMI counts of a panel of
# sterol genes, total UMIs per cell, and the guide assignment.
# usage: Rscript 09_bradu_extract.R <in.rds> <out_cells.tsv.gz>
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
a <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(a[1])
md <- obj@meta.data
cnt <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
cat("counts", dim(cnt), "\n")
tot <- Matrix::colSums(cnt)
# the 15 sterol genes of 02_pie.py (HMGCS1 ... MVK), plus HMGCR, TMSB10, LDLR, ACAT2 and SREBF2
panel <- c("HMGCR", "TMSB10", "HMGCS1", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "DHCR7", "FDFT1", "IDI1", "MSMO1",
           "CYP51A1", "STARD4", "SC5D", "NSDHL", "MVK", "LDLR", "ACAT2", "SREBF2")
pg <- intersect(panel, rownames(cnt))
cat("panel genes absent:", setdiff(panel, pg), "\n")
P <- as.matrix(t(cnt[pg, , drop = FALSE]))
df <- data.frame(cell = colnames(cnt), guide = as.character(md[colnames(cnt), "guide"]), total_umis = tot, P,
                 check.names = FALSE)
df <- df[order(df$cell), ]
gz <- gzfile(a[2], "w")
write.table(df, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
cat("cells", nrow(df), "\n")
