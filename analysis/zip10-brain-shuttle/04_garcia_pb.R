# Garcia et al. 2022 (GEO GSE173731): per-sample pseudo-bulks of endothelial and other nuclei.
#   Rscript 04_garcia_pb.R <cohort>      cohort = human (cortex, 17 patients) or humanHD (caudate and putamen,
#                                          control and Huntington's disease)
# GEO provides count matrices (genes x nuclei, gene symbols) and sample tables without cell types, so nuclei are called
# with the same marker rule as 03_yang_pb.py (markers listed in common.py and repeated here).
# Writes DATA/zip10-brain-shuttle/intermediate/garcia/<cohort>_{ec,other}_{sum,nexpr}.tsv.gz (genes x samples) and
# <cohort>_samples.tsv.
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
cohort <- args[1]
data <- Sys.getenv("BB_DATA", file.path("..", "..", "data"))
dl <- file.path(data, "zip10-brain-shuttle", "dl", "garcia")
out <- file.path(data, "zip10-brain-shuttle", "intermediate", "garcia")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
EC <- c("CLDN5", "FLT1", "PECAM1", "CDH5", "VWF", "EGFL7", "ERG")
EXCL <- c("SNAP25", "RBFOX3", "SYT1", "PTPRC", "PDGFRB")
rd <- function(p) {  # GEO wraps an already gzip-compressed RDS in a second gzip layer
  tmp <- tempfile(fileext = ".rds", tmpdir = out)
  rc <- system2("gzip", c("-dc", shQuote(p)), stdout = tmp)
  if (rc != 0) stop(paste("gzip -dc failed for", p))
  x <- readRDS(tmp)
  unlink(tmp)
  x
}
m <- rd(file.path(dl, paste0("GSE173731_brain.BBB.", cohort, ".counts.rds.gz")))
md <- as.data.frame(rd(file.path(dl, paste0("GSE173731_brain.BBB.", cohort, ".meta.rds.gz"))))
if (!inherits(m, "dgCMatrix")) m <- as(m, "CsparseMatrix")
cat("counts", dim(m), "meta", dim(md), "\n")
stopifnot(identical(colnames(m), rownames(md)))
miss <- setdiff(c(EC, EXCL), rownames(m))
if (length(miss)) stop(paste("markers missing:", paste(miss, collapse = ",")))
total <- colSums(m)
ngenes <- diff(m@p)
ecn <- colSums(m[EC, ] > 0)
exok <- colSums(m[EXCL, ] >= 2) == 0
qc <- ngenes >= 300 & total >= 500
is_ec <- qc & ecn >= 3 & exok
is_other <- qc & ecn <= 1
samples <- sort(unique(as.character(md$SampleID)))
rows <- list()
for (lab in c("ec", "other")) {
  mask <- if (lab == "ec") is_ec else is_other
  S <- matrix(0, nrow(m), length(samples), dimnames = list(rownames(m), samples))
  N <- S
  for (s in samples) {
    k <- which(mask & md$SampleID == s)
    if (length(k) > 0) {
      sub <- m[, k, drop = FALSE]
      S[, s] <- rowSums(sub)
      N[, s] <- rowSums(sub > 0)
    }
    r <- md[match(s, md$SampleID), setdiff(colnames(md), "SampleID"), drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(sample = s, group = lab, n_nuclei = length(k),
                                           total_umi = sum(total[k]), r, row.names = NULL)
  }
  g1 <- gzfile(file.path(out, paste0(cohort, "_", lab, "_sum.tsv.gz")), "w")
  write.table(data.frame(gene = rownames(S), S, check.names = FALSE), g1, sep = "\t", quote = FALSE, row.names = FALSE)
  close(g1)
  g2 <- gzfile(file.path(out, paste0(cohort, "_", lab, "_nexpr.tsv.gz")), "w")
  write.table(data.frame(gene = rownames(N), N, check.names = FALSE), g2, sep = "\t", quote = FALSE, row.names = FALSE)
  close(g2)
}
tab <- do.call(rbind, rows)
tab <- tab[order(tab$sample, tab$group), ]
write.table(tab, file.path(out, paste0(cohort, "_samples.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done", cohort, "ec nuclei", sum(is_ec), "other", sum(is_other), "\n")
