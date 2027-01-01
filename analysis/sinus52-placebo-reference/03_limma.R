# Corrected placebo-controlled signature: limma on paired differences (week 24 minus baseline), differences ~ arm,
# Benjamini-Hochberg FDR across all non-control probes, and a null from 1,000 random reassignments of the arm labels
# across the 66 pairs (arm sizes fixed). The dupilumab coefficient is the paired dupilumab-minus-placebo change.
#
# Variants: V1 all 66 pairs; V2 without the dupilumab pair whose two arrays disagree on sex; V3 = V2 also without the
# placebo participant with three arrays. Positive control: within-dupilumab paired change in POSTN and CST1.
#
# usage: Rscript 03_limma.R <work_dir> <results_dir>
# reads  work/diffs.tsv.gz, work/pairs_meta.tsv, work/probe_symbols.tsv, results/e4_recomputed.tsv
# writes results/limma_summary.tsv, results/limma_e4.tsv, results/limma_named28.tsv, results/limma_perm_null.tsv,
#        work/limma_genomewide.tsv.gz (all probes, used by 04_external.py)
suppressMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
work <- args[1]; res <- args[2]
D <- as.matrix(read.delim(gzfile(file.path(work, "diffs.tsv.gz")), row.names = 1, check.names = FALSE))
meta <- read.delim(file.path(work, "pairs_meta.tsv"), stringsAsFactors = FALSE)
for (cc in c("sex_discordant_pair", "triplet")) meta[[cc]] <- as.character(meta[[cc]]) %in% c("True", "TRUE")
stopifnot(identical(colnames(D), meta$col))
sym <- read.delim(file.path(work, "probe_symbols.tsv"), row.names = 1, stringsAsFactors = FALSE)
e4 <- read.delim(file.path(res, "e4_recomputed.tsv"), stringsAsFactors = FALSE)
D <- D[!grepl("^AFFX", rownames(D)), ]
symv <- sym[rownames(D), "symbol"]; symv[is.na(symv)] <- ""
symlist <- lapply(strsplit(symv, "///"), trimws)
# The 28 genes named in the article's Results (Gayvert et al. 2024, p. 624) as overlapping all comparisons; the only
# copy of this list in the analysis. Every one must appear in Table E4 (checked below).
named28 <- c("AKR1B10","CDH26","CPA3","CST1","CST2","CST4","CYP1B1","DPYSL3","EGLN3","FETUB","GCNT4","HHLA2","IGFBP5",
             "ITLN1","KCNJ16","ME1","NOS2","NTRK2","POSTN","PP7080","PTHLH","SEC14L3","SERPINB10","SPRR3","TFF3","TNC",
             "TPSAB1","TPSB2")
e4n <- e4[!is.na(e4$printed_dfc), ]
stopifnot(all(e4n$probe %in% rownames(D)))
rule <- abs(e4n$printed_dfc) >= 1.5 & e4n$printed_p < 0.05
named_dir <- sapply(named28, function(g) { x <- e4n$printed_dfc[e4n$gene == g]; if (!length(x)) NA else sign(sum(sign(x))) })
stopifnot(!any(is.na(named_dir)))
probes_of_gene <- lapply(named28, function(g) rownames(D)[sapply(symlist, function(x) g %in% x)])
names(probes_of_gene) <- named28

fit_arm <- function(Dm, arm) {
  des <- cbind(Intercept = 1, Dupi = as.numeric(arm == "Dupilumab"))
  topTable(eBayes(lmFit(Dm, des)), coef = "Dupi", number = Inf, sort.by = "none", adjust.method = "BH")
}
out <- list()
add <- function(k, v) { out[[length(out) + 1]] <<- data.frame(quantity = k, value = as.character(v)); cat(k, v, "\n") }
add("n_probes_tested", nrow(D))
add("n_e4_numeric", nrow(e4n))
add("n_printed_rule", sum(rule))

variants <- list(V1 = rep(TRUE, nrow(meta)), V2 = !meta$sex_discordant_pair, V3 = !meta$sex_discordant_pair & !meta$triplet)
set.seed(4646)
fits <- list()
for (vn in names(variants)) {
  sel <- variants[[vn]]; arm <- meta$arm[sel]; Dm <- D[, meta$col[sel]]
  tt <- fit_arm(Dm, arm); fits[[vn]] <- tt
  add(paste0(vn, "_pairs_dupilumab"), sum(arm == "Dupilumab"))
  add(paste0(vn, "_pairs_placebo"), sum(arm == "Placebo"))
  nfdr <- sum(tt$adj.P.Val < 0.05)
  add(paste0(vn, "_genomewide_fdr05"), nfdr)
  add(paste0(vn, "_genomewide_fdr05_abs1p5"), sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 1.5))
  t4 <- tt[e4n$probe, ]
  same <- sign(t4$logFC) == sign(e4n$printed_dfc)
  b <- sum(t4$adj.P.Val < 0.05 & same)
  add(paste0(vn, "_e4_fdr05_same_sign"), b)
  add(paste0(vn, "_e4_nominal05_same_sign"), sum(t4$P.Value < 0.05 & same))
  add(paste0(vn, "_e4_sign_reversed"), sum(!same))
  add(paste0(vn, "_printed_rule_fdr05_same_sign"), sum(t4$adj.P.Val < 0.05 & same & rule))
  surv <- c(); nom <- c(); surv_e4 <- c()
  for (g in named28) {
    x <- tt[probes_of_gene[[g]], ]; d <- named_dir[[g]]
    if (any(x$adj.P.Val < 0.05 & sign(x$logFC) == d)) surv <- c(surv, g)
    if (any(x$P.Value < 0.05 & sign(x$logFC) == d)) nom <- c(nom, g)
    pe <- e4n$probe[e4n$gene == g]
    if (any(tt[pe, "adj.P.Val"] < 0.05 & sign(tt[pe, "logFC"]) == d)) surv_e4 <- c(surv_e4, g)
  }
  add(paste0(vn, "_named28_fdr05"), length(surv))
  add(paste0(vn, "_named28_fdr05_genes"), paste(surv, collapse = ","))
  add(paste0(vn, "_named28_fdr05_e4probe"), length(surv_e4))
  add(paste0(vn, "_named28_nominal05"), length(nom))
  add(paste0(vn, "_named28_nominal_lost"), paste(setdiff(named28, nom), collapse = ","))
  if (vn == "V1") {
    B <- 1000; na <- integer(B); nb <- integer(B)
    ie4 <- match(e4n$probe, rownames(Dm)); sgn <- sign(e4n$printed_dfc)
    # the same moderated t statistics as eBayes(lmFit()) for this two-group design, computed directly for speed
    fast <- function(Dm, arm) {
      g <- arm == "Dupilumab"; nd <- sum(g); np <- sum(!g)
      md <- rowMeans(Dm[, g, drop = FALSE]); mp <- rowMeans(Dm[, !g, drop = FALSE])
      rss <- rowSums((Dm[, g, drop = FALSE] - md)^2) + rowSums((Dm[, !g, drop = FALSE] - mp)^2)
      dfr <- ncol(Dm) - 2
      sv <- suppressWarnings(squeezeVar(rss / dfr, dfr))
      tt <- (md - mp) / sqrt(1 / nd + 1 / np) / sqrt(sv$var.post)
      list(coef = md - mp, q = p.adjust(2 * pt(-abs(tt), df = pmin(dfr + sv$df.prior, dfr * nrow(Dm))), method = "BH"))
    }
    chk <- fast(Dm, arm)
    stopifnot(max(abs(chk$q - tt$adj.P.Val)) < 1e-10, max(abs(chk$coef - tt$logFC)) < 1e-10)
    for (i in 1:B) {
      f <- fast(Dm, sample(arm))
      na[i] <- sum(f$q < 0.05)
      nb[i] <- sum(f$q[ie4] < 0.05 & sign(f$coef[ie4]) == sgn)
    }
    write.table(data.frame(permutation = 1:B, genomewide_fdr05 = na, e4_fdr05_same_sign = nb),
                file.path(res, "limma_perm_null.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    add("V1_perm_n", B)
    add("V1_perm_genomewide_median", median(na)); add("V1_perm_genomewide_q95", quantile(na, 0.95, names = FALSE))
    add("V1_perm_genomewide_p", (1 + sum(na >= nfdr)) / (1 + B))
    add("V1_perm_e4_median", median(nb)); add("V1_perm_e4_max", max(nb))
    add("V1_perm_e4_p", (1 + sum(nb >= b)) / (1 + B))
  }
}
v1 <- fits$V1
for (g in c("CPA3", "TPSAB1", "TPSB2", "CST1", "POSTN")) {
  pr <- e4n$probe[e4n$gene == g][1]
  add(paste0("gene_", g, "_probe"), pr)
  add(paste0("gene_", g, "_printed_dfc"), e4n$printed_dfc[e4n$probe == pr])
  add(paste0("gene_", g, "_corrected_dfc"), sprintf("%.6f", v1[pr, "logFC"]))
  add(paste0("gene_", g, "_p"), sprintf("%.6g", v1[pr, "P.Value"]))
  add(paste0("gene_", g, "_fdr"), sprintf("%.6g", v1[pr, "adj.P.Val"]))
}
# positive control and within-arm changes
within <- function(arm) {
  Dd <- D[, meta$col[meta$arm == arm]]
  topTable(eBayes(lmFit(Dd, matrix(1, ncol(Dd), 1))), coef = 1, number = Inf, sort.by = "none")
}
td <- within("Dupilumab"); tp0 <- within("Placebo")
for (g in c("POSTN", "CST1")) {
  pr <- probes_of_gene[[g]]; k <- pr[which.min(td[pr, "adj.P.Val"])]
  add(paste0("posctrl_within_dupilumab_", g, "_fdr"), sprintf("%.6g", td[k, "adj.P.Val"]))
  add(paste0("posctrl_within_dupilumab_", g, "_logfc"), sprintf("%.6f", td[k, "logFC"]))
}
add("within_dupilumab_fdr05", sum(td$adj.P.Val < 0.05))
add("within_placebo_fdr05", sum(tp0$adj.P.Val < 0.05))
write.table(do.call(rbind, out), file.path(res, "limma_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

t4 <- v1[e4n$probe, ]
le4 <- data.frame(row = e4n$row, probe = e4n$probe, gene = e4n$gene, printed_dfc = e4n$printed_dfc,
                  printed_p = e4n$printed_p, printed_rule = rule, corrected_dfc = signif(t4$logFC, 7),
                  corrected_p = signif(t4$P.Value, 7), corrected_fdr = signif(t4$adj.P.Val, 7),
                  corrected_dfc_V2 = signif(fits$V2[e4n$probe, "logFC"], 7), corrected_dfc_V3 = signif(fits$V3[e4n$probe, "logFC"], 7))
write.table(le4, file.path(res, "limma_e4.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# named genes: the Table E4 probe with the lowest corrected FDR in the printed direction (ties: first listed)
ng <- do.call(rbind, lapply(named28, function(g) {
  d <- named_dir[[g]]; x <- le4[le4$gene == g, ]
  q <- ifelse(sign(x$corrected_dfc) == d, x$corrected_fdr, Inf)
  k <- which.min(q); if (!is.finite(q[k])) k <- which.max(abs(x$printed_dfc))
  xa <- v1[probes_of_gene[[g]], ]
  data.frame(gene = g, mast_cell = g %in% c("CPA3", "TPSAB1", "TPSB2"), printed_direction = d, probe = x$probe[k],
             printed_dfc = x$printed_dfc[k], corrected_dfc = x$corrected_dfc[k], corrected_fdr = x$corrected_fdr[k],
             any_probe_fdr05 = any(xa$adj.P.Val < 0.05 & sign(xa$logFC) == d),
             any_probe_nominal05 = any(xa$P.Value < 0.05 & sign(xa$logFC) == d), n_platform_probes = nrow(xa))
}))
write.table(ng, file.path(res, "limma_named28.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gw <- data.frame(probe = rownames(v1), symbol = symv, logFC = v1$logFC, P.Value = v1$P.Value, adj.P.Val = v1$adj.P.Val,
                 within_dupilumab = td[rownames(v1), "logFC"], within_placebo = tp0[rownames(v1), "logFC"])
gz <- gzfile(file.path(work, "limma_genomewide.tsv.gz"), "w")
write.table(gw, gz, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz)
cat("done\n")
