"""Step 3 (SLURM, about 2 minutes, under 2 GB). Genome-wide empirical null for the FinnGen replication test.

Rare-variant tests of laboratory traits in FinnGen are mildly inflated, so a nominal P for one gene overstates the
evidence. Here the same test as step 2 (IVW of per-allele white-cell betas over rare protein-altering variants with
INFO >= 0.8) is run for every gene in the FinnGen annotation, and SBNO2 is ranked (a) among all genes and (b) among
genes matched to it on the number of variants and their summed minor allele frequency (each within +/- 50%).

Outputs (results/):
  finngen_wbc_gene_null.tsv      one row per gene: n_var, sum_maf (from the GWAS file), IVW beta, SE, z
  finngen_wbc_null_summary.tsv   SBNO2's z, the genomic-control lambda of gene z^2, empirical one-sided P values
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FG, GENE, MIN_INFO, PROTEIN_ALTERING, RARE_MAF, RES, write_tsv  # noqa: E402

PH = "3010813"   # white-cell count
a = pd.read_csv(FG / "fg_r12_coding_variants.tsv.gz", sep="\t", dtype={"variant": str})
a = a[a.most_severe.isin(PROTEIN_ALTERING) & (a.INFO >= MIN_INFO)].copy()
a["maf"] = np.minimum(a.AF, 1 - a.AF)
a = a[(a.maf < RARE_MAF) & (a.maf > 0)]
v2g = dict(zip(a.variant, a.gene))
print(f"annotated rare protein-altering variants: {len(v2g)} in {a.gene.nunique()} genes", flush=True)

rows, n = [], 0
with gzip.open(FG / f"finngen_R12_{PH}.gz", "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
    if header[:9] != ["#chrom", "pos", "ref", "alt", "pval", "mlogp", "beta", "sebeta", "af_alt"]:
        raise RuntimeError(f"unexpected FinnGen header {header}")
    for line in f:
        n += 1
        c, p, ref, alt, pv, ml, b, se, af = line.rstrip("\n").split("\t")[:9]
        g = v2g.get(f"{c}:{p}:{ref}:{alt}")
        if g is not None:
            rows.append((g, f"{c}:{p}:{ref}:{alt}", float(b), float(se), float(af)))
print(f"read {n} GWAS rows; matched {len(rows)} rare protein-altering variants", flush=True)
if n == 0 or not rows:
    raise RuntimeError("no GWAS rows read or matched")

d = pd.DataFrame(rows, columns=["gene", "variant", "beta", "se", "af"])
d = d[d.se > 0]
d["maf"] = np.minimum(d.af, 1 - d.af)
d["w"] = 1 / d.se ** 2
d["wb"] = d.w * d.beta
G = d.groupby("gene").agg(n_var=("variant", "size"), sum_maf=("maf", "sum"), sw=("w", "sum"), swb=("wb", "sum"))
G["beta"] = G.swb / G.sw
G["se"] = 1 / np.sqrt(G.sw)
G["z"] = G.beta / G.se
G = G.drop(columns=["sw", "swb"]).reset_index().sort_values("gene").reset_index(drop=True)

lam = float(np.median(G.z ** 2) / chi2.ppf(0.5, 1))
t = G[G.gene == GENE]
if len(t) != 1:
    raise RuntimeError(f"{GENE} not found among genes")
t = t.iloc[0]
m = G[(G.n_var >= 0.5 * t.n_var) & (G.n_var <= 1.5 * t.n_var) & (G.sum_maf >= 0.5 * t.sum_maf)
      & (G.sum_maf <= 1.5 * t.sum_maf) & (G.gene != GENE)]
summary = dict(fg_pheno=PH, gene=GENE, n_var=int(t.n_var), sum_maf=float(t.sum_maf), beta=float(t.beta),
               se=float(t.se), z=float(t.z), p_one_sided_nominal=float(norm.sf(t.z)), n_genes=len(G),
               lambda_gc=lam, sd_z_all=float(G.z.std()), n_genes_z_ge=int((G.z >= t.z).sum()),
               emp_p_all=float((G.z >= t.z).mean()), n_matched=len(m), n_matched_z_ge=int((m.z >= t.z).sum()),
               emp_p_matched=float(((m.z >= t.z).sum() + 1) / (len(m) + 1)), sd_z_matched=float(m.z.std()),
               z_over_sd_matched=float(t.z / m.z.std()),
               frac_matched_nominal_one_sided=float((norm.sf(m.z) < 0.05).mean()))
write_tsv(G, RES / "finngen_wbc_gene_null.tsv")
write_tsv(pd.DataFrame([summary]), RES / "finngen_wbc_null_summary.tsv")
for k, v in summary.items():
    print(k, v, flush=True)
