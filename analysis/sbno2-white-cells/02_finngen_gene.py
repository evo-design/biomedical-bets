"""Step 2. FinnGen R12: rare protein-altering SBNO2 variants (minor allele frequency below 1%, imputation INFO at
least 0.8, most severe consequence protein-altering in the FinnGen annotation) and their per-allele effects on
white-cell, neutrophil and lymphocyte counts, combined by inverse-variance weighting. White-cell count is the
primary replication trait; neutrophils and lymphocytes are exploratory.

Outputs (results/):
  finngen_sbno2_variants.tsv  one row per variant and trait (beta, SE, P, allele frequency, INFO, consequence, codon)
  finngen_sbno2_ivw.tsv       IVW per trait (beta, SE, z, one-sided P for a rise, nominal variants by direction)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, FG, FG_TRAITS, GENE, MIN_INFO, PROTEIN_ALTERING, RARE_MAF, RES, ivw, write_tsv  # noqa: E402

ann = pd.read_csv(FG / "fg_r12_coding_variants.tsv.gz", sep="\t", dtype={"variant": str})
ann = ann[(ann.gene == GENE) & ann.most_severe.isin(PROTEIN_ALTERING) & (ann.INFO >= MIN_INFO)].copy()
ann["maf"] = np.minimum(ann.AF, 1 - ann.AF)
ann = ann[(ann.maf > 0) & (ann.maf < RARE_MAF)]
print(f"{len(ann)} rare protein-altering {GENE} variants in the FinnGen annotation "
      f"({ann.most_severe.value_counts().to_dict()})", flush=True)
if ann.empty:
    raise RuntimeError("no qualifying FinnGen variants")

# codon on the canonical transcript, for the variant map (same mapping as step 1)
lk = json.load(open(DL / "ensembl" / "lookup_SBNO2.json"))
tx = [t for t in lk["Transcript"] if t.get("is_canonical") == 1][0]
t_start, t_end = tx["Translation"]["start"], tx["Translation"]["end"]
cds = [(max(e["start"], t_start), min(e["end"], t_end)) for e in sorted(tx["Exon"], key=lambda e: -e["end"])]
cds = [(lo, hi) for lo, hi in cds if lo <= hi]


def codon(pos):
    done = 0
    for lo, hi in cds:
        if lo <= pos <= hi:
            return (done + (hi - pos)) // 3 + 1
        done += hi - lo + 1
    raise RuntimeError(f"position {pos} is not in the SBNO2 coding sequence")


vrows, irows = [], []
for ph, short in FG_TRAITS.items():
    g = pd.read_csv(FG / f"finngen_R12_{ph}_SBNO2.tsv", sep="\t", dtype={"#chrom": str})
    g["variant"] = g["#chrom"].astype(str) + ":" + g.pos.astype(str) + ":" + g.ref + ":" + g.alt
    j = ann.merge(g[["variant", "beta", "sebeta", "pval", "af_alt"]], on="variant", how="inner")
    j = j[j.sebeta > 0]
    if len(j) != len(ann):
        print(f"WARN {ph}: {len(ann) - len(j)} annotated variants missing from the GWAS file", flush=True)
    b, se, z = ivw(j.beta, j.sebeta)
    irows.append(dict(fg_pheno=ph, trait=short, n_variants=len(j), sum_maf=float(j.maf.sum()), beta=b, se=se, z=z,
                      p_one_sided=float(norm.sf(z)),
                      n_p05_pos=int(((j.pval < 0.05) & (j.beta > 0)).sum()),
                      n_p05_neg=int(((j.pval < 0.05) & (j.beta < 0)).sum()),
                      n_beta_pos=int((j.beta > 0).sum()), n_beta_neg=int((j.beta < 0).sum())))
    j = j.assign(fg_pheno=ph, trait=short, pos=j.variant.str.split(":").str[1].astype(int))
    j["codon"] = [codon(p) for p in j.pos]
    vrows.append(j[["trait", "fg_pheno", "variant", "pos", "codon", "most_severe", "AF", "maf", "INFO", "beta",
                    "sebeta", "pval"]])
V = pd.concat(vrows).sort_values(["trait", "pos"]).reset_index(drop=True)
I = pd.DataFrame(irows)
write_tsv(V, RES / "finngen_sbno2_variants.tsv")
write_tsv(I, RES / "finngen_sbno2_ivw.tsv")
print(I.round(5).to_string(), flush=True)
