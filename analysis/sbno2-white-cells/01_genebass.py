"""Step 1. UK Biobank exomes (Genebass): SBNO2 predicted loss-of-function (pLoF) burden across blood traits, and the
single-variant results of the high-confidence pLoF variants for white-cell, neutrophil and lymphocyte counts.

Outputs (results/):
  ukb_burden.tsv        gene-level burden rows (SAIGE-GENE burden beta and P) for the blood traits in common.TRAITS
  ukb_plof_variants.tsv one row per LOFTEE high-confidence pLoF variant: allele count, consequence, coding position,
                        per-trait beta and P (inverse-normal transformed traits, so betas are in SD per allele)
  ukb_ivw_subsets.tsv   inverse-variance weighted per-allele effects over variant subsets defined by allele count
                        (singletons, variants seen in at least 2 or 3 people) and leave-top-variant-out
  ukb_gene_lambda.tsv   Genebass gene-QC genomic-control lambda of the SBNO2 pLoF burden test across phenotypes, and
                        its percentile among genes passing the Genebass gene QC flags (our calculation)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, ENSG, GB, RES, TRAITS, VA_TRAITS, ivw, write_tsv, z_from_p  # noqa: E402

# ------------------------------------------------------------------ gene-level burden rows
d = json.load(open(GB / "phewas_SBNO2_pLoF.json"))
pw = pd.DataFrame(d["phewas"])
pw["phenocode"] = pw.phenocode.astype(str)
rows = []
for code, name in TRAITS.items():
    s = pw[(pw.phenocode == code) & (pw.trait_type == "continuous") & (pw.pheno_sex == "both_sexes")
           & (pw.modifier.fillna("") == "irnt") & (pw.annotation == "pLoF") & (pw.gene_id == ENSG)]
    if len(s) == 0:
        print(f"WARN no Genebass pLoF burden row for {name} ({code}); skipped", flush=True)
        continue
    if len(s) > 1:
        raise RuntimeError(f"{len(s)} Genebass rows for {code}")
    s = s.iloc[0]
    rows.append(dict(phenocode=code, trait=name, beta_burden=float(s.BETA_Burden), p_burden=float(s.Pvalue_Burden),
                     z_burden=float(z_from_p(float(s.BETA_Burden), float(s.Pvalue_Burden))),
                     p_skato=float(s.Pvalue), n_variants_tested=int(s.total_variants)))
burden = pd.DataFrame(rows)
write_tsv(burden, RES / "ukb_burden.tsv")

# ------------------------------------------------------------------ gene QC: genomic-control lambda of the burden test
# Genebass reports, for each gene, the genomic-control lambda of its pLoF burden test across phenotypes. The percentile
# is our calculation: the share of genes passing the Genebass gene QC flags (keep_gene_burden, keep_gene_coverage,
# keep_gene_n_var) with a non-missing lambda below that of SBNO2.
gq = pd.DataFrame(json.load(open(GB / "geneqc_pLoF.json")))
g = gq[gq.gene_id == ENSG]
if len(g) != 1:
    raise RuntimeError(f"gene QC rows for {ENSG}: {len(g)}")
g = g.iloc[0]
keep = gq[gq.keep_gene_burden.astype(bool) & gq.keep_gene_coverage.astype(bool) & gq.keep_gene_n_var.astype(bool)]
keep = keep[keep.annotation_lambda_gc_burden.notna()]
if not len(keep):
    raise RuntimeError("no Genebass genes pass the gene QC flags")
write_tsv(pd.DataFrame([dict(gene_id=ENSG, lambda_burden=float(g.annotation_lambda_gc_burden),
                             lambda_burden_synonymous=float(g.synonymous_lambda_gc_burden),
                             n_genes_qc=int(len(keep)),
                             pct_genes_below=float(100 * (keep.annotation_lambda_gc_burden
                                                          < g.annotation_lambda_gc_burden).mean()))]),
          RES / "ukb_gene_lambda.tsv")

# ------------------------------------------------------------------ high-confidence pLoF variants
vq = pd.DataFrame(json.load(open(GB / "variant-qc_SBNO2.json")))
if vq.variant_id.duplicated().any():
    raise RuntimeError("duplicated variant ids in Genebass variant QC")
hc = vq[vq.lof == "HC"][["variant_id", "rsid", "consequence", "hgvsc", "hgvsp"]].copy()
print(f"{len(hc)} LOFTEE high-confidence pLoF variants in variant QC", flush=True)

# coding-sequence position on the canonical transcript (for the variant map)
lk = json.load(open(DL / "ensembl" / "lookup_SBNO2.json"))
tx = [t for t in lk["Transcript"] if t.get("is_canonical") == 1]
if len(tx) != 1:
    raise RuntimeError("no unique canonical SBNO2 transcript in the Ensembl lookup")
tx = tx[0]
if tx["strand"] != -1:
    raise RuntimeError("SBNO2 is expected on the minus strand")
t_start, t_end = tx["Translation"]["start"], tx["Translation"]["end"]
cds = []   # coding blocks from 5' to 3' (minus strand: high to low coordinates)
for e in sorted(tx["Exon"], key=lambda e: -e["end"]):
    lo, hi = max(e["start"], t_start), min(e["end"], t_end)
    if lo <= hi:
        cds.append((lo, hi))


def codon(pos):
    """Codon number on the canonical transcript for a GRCh38 position (minus strand). Intronic positions (splice
    sites) take the nearest coding base."""
    best, done = None, 0
    for lo, hi in cds:
        if lo <= pos <= hi:
            return (done + (hi - pos)) // 3 + 1
        for edge, off in ((hi, 0), (lo, hi - lo)):
            dist = abs(pos - edge)
            if best is None or dist < best[0]:
                best = (dist, (done + off) // 3 + 1)
        done += hi - lo + 1
    return best[1]


hc["pos"] = hc.variant_id.str.split("-").str[1].astype(int)
hc["codon"] = [codon(p) for p in hc.pos]
hc["n_codons"] = sum(hi - lo + 1 for lo, hi in cds) // 3 - 1

for code, short in VA_TRAITS.items():
    va = pd.DataFrame(json.load(open(GB / f"variant-associations_SBNO2_continuous-{code}-both_sexes--irnt.json")))
    if len(va) == 0:
        raise RuntimeError(f"no variant associations for {code}")
    va = va[["variant_id", "AC", "AF", "BETA", "Pvalue"]].rename(
        columns={"AC": f"AC_{short}", "AF": f"AF_{short}", "BETA": f"beta_{short}", "Pvalue": f"p_{short}"})
    hc = hc.merge(va, on="variant_id", how="left")
missing = hc.beta_wbc.isna().sum()
print(f"{missing} high-confidence variants have no single-variant result (not tested); dropped", flush=True)
hc = hc[hc.beta_wbc.notna()].copy()
hc["AC"] = hc.AC_wbc
hc["n_wbc"] = (hc.AC_wbc / (2 * hc.AF_wbc)).round()
for short in VA_TRAITS.values():
    hc[f"se_{short}"] = np.abs(hc[f"beta_{short}"] / z_from_p(hc[f"beta_{short}"], hc[f"p_{short}"]))
hc = hc.sort_values("pos").reset_index(drop=True)
write_tsv(hc, RES / "ukb_plof_variants.tsv")

# ------------------------------------------------------------------ IVW subsets
rows = []
acr = hc.AC.round()
for short in VA_TRAITS.values():
    v = hc[np.isfinite(hc[f"se_{short}"]) & (hc[f"se_{short}"] > 0)]
    a = v.AC.round()
    top3 = v[a >= 3].sort_values(f"p_{short}").iloc[0].variant_id
    subsets = {"all": v, "AC1": v[a <= 1], "AC2plus": v[a >= 2], "AC3plus": v[a >= 3],
               "AC3plus_minus_top": v[(a >= 3) & (v.variant_id != top3)]}
    for label, s in subsets.items():
        b, se, z = ivw(s[f"beta_{short}"], s[f"se_{short}"])
        rows.append(dict(trait=short, subset=label, n_variants=len(s), sum_AC=float(s.AC.sum()), beta=b, se=se, z=z,
                         p_one_sided=float(norm.sf(z)), p_two_sided=float(2 * norm.sf(abs(z))),
                         n_beta_pos=int((s[f"beta_{short}"] > 0).sum()), n_beta_neg=int((s[f"beta_{short}"] < 0).sum()),
                         n_p05_pos=int(((s[f"p_{short}"] < 0.05) & (s[f"beta_{short}"] > 0)).sum()),
                         n_p05_neg=int(((s[f"p_{short}"] < 0.05) & (s[f"beta_{short}"] < 0)).sum()),
                         top_variant_removed=top3 if label == "AC3plus_minus_top" else ""))
    # heterogeneity between singletons and recurrent variants
    s1 = [r for r in rows if r["trait"] == short and r["subset"] == "AC1"][0]
    s2 = [r for r in rows if r["trait"] == short and r["subset"] == "AC2plus"][0]
    zdiff = (s1["beta"] - s2["beta"]) / np.sqrt(s1["se"] ** 2 + s2["se"] ** 2)
    rows.append(dict(trait=short, subset="AC1_minus_AC2plus", n_variants=np.nan, sum_AC=np.nan,
                     beta=s1["beta"] - s2["beta"], se=float(np.sqrt(s1["se"] ** 2 + s2["se"] ** 2)), z=float(zdiff),
                     p_one_sided=np.nan, p_two_sided=float(2 * norm.sf(abs(zdiff))), top_variant_removed=""))
ivwt = pd.DataFrame(rows)
write_tsv(ivwt, RES / "ukb_ivw_subsets.tsv")
print(ivwt[["trait", "subset", "n_variants", "sum_AC", "beta", "z", "p_one_sided"]].round(4).to_string(), flush=True)
print(burden.round(4).to_string(), flush=True)
