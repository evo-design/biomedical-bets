"""Step 2: PDE3B loss of function outside UK Biobank (FinnGen R12 and All of Us), the frequency of p.Arg783Ter in
gnomAD, and IMPC mouse body composition.

FinnGen tests only the stop p.Arg783Ter (11:14843853 C>T), on rank-inverse-normal BMI, weight, and height. All of Us
(All-by-All browser) gives (a) gene-burden p values and directions for pLoF variants at maximum allele frequencies of
0.01%, 0.1%, and 1% (meta-analysis across ancestries; no effect sizes), with random phenotypes as a calibration, and
(b) single-variant effects of p.Arg783Ter. Effects of p.Arg783Ter are pooled by inverse-variance weighting, across
FinnGen and All of Us (both independent of UK Biobank) and with the UK Biobank implied effect from step 1.

Outputs (results/): gnomad_plof_frequencies.tsv, finngen_r783x.tsv, aou_gene_burden.tsv, aou_random_calibration.tsv,
aou_r783x.tsv, r783x_pooled.tsv, impc_dxa.tsv
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import FINNGEN, DL, RES, STOP, load, write_tsv  # noqa: E402

# gnomAD v4.1: exome allele frequency of each high-confidence pLoF allele in non-Finnish Europeans
rows = []
for v in load("gnomad_r4_pde3b_variants.json")["data"]["gene"]["variants"]:
    if v["lof"] != "HC" or not v["exome"]:
        continue
    pop = {p["id"]: p for p in v["exome"]["populations"]}
    nfe = pop.get("nfe") or {"ac": 0, "an": 0}
    rows.append(dict(variant_id=v["variant_id"], hgvsp=v["hgvsp"] or "", hgvsc=v["hgvsc"], nfe_ac=nfe["ac"],
                     nfe_an=nfe["an"], nfe_af=nfe["ac"] / nfe["an"] if nfe["an"] else 0.0,
                     exome_ac=v["exome"]["ac"], exome_an=v["exome"]["an"]))
G = pd.DataFrame(rows).sort_values("nfe_af", ascending=False).reset_index(drop=True)
if G.variant_id.iloc[0] != STOP:
    raise SystemExit(f"the most common pLoF allele in gnomAD Europeans is {G.variant_id.iloc[0]}, not p.Arg783Ter")
write_tsv(G, "gnomad_plof_frequencies.tsv")

# FinnGen R12
F = pd.read_csv(DL / "finngen_r12_r783x.tsv", sep="\t")
inv = {v: k for k, v in FINNGEN.items()}
F["trait"] = F.phenotype.map(inv)
F = F.rename(columns={"sebeta": "se", "pval": "p"})[["trait", "phenotype", "beta", "se", "p", "af_alt"]]
write_tsv(F, "finngen_r783x.tsv")

# All of Us gene burden, pLoF, meta-analysis across ancestries
A = pd.DataFrame(load("aou_pde3b_gene_phewas.json")["data"])
lof = A[(A.annotation == "pLoF") & (A.ancestry_group == "meta")].copy()
traits = ["BMI", "weight", "height", "WHRadjBMI", "hip-circumference-mean", "waist-circumference-mean"]
sel = lof[lof.analysis_id.isin(traits)].copy()
sel["z_signed"] = stats.norm.isf(sel.pvalue_burden / 2) * sel.burden_direction.map({"positive": 1, "negative": -1})
sel = sel.sort_values(["analysis_id", "max_maf"])[["analysis_id", "max_maf", "pvalue_burden", "burden_direction",
                                                    "z_signed", "mac"]]
if len(sel) != 3 * len(traits):
    raise SystemExit(f"All of Us: expected {3 * len(traits)} pLoF meta rows, found {len(sel)}")
write_tsv(sel, "aou_gene_burden.tsv")
rnd = lof[lof.analysis_id.astype(str).str.startswith("random")].copy()
cal = []
for mm, g in rnd.groupby("max_maf"):
    p = g.pvalue_burden.dropna().astype(float)
    cal.append(dict(max_maf=mm, n_random=len(p), n_p_below_005=int((p < 0.05).sum()), min_p=float(p.min())))
write_tsv(pd.DataFrame(cal), "aou_random_calibration.tsv")
rz = rnd.dropna(subset=["pvalue_burden"]).copy()
rz["z_signed"] = stats.norm.isf(rz.pvalue_burden / 2) * rz.burden_direction.map({"positive": 1, "negative": -1})
rz[["analysis_id", "max_maf", "pvalue_burden", "z_signed"]].to_csv(RES / "aou_random_z.tsv", sep="\t", index=False)

# All of Us single-variant effects of p.Arg783Ter
V = pd.DataFrame(load("aou_r783x_phewas_exome.json")["data"])
V = V[V.phenotype.isin(["BMI", "weight", "height"])][["phenotype", "beta", "se", "pvalue", "af", "n", "n_pops"]]
V = V.rename(columns={"phenotype": "trait", "pvalue": "p"})
if len(V) != 3:
    raise SystemExit("All of Us: missing p.Arg783Ter rows")
write_tsv(V, "aou_r783x.tsv")

# pooled p.Arg783Ter effects
U = pd.read_csv(RES / "backman_allele_contrast.tsv", sep="\t").set_index("trait")
out = []
for t in ("BMI", "weight", "height"):
    src = [("UK Biobank (implied)", U.loc[t, "beta_stop_implied"], U.loc[t, "se_stop_implied"]),
           ("FinnGen", float(F.set_index("trait").loc[t, "beta"]), float(F.set_index("trait").loc[t, "se"])),
           ("All of Us", float(V.set_index("trait").loc[t, "beta"]), float(V.set_index("trait").loc[t, "se"]))]
    for nm, b, s in src:
        out.append(dict(trait=t, source=nm, beta=b, se=s, p=2 * stats.norm.sf(abs(b / s))))
    for nm, part in (("FinnGen and All of Us", src[1:]), ("all three", src)):
        w = [1 / s ** 2 for _, _, s in part]
        b = sum(wi * bi for wi, (_, bi, _) in zip(w, part)) / sum(w)
        se = 1 / math.sqrt(sum(w))
        q = sum(wi * (bi - b) ** 2 for wi, (_, bi, _) in zip(w, part))
        out.append(dict(trait=t, source=f"pooled, {nm}", beta=b, se=se, p=2 * stats.norm.sf(abs(b / se)), Q=q,
                        Q_p=stats.chi2.sf(q, len(part) - 1)))
P = pd.DataFrame(out)
write_tsv(P, "r783x_pooled.tsv")
print(P.to_string(), flush=True)

# IMPC body composition of Pde3b knockout mice
I = pd.DataFrame(load("impc_pde3b_dxa.json")["response"]["docs"])
I = I[I.status == "Successful"][["parameter_name", "zygosity", "p_value", "genotype_effect_parameter_estimate",
                                 "male_mutant_count", "female_mutant_count", "male_control_count",
                                 "female_control_count", "allele_symbol", "strain_name", "phenotyping_center"]]
write_tsv(I, "impc_dxa.tsv")
