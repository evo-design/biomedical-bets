"""UKB-PPP Olink at the SCARA5 locus: the allelic series, dose-response ratios, colocalization, and the locus table.

Writes
  results/allelic_series.tsv  nine proteins at the four leads, oriented to the allele that lowers plasma SCARA5
  results/ratios.tsv          Wald ratios beta(ligand) / beta(SCARA5) per lead (second-order SE), their inverse-variance
                              mean, Cochran Q
  results/coloc.tsv           coloc.abf (priors 1e-4, 1e-4, 5e-6) across chr8:27.55-28.10 Mb
  results/top_variants.tsv    strongest variant per protein in the window and the count at p < 5e-8
  results/locus.tsv           SCARA5 and TNC z-scores across the window, for the figure
"""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LEADS, REGIONS, V, at, coloc_abf, load, write_tsv

ukb = REGIONS[REGIONS.cohort == "UKB-PPP"]
D = {r.protein: load(r.acc, r.chrom) for r in ukb.itertuples()}
for p, d in D.items():
    D[p] = d[(d.base_pair_location >= 27550000) & (d.base_pair_location <= 28100000)].reset_index(drop=True)

# 1. Allelic series: orient every protein to the allele that lowers SCARA5 at each lead.
rows = []
for rs in LEADS:
    ch, pos, al = V[rs]
    s = at(D["SCARA5"], pos, al)
    if s is None:
        raise SystemExit(f"{rs} absent from SCARA5")
    if s["beta"] >= 0:
        raise SystemExit(f"{rs}-{al} does not lower SCARA5 (beta {s['beta']}); check the allele in common.V")
    for p, d in D.items():
        e = at(d, pos, al)
        if e is None:
            raise SystemExit(f"{rs} absent from {p}")
        rows.append(dict(lead=rs, pos=pos, allele=al, protein=p, beta=e["beta"], se=e["se"], z=e["z"], p=e["p"],
                         eaf=e["eaf"]))
al_ = pd.DataFrame(rows)
write_tsv(al_, "allelic_series.tsv")
print(al_.pivot(index="lead", columns="protein", values="z").round(1).to_string())

# 2. Dose-response: Wald ratio of each ligand on SCARA5 per lead, IVW mean, Cochran Q. The SE is the second-order
#    delta-method SE, which carries the uncertainty of the SCARA5 effect (large at rs77422482, z = -5); the four leads
#    are treated as independent here (03_annot.py repeats the test allowing for LD between them).
out = []
for lig in ["TNC", "MATN2", "TNN"]:
    rr = []
    for rs in LEADS:
        g = al_[al_.lead == rs].set_index("protein")
        bx, sx, by, sy = g.loc["SCARA5", "beta"], g.loc["SCARA5", "se"], g.loc[lig, "beta"], g.loc[lig, "se"]
        ratio = by / bx
        se = math.sqrt(sy ** 2 / bx ** 2 + by ** 2 * sx ** 2 / bx ** 4)
        rr.append(dict(ligand=lig, lead=rs, b_scara5=g.loc["SCARA5", "beta"], b_ligand=g.loc[lig, "beta"],
                       ratio=ratio, se=se))
    df = pd.DataFrame(rr)
    w = 1 / df.se ** 2
    ivw = (w * df.ratio).sum() / w.sum()
    q = (w * (df.ratio - ivw) ** 2).sum()
    df["ivw"] = ivw
    df["ivw_se"] = math.sqrt(1 / w.sum())
    df["Q"] = q
    df["pQ"] = chi2.sf(q, len(df) - 1)
    df["all_negative"] = bool((df.ratio < 0).all())
    out.append(df)
ratios = pd.concat(out, ignore_index=True)
write_tsv(ratios, "ratios.tsv")
print(ratios.round(3).to_string(index=False))

# 3. coloc.abf across the window.
res = []
for a, b in [("TNC", "SCARA5"), ("MATN2", "SCARA5"), ("TNN", "SCARA5"), ("TNC", "MATN2"), ("TNC", "TNN"),
             ("TNC", "VWF"), ("TNC", "CLU"), ("SCARA5", "CLU")]:
    r = coloc_abf(D[a], D[b])
    r.update(trait1=a, trait2=b)
    res.append(r)
co = pd.DataFrame(res)[["trait1", "trait2", "nsnps", "PP0", "PP1", "PP2", "PP3", "PP4"]]
write_tsv(co, "coloc.tsv")
print(co.round(3).to_string(index=False))

# 4. Strongest variant per protein, and the locus table for the figure.
top = []
for p, d in D.items():
    t = d.loc[d.z.abs().idxmax()]
    top.append(dict(protein=p, n_variants=len(d), top_rsid=t.rsid, top_pos=int(t.base_pair_location), top_z=t.z,
                    top_p=t.p_value, n_p_lt_5e8=int((d.p_value < 5e-8).sum())))
top = pd.DataFrame(top)
write_tsv(top, "top_variants.tsv")
print(top.to_string(index=False))
k = ["base_pair_location", "effect_allele", "other_allele"]
loc = D["SCARA5"][k + ["rsid", "z", "p_value"]].merge(D["TNC"][k + ["z", "p_value"]], on=k, suffixes=("_scara5", "_tnc"))
write_tsv(loc, "locus.tsv")
print(f"locus table: {len(loc)} shared variants")
