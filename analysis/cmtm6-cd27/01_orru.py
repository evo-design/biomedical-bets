"""Effects of CMTM6 Thr91Ala (rs35574803-C) and four reference variants on surface-marker staining in the Orru et al.
2020 Sardinian cohort, read from the rows fetched by 00_fetch_orru.py.

Output: results/orru_effects.tsv, one row per (variant, trait): effect allele, its frequency, N, beta (SD units per
allele), SE, p, z. Effects are aligned to the allele named in ALIGN (the Ala91 allele C for rs35574803; for the
reference variants, the effect allele used by the BloodVariome tables, so the two cohorts can be compared).
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cmtm6-cd27" / "dl" / "orru"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

# variant: (GRCh37 position, allele to report effects for, the other allele)
ALIGN = {
    "rs35574803": (32533246, "C", "T"),    # CMTM6 c.271A>G, p.Thr91Ala; C = Ala91
    "rs4810485": (44747947, "T", "G"),     # CD40 upstream (trans regulator of B-cell CD27)
    "rs25680": (6554628, "A", "G"),        # CD27 missense (cis)
    "rs1801274": (161479745, "A", "G"),    # FCGR2A His131Arg
    "rs34101571": (31211894, "A", "G"),    # LAPTM5 Pro135Ser
}

targets = pd.read_csv(HERE / "orru_targets.tsv", sep="\t")
groups = pd.read_csv(HERE / "orru_panel_groups.tsv", sep="\t")
grp = dict(zip(groups.acc, groups.group))
rows = []
for t in targets.itertuples():
    f = DL / f"{t.acc}__{t.tag}.tsv"
    d = pd.read_csv(f, sep="\t", dtype={"effect_allele": str, "other_allele": str})
    pos, ea, oa = ALIGN[t.tag]
    d = d[(d.base_pair_location == pos) & (
        ((d.effect_allele == ea) & (d.other_allele == oa)) | ((d.effect_allele == oa) & (d.other_allele == ea)))]
    if len(d) != 1:
        raise RuntimeError(f"{f}: expected one row for {t.tag} {ea}/{oa}, found {len(d)}")
    r = d.iloc[0]
    flip = r.effect_allele != ea
    beta = -r.beta if flip else r.beta
    eaf = 1 - r.effect_allele_frequency if flip else r.effect_allele_frequency
    rows.append(dict(variant=t.tag, acc=t.acc, trait=t.trait,
                     group=grp.get(t.acc, "") if t.tag == "rs35574803" else "calibrator",
                     allele=ea, allele_freq=round(eaf, 4), n=int(r.N), beta=beta, se=r.standard_error,
                     p=r.p_value, z=beta / r.standard_error))
res = pd.DataFrame(rows).sort_values(["variant", "acc"]).reset_index(drop=True)
res.to_csv(OUT / "orru_effects.tsv", sep="\t", index=False, float_format="%.6g")
print(res.to_string())
