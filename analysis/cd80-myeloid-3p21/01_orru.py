"""Effects of rs758800-C on every myeloid surface-level trait of the Orru et al. 2020 Sardinian cohort (the set in
results/orru_traits.tsv, written by 00_orru_traits.py), read from the rows fetched by 00_fetch_orru.py.

Output: results/orru_effects.tsv, one row per trait: accession, trait, panel, the study's lineage class, marker, cell
population, cell group (mono, mdc, pdc, dc, gran, or other), effect allele C, its frequency, N, beta (SD units per
allele), SE, p, and z = beta / SE.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cd80-myeloid-3p21" / "dl" / "orru"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
POS, EA, OA, TAG = 52529266, "C", "T", "rs758800"   # rs758800, GRCh37 chromosome 3

traits = pd.read_csv(OUT / "orru_traits.tsv", sep="\t")
rows = []
for t in traits.itertuples():
    f = DL / f"{t.acc}__{TAG}.tsv"
    d = pd.read_csv(f, sep="\t", dtype={"effect_allele": str, "other_allele": str})
    d = d[(d.base_pair_location == POS) & (((d.effect_allele == EA) & (d.other_allele == OA)) |
                                           ((d.effect_allele == OA) & (d.other_allele == EA)))]
    if len(d) != 1:
        raise RuntimeError(f"{f}: expected one row for rs758800, found {len(d)}")
    r = d.iloc[0]
    flip = r.effect_allele != EA
    beta = -r.beta if flip else r.beta
    eaf = 1 - r.effect_allele_frequency if flip else r.effect_allele_frequency
    rows.append(dict(acc=t.acc, trait=t.trait, panel=t.panel, lineage=t.lineage, marker=t.marker,
                     population=t.population, cells=t.cells, allele=EA, allele_freq=round(eaf, 4), n=int(r.N),
                     beta=beta, se=r.standard_error, p=r.p_value, z=beta / r.standard_error))
res = pd.DataFrame(rows).sort_values(["p", "acc"]).reset_index(drop=True)
res.to_csv(OUT / "orru_effects.tsv", sep="\t", index=False, float_format="%.6g")
print(res.drop(columns=["panel", "lineage", "population"]).to_string())
