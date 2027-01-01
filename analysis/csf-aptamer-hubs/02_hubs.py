"""Effects of the hub variants on every protein measurement in studies.tsv, and of eight plasma KRT18 pQTL leads on
the three KRT18 measurements, from the remote-tabix rows of fetch_data.sh.

Effects are aligned to the A allele of each hub variant (common.HUB) and to the plasma Olink effect allele of each
control variant; z = beta / standard error; n is the per-variant sample size where the file gives one.

Writes results/hub_effects.tsv (one row per study and hub variant) and results/krt18_controls.tsv, and copies the
Ensembl linkage-disequilibrium reply for rs4762 and rs35837081 to results/ld.tsv.
"""
import json

import pandas as pd

from common import DL, HUB, KRT18_CONTROLS, RES, ROWS, STUDIES

st = pd.read_csv(STUDIES, sep="\t")
need = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value"]


def read_rows(acc):
    d = pd.read_csv(ROWS / f"{acc}.tsv", sep="\t", dtype={"chromosome": str}, na_values=["NA", ""])
    missing = [c for c in need if c not in d.columns]
    if missing:
        raise SystemExit(f"{acc}: missing columns {missing}")
    if "n" not in d.columns:
        d["n"] = float("nan")   # the Qatar Biobank (QBB) files have no per-variant sample size
    return d[need + ["n"]]


hub, ctrl_raw = [], []
for s in st.itertuples(index=False):
    d = read_rows(s.acc)
    for rs, (c, pos, oa, ea) in HUB.items():
        r = d[(d.chromosome == c) & (d.base_pair_location == pos)
              & d.apply(lambda x, oa=oa, ea=ea: {x.effect_allele, x.other_allele} == {oa, ea}, axis=1)]
        if len(r) != 1:
            print(f"WARNING: {s.acc} {s.target}: {len(r)} rows at {rs}")
            continue
        r = r.iloc[0]
        sign = 1.0 if r.effect_allele == ea else -1.0
        eaf = r.effect_allele_frequency if sign > 0 else 1 - r.effect_allele_frequency
        hub.append(dict(acc=s.acc, target=s.target, assay=s.assay, fluid=s.fluid, cohort=s.cohort, variant=rs,
                        beta=sign * r.beta, se=r.standard_error, z=sign * r.beta / r.standard_error, p=r.p_value,
                        eaf_A=eaf, n=r.n))
    if s.regions == "hub+control":
        for rs, (c, pos) in KRT18_CONTROLS.items():
            r = d[(d.chromosome == c) & (d.base_pair_location == pos)]
            for x in r.itertuples(index=False):
                ctrl_raw.append(dict(acc=s.acc, assay=s.assay, fluid=s.fluid, cohort=s.cohort, variant=rs,
                                     ea=x.effect_allele, oa=x.other_allele, beta=x.beta, se=x.standard_error,
                                     p=x.p_value))
H = pd.DataFrame(hub)
H.to_csv(RES / "hub_effects.tsv", sep="\t", index=False)
print(H.assign(z=H.z.round(2)).to_string(index=False))

# controls: align every study to the plasma Olink allele of the same variant
C = pd.DataFrame(ctrl_raw)
ref = C[(C.assay == "Olink") & (C.fluid == "plasma")].set_index("variant")
rows = []
for x in C.itertuples(index=False):
    if x.variant not in ref.index:
        continue
    rr = ref.loc[x.variant]
    if {x.ea, x.oa} != {rr.ea, rr.oa}:
        continue
    sign = 1.0 if x.ea == rr.ea else -1.0
    rows.append(dict(variant=x.variant, assay=x.assay, fluid=x.fluid, cohort=x.cohort, beta=sign * x.beta, se=x.se,
                     z=sign * x.beta / x.se, p=x.p))
K = pd.DataFrame(rows)
K.to_csv(RES / "krt18_controls.tsv", sep="\t", index=False)
print(K.assign(z=K.z.round(2)).to_string(index=False))

# Ensembl LD between rs4762 and rs35837081 (1000 Genomes EUR), so that 03_numbers.py reads only results/
ld = json.load(open(DL / "ensembl_ld" / "rs4762_rs35837081.json"))
if len(ld) != 1:
    raise SystemExit(f"Ensembl LD reply: expected one row, got {len(ld)}")
pd.DataFrame(ld)[["variation1", "variation2", "population_name", "r2", "d_prime"]].to_csv(RES / "ld.tsv", sep="\t",
                                                                                         index=False)
