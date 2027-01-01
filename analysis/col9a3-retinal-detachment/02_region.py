"""The COL9A3 stop-gained allele in FinnGen: single-variant associations with eye endpoints and fine-mapping.

    python3 -I analysis/col9a3-retinal-detachment/02_region.py

Inputs (GRCh38): FinnGen R12 summary statistics for five eye endpoints in chr20:62.30-63.30 Mb and SuSiE fine-mapping
for retinal breaks over the whole 3 Mb fine-mapped region (queried as chr20:61-65 Mb). Writes results/region.json,
results/region_assoc.tsv and results/susie_retinalbreak.tsv.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "col9a3-retinal-detachment"
DL = DATA / SLUG / "dl" / "finngen_r12"
OUT = REPO / "analysis" / SLUG / "results"
STOP = 62838758
ENDPOINTS = ["H7_RETINALBREAK", "H7_RETINALDETACH", "H7_RETINALDETACHBREAK", "H7_PERIPHRETINADEGEN", "H7_VITROTH"]

man = pd.read_csv(DL / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
rows = []
for e in ENDPOINTS:
    d = pd.read_csv(DL / f"region_{e}.tsv", sep="\t").rename(columns={"#chrom": "chrom"})
    d["endpoint"] = e
    rows.append(d)
A = pd.concat(rows, ignore_index=True).sort_values(["endpoint", "pos", "alt"]).reset_index(drop=True)
A[["endpoint", "chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt",
   "af_alt_cases", "af_alt_controls"]].to_csv(OUT / "region_assoc.tsv", sep="\t", index=False, float_format="%.6g")

res = {"stop": {}, "lead": {}}
for e in ENDPOINTS:
    s = A[(A.endpoint == e) & (A.pos == STOP)]
    if s.empty:
        raise SystemExit(f"ERROR: no FinnGen row for chr20:{STOP} in {e}")
    r = s.iloc[0]
    n1, n0 = int(man.loc[e, "num_cases"]), int(man.loc[e, "num_controls"])
    car_cases = 2 * r.af_alt_cases * n1          # heterozygous carriers, approximately
    car_ctrls = 2 * r.af_alt_controls * n0
    res["stop"][e] = {"ref": r.ref, "alt": r.alt, "rsid": r.rsids, "beta": float(r.beta), "se": float(r.sebeta),
                      "p": float(r.pval), "OR": math.exp(r.beta), "af": float(r.af_alt),
                      "af_cases": float(r.af_alt_cases), "af_controls": float(r.af_alt_controls),
                      "cases": n1, "controls": n0, "carrier_cases_est": car_cases, "carrier_controls_est": car_ctrls,
                      "pct_carriers_affected": 100 * car_cases / (car_cases + car_ctrls),
                      "pct_noncarriers_affected": 100 * (n1 - car_cases) / (n1 + n0 - car_cases - car_ctrls),
                      "pct_all_affected": 100 * n1 / (n1 + n0)}
    lead = A[A.endpoint == e].sort_values("pval").iloc[0]
    res["lead"][e] = {"pos": int(lead.pos), "rsid": lead.rsids, "p": float(lead.pval), "af": float(lead.af_alt),
                      "is_stop": bool(lead.pos == STOP)}

S = pd.read_csv(DL / "susie_H7_RETINALBREAK_chr20_61_65Mb.tsv", sep="\t", usecols=range(16))
st = S[S.position == STOP]
if st.empty:
    raise SystemExit("ERROR: stop-gained variant absent from the SuSiE output for retinal breaks")
# The query window in fetch_data.sh (chr20:61-65 Mb) must contain the whole fine-mapped region, so that every variant
# and credible set of the region is seen.
QUERY_START, QUERY_END = 61_000_000, 65_000_000
reg_start, reg_end = (int(x) for x in st.region.iloc[0].split(":")[1].split("-"))
if reg_start < QUERY_START or reg_end > QUERY_END:
    raise SystemExit(f"ERROR: SuSiE region {st.region.iloc[0]} extends beyond the chr20:61-65 Mb query")
R = S[S.region == st.region.iloc[0]]
cs = int(st.cs.iloc[0])
members = R[R.cs == cs].sort_values("prob", ascending=False)
members[["region", "v", "position", "maf", "p", "prob", "cs"]].to_csv(OUT / "susie_retinalbreak.tsv", sep="\t",
                                                                      index=False, float_format="%.6g")
res["susie_retinalbreak"] = {"stop_pip": float(st.prob.iloc[0]), "stop_cs": cs, "n_cs_members": int(len(members)),
                             "n_cs_in_region": int(R.loc[R.cs != -1, "cs"].nunique()),
                             "n_variants_region": int(len(R)),
                             "region": st.region.iloc[0]}
json.dump(res, open(OUT / "region.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1))
