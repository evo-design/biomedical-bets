"""Step 02: collect the numbers quoted on the page into numbers.json (rounded, so that reruns compare exactly)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rnd(x, d=4):
    if isinstance(x, dict):
        return {k: rnd(v, d) for k, v in x.items()}
    if isinstance(x, list):
        return [rnd(v, d) for v in x]
    if isinstance(x, float):
        return round(x, d)
    return x


N = json.loads((RES / "numbers_01.json").read_text())
sets = pd.read_csv(RES / "set_scores.tsv", sep="\t")
top = pd.read_csv(RES / "golt1b_top_partners.tsv", sep="\t")
named = pd.read_csv(RES / "golt1b_named_partners.tsv", sep="\t")
inter = pd.read_csv(RES / "interactions_golt1b.tsv", sep="\t", keep_default_na=False)

selfcheck = {}
for (ds, st), g in sets[sets["set"].str.endswith("(self-check)")].groupby(["dataset", "set"]):
    selfcheck.setdefault(ds, {})[st.split(" ")[0]] = {"min_Zc": g["Zc"].min(), "max_Zc": g["Zc"].max()}
tops = {ds: [{"partner": r.partner, "z": r.z, "rank": int(r["rank"])} for _, r in g.head(12).iterrows()]
        for ds, g in top.groupby("dataset")}
nm = {}
for ds, g in named.groupby("dataset"):
    nm[ds] = {r.partner: {"z": r.z, "rank": int(r["rank"]), "r": r.r} for _, r in g.iterrows()}
k = N["k562"]
bp = inter[inter["source"].str.startswith("BioPlex")]
bp_partners = sorted({p for x in bp["partners"] for p in x.split(";") if p})
interactions = {"per_source_n": {r.source: int(r.n_partners) for _, r in inter.iterrows()},
                "bioplex_distinct_partners": len(bp_partners)}
der = {"k562_alt_minus_snare": {a: k[f"alt_mean_z_{a}"] - k["SNARE_mean_z"] for a in ("EIF2B1-5", "FARSA/FARSB", "SRP68")}}
out = {"01_compute": rnd(N), "self_check": rnd(selfcheck), "top_partners": rnd(tops), "named_partners": rnd(nm),
       "02_derived": rnd(der), "interactions": interactions}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
