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
fam = pd.read_csv(RES / "cog_set_scores.tsv", sep="\t")
mem = pd.read_csv(RES / "tm9sf3_cog_member_z.tsv", sep="\t")
top = pd.read_csv(RES / "tm9sf3_top_partners.tsv", sep="\t")

d = {}
# TM9SF3's z with each COG subunit, by dataset
for ds, g in mem.groupby("dataset"):
    d[ds] = {r.member: {"z": r.z, "rank": int(r["rank"])} for _, r in g.iterrows()}
    d[ds]["n_partners"] = int(g["n_partners"].iloc[0])
# top partners (first 10) by dataset
tops = {ds: [{"partner": r.partner, "z": r.z, "rank": int(r["rank"])} for _, r in g.head(10).iterrows()]
        for ds, g in top.groupby("dataset")}
# lobe scores for the TM9SF family
lobes = {}
for _, r in fam[fam["set"].str.startswith("COG lobe")].iterrows():
    lobes.setdefault(r["dataset"], {}).setdefault(r["gene"], {})[r["set"].split(" (")[0]] = r["Zc"]

allg = pd.read_csv(RES / "cog_setscore_all_genes.tsv", sep="\t")
above = {}
for ds, g in allg.groupby("dataset"):
    zf = g.loc[g["gene"] == "TM9SF3", "Zc"].iloc[0]
    a = g[g["Zc"] > zf].sort_values("Zc", ascending=False)
    above[ds] = {"n_above": int(len(a)), "n_cog_above": int(a["gene"].str.fullmatch(r"COG[1-8]").sum()),
                 "noncog_above": [x for x in a["gene"] if not pd.Series([x]).str.fullmatch(r"COG[1-8]").iloc[0]]}
der = {
    "depmap_M1g_vs_plain_Zc_diff": N["depmap"]["M1g"]["focus_Zc"] - N["depmap"]["plain"]["focus_Zc"],
    "k562_knockdown_pct": N["k562"]["focus_knockdown_pct"],
}
out = {"01_compute": rnd(N), "member_z": rnd(d), "top_partners": rnd(tops), "lobe_Zc": rnd(lobes), "genes_above_tm9sf3": above,
       "02_derived": rnd(der)}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
