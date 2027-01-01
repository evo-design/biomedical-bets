"""Step 02: collect the numbers quoted on the page into numbers.json (rounded, so that reruns compare exactly)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rnd(x, d=4):
    if isinstance(x, dict):
        return {k: rnd(v, d) for k, v in x.items()}
    if isinstance(x, list):
        return [rnd(v, d) for v in x]
    if isinstance(x, float):
        if x != 0 and abs(x) < 1e-3:
            return float(f"{x:.4g}")      # small values (p values) keep four significant digits
        return round(x, d)
    return x


N = json.loads((RES / "numbers_01.json").read_text())
named = pd.read_csv(RES / "named_partners.tsv", sep="\t")
pairs = pd.read_csv(RES / "pathway_pairs.tsv", sep="\t")

dep = N["depmap_pc5"]
ps = N["projectscore_pc5"]
av = N["avana_only_pc5"]
d = {}
# shown with three decimals on the page
d["depmap_r3"] = {g: round(v, 3) for g, v in dep["r"].items()}
d["projectscore_r3"] = {g: round(v, 3) for g, v in ps["r"].items()}
d["depmap_p_ELP2"] = float(f"{dep['p']['ELP2']:.2g}")
d["depmap_core9_meanr3"] = round(dep["core9_meanr_target"], 3)
d["depmap_random9_p99_3"] = round(dep["random9_p99"], 3)
d["depmap_core9_next3"] = [[g, round(v, 3)] for g, v in dep["core9_next"]]
d["projectscore_core9_next3"] = [[g, round(v, 3)] for g, v in ps["core9_next"]]
d["avana_core9_meanr3"] = round(av["core9_meanr_target"], 3)
d["avana_n_models_dropped"] = N["depmap_shape"][0] - av["n_lines"]
# gene-group ranges in DepMap (specificity panel)
g = named[named["dataset"] == "DepMap PC5"]
d["group_range_depmap"] = {k: [round(float(x["r"].min()), 3), round(float(x["r"].max()), 3)]
                           for k, x in g.groupby("group")}
d["group_n_depmap"] = {k: int(len(x)) for k, x in g.groupby("group")}
other = g[g["group"] == "Other tRNA modification"]
d["other_trna_n_below_0p11"] = int((other["r"] < 0.11).sum())
d["other_trna_max_gene"] = other.sort_values("r").iloc[-1]["gene"]
# pathway-pair correlations, DepMap against HAP1
for ds, x in pairs.groupby("dataset"):
    d[f"pairs_{ds.replace(' ', '_')}"] = {"n": int(len(x)), "median": round(float(x["r"].median()), 3),
                                          "frac_above_0p2": round(float((x["r"] > 0.2).mean()), 3)}
d["hap1_target_r3"] = {k: round(v, 3) for k, v in N["hap1"]["target_r"].items()}
d["hap1_target_median_r3"] = round(float(np.median(list(N["hap1"]["target_r"].values()))), 3)
e = N["essentiality"]
d["nr2c2_mean3"] = round(e["NR2C2"]["mean"], 3)
d["nr2c2_sd3"] = round(e["NR2C2"]["sd"], 3)
d["nr2c2_pct_lt_m05"] = round(100 * e["NR2C2"]["frac_lt_m05"], 1)
d["target_mean3"] = round(e["NR2C2AP"]["mean"], 3)
d["target_pct_lt_m05"] = round(100 * e["NR2C2AP"]["frac_lt_m05"], 1)
pr = N["ccle_proteomics_pc5"]["named"]
d["prot_r3"] = {k: round(v["r"], 3) for k, v in pr.items()}
d["prot_rank"] = {k: v["rank"] for k, v in pr.items()}
d["prot_p_BOLA2"] = float(f"{pr['BOLA2']['p']:.2g}")
d["prot_p_KTI12"] = float(f"{pr['KTI12']['p']:.2g}")
d["nr2c2_rank_depmap"] = int(g.loc[g["gene"] == "NR2C2", "rank"].iloc[0])
d["dep_vs_ps_r3"] = round(N["depmap_vs_projectscore"]["r_all_genes"], 3)

out = {"01_compute": rnd(N), "02_derived": rnd(d)}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
