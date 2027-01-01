"""Step 4: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES  # noqa: E402

CONTRASTS = ["lyso_wt", "lyso_rescue", "whole_wt", "whole_rescue"]


def t(name):
    return pd.read_csv(RES / name, sep="\t", keep_default_na=False, na_values=[""])


def r(x, d=3):
    return round(float(x), d)


def fold(x):
    return r(2 ** -float(x), 3)


N = {}

# ------------------------------------------------------------------ H4 knockout and rescue (Daly et al. 2023)
foc = t("daly_focus.tsv")
# Proteins with two accessions keep the one that carries the lysosome or whole-cell values used on the page
pick = {"VPS35": "Q96QK1", "VPS29": "F8VXU5", "TBC1D5": "A0A024R2H0"}
foc = foc[foc.apply(lambda x: pick.get(x.gene, x.accession) == x.accession, axis=1)]
for table, sub in foc.groupby("table"):
    out = {}
    for _, x in sub.iterrows():
        e = {"uniq_lyso": None if pd.isna(x.uniq_lyso) else int(x.uniq_lyso),
             "uniq_whole": None if pd.isna(x.uniq_whole) else int(x.uniq_whole)}
        for k in CONTRASTS:
            if x[f"{k}_n"] > 0:
                e[k] = {"mean": r(x[f"{k}_mean"]), "n": int(x[f"{k}_n"]), "nneg": int(x[f"{k}_nneg"]),
                        "fold": fold(x[f"{k}_mean"])}
                if x[f"{k}_tested"]:
                    e[k]["q"] = r(x[f"{k}_q"], 4)
                if table == "normalised" and not pd.isna(x[f"pub_{k}_fdr"]):
                    e[k]["authors_fdr"] = r(x[f"pub_{k}_fdr"], 4)
        if table == "normalised" and not pd.isna(x.rna_ko_wt_lfc):
            e["rna_ko_wt"] = {"log2fc": r(x.rna_ko_wt_lfc), "fdr": r(x.rna_ko_wt_fdr, 3)}
            e["rna_ko_rescue"] = {"log2fc": r(x.rna_ko_rescue_lfc), "fdr": r(x.rna_ko_rescue_fdr, 3)}
        out[x.gene] = e
    N[f"daly_{table}"] = out

P = t("daly_proteins.tsv")
N["daly_tested"] = {k: int(P[f"{k}_tested"].sum()) for k in CONTRASTS}
N["daly_entries"] = len(P)
T = P[P.lyso_wt_tested == True]  # noqa: E712
N["lyso_wt_changed_q05"] = {"n": int((T.lyso_wt_q < 0.05).sum()), "down": int(((T.lyso_wt_q < 0.05) & (T.lyso_wt_mean < 0)).sum()),
                            "up": int(((T.lyso_wt_q < 0.05) & (T.lyso_wt_mean > 0)).sum()), "of": len(T)}

rk = t("daly_ranks.tsv").set_index("set")
N["ranks"] = {}
for s in ["combined", "combined_all_entries", "lysosome", "whole_cell"]:
    x = rk.loc[s]
    top = [y.split(":")[0].split("|")[0] for y in x.top5.split(";")]
    vals = [float(y.rsplit(":", 1)[1]) for y in x.top5.split(";")]
    N["ranks"][s] = {"n": int(x.n), "gdap2_rank": int(x.gdap2_rank), "gdap2_score": r(x.gdap2_score),
                     "top3": top[:3], "top3_scores": [r(v) for v in vals[:3]]}

cl = t("daly_clones.tsv")
N["clones"] = {f"{x.gene}_{x.clone}": {"n": int(x.n), "mean": r(x["mean"]), "fractions": x.fractions,
                                       "values": [r(float(v)) for v in str(x["values"]).split(",") if v != "nan"]}
               for _, x in cl.iterrows()}
# clone-level test: the lysosomal pairs averaged within each knockout clone, then the two clone means tested against 0
cm = cl[cl.gene == "GDAP2"]["mean"].to_numpy()
assert len(cm) == 2
ct = stats.ttest_1samp(cm, 0.0)
N["clones"]["GDAP2_clone_level"] = {"n_clones": len(cm), "mean": r(cm.mean()), "t": r(ct.statistic, 2),
                                    "p": r(ct.pvalue, 2)}
pairs = t("daly_pairs.tsv")
g = pairs[(pairs.gene == "GDAP2") & (pairs.contrast == "lyso_wt")]
N["gdap2_lyso_wt_pairs"] = {"min_abs": r(g.log2fc.abs().min()), "max_neg": r(g.log2fc.min())}

lm = t("daly_lyso_minus_whole.tsv").iloc[0]
N["lyso_minus_whole"] = {"n": int(lm.n), "gdap2": r(lm.gdap2), "pct_below": r(lm.pct_below, 1),
                         "median": r(lm["median"])}

# Panel C set: at least 2 unique peptides in both compartments, at least 5 of 7 lysosome pairs, all 3 whole-cell pairs
sc = P[(P.uniq_lyso >= 2) & (P.uniq_whole >= 2) & (P.lyso_wt_n >= 5) & (P.whole_wt_n == 3)]
N["scatter"] = {"n": len(sc), "min_lyso_pairs": 5}

# Ragulator and mTORC1: lysosome against whole cell (knockout vs wild type)
nm = N["daly_normalised"]
rag = ["LAMTOR1", "LAMTOR2", "LAMTOR5"]
N["ragulator"] = {"lyso_min": min(nm[g]["lyso_wt"]["mean"] for g in rag),
                  "lyso_max": max(nm[g]["lyso_wt"]["mean"] for g in rag),
                  "whole_min": min(nm[g]["whole_wt"]["mean"] for g in rag),
                  "whole_max": max(nm[g]["whole_wt"]["mean"] for g in rag)}
nr = N["daly_raw"]
N["ragulator_raw"] = {"lyso_min": min(nr[g]["lyso_wt"]["mean"] for g in rag),
                      "lyso_max": max(nr[g]["lyso_wt"]["mean"] for g in rag)}

# ------------------------------------------------------------------ mouse fibroblast lysosome IPs (Pal et al. 2023)
pl = t("pal_lysoip.tsv").set_index("gene")
N["pal"] = {g: {"enrich_wt": r(x.enrich_wt_geo, 2), "enrich_d620n": r(x.enrich_d620n_geo, 2),
                "rank": None if pd.isna(x.rank_geo) else int(x.rank_geo),
                "wcl_d620n_vs_wt": r(x.wcl_d620n_vs_wt, 2), "ip_d620n_vs_wt": r(x.ip_d620n_vs_wt, 2)}
            for g, x in pl.iterrows()}
ps = t("pal_summary.tsv").iloc[0]
N["pal_summary"] = {"protein_groups": int(ps.protein_groups), "complete_24": int(ps.complete_24),
                    "runs_per_group": 6}

(A / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print("wrote", A / "numbers.json")
