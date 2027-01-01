"""Collect every number shown on the page into numbers.json (values computed from results/)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


out = {}
cell = pd.read_csv(R / "celltypes.tsv", sep="\t")
for ds in ["islet48", "hpap", "tms_mouse"]:
    t = cell[cell.dataset == ds].set_index("cell_type")
    out[ds] = {ct: {k: r[k] for k in ["cells", "donors", "FMO3_counts", "FMO3_pos", "FMO3_cpm", "FMO3_share", "FMO1_counts",
                                      "FMO1_cpm", "FMO1_pos", "FMO5_cpm"] if k in r and pd.notna(r[k])}
               for ct, r in t.iterrows()}
    out[ds]["total_cells"] = int(t["cells"].sum())
    out[ds]["total_donors"] = int(cell[cell.dataset == ds]["donors"].max())
    s = out[ds]["stellate"]
    s["frac_pos"] = s["FMO3_pos"] / s["cells"]
    s["counts_per_cell"] = s["FMO3_counts"] / s["cells"]
    if out[ds]["beta"]["FMO3_cpm"] > 0:
        out[ds]["stellate_over_beta_FMO3"] = s["FMO3_cpm"] / out[ds]["beta"]["FMO3_cpm"]
    if out[ds]["beta"].get("FMO1_cpm", 0) > 0:
        out[ds]["stellate_over_beta_FMO1"] = s["FMO1_cpm"] / out[ds]["beta"]["FMO1_cpm"]
out["tms_mouse"]["beta"]["FMO1_frac_pos"] = out["tms_mouse"]["beta"]["FMO1_pos"] / out["tms_mouse"]["beta"]["cells"]
out["tms_mouse"]["mice"] = out["tms_mouse"]["total_donors"]

st = pd.read_csv(R / "sign_tests.tsv", sep="\t")
out["sign_tests"] = {f"{r.dataset}_{r.gene}_{r.first}_min{r.min_cells}": dict(wins=r.wins, losses=r.losses, ties=r.ties,
                                                                              pairs=r.wins + r.losses + r.ties, p=r.p_sign)
                     for r in st.itertuples()}
dp = pd.read_csv(R / "donor_pairs.tsv", sep="\t")
out["donor_pairs"] = {ds: dict(n=len(g), beta_FMO3_zero=int((g.beta_FMO3_cpm == 0).sum()),
                               stellate_FMO3_zero=int((g.stellate_FMO3_cpm == 0).sum()))
                      for ds, g in dp.groupby("dataset")}

rep = pd.read_csv(R / "replication.tsv", sep="\t").set_index("dataset")
out["replication"] = {ds: r.to_dict() for ds, r in rep.iterrows()}
three = rep.loc[["segerstolpe", "muraro", "enge"]]
out["replication_three"] = dict(beta_cells=int(three.n_beta.sum()), beta_FMO3_counts=float(three.beta_FMO3_counts.sum()),
                                stellate_cells=int(three.n_stellate.sum()),
                                stellate_FMO3_pos=int(three.stellate_FMO3_pos.sum()),
                                stellate_FMO3_counts=float(three.stellate_FMO3_counts.sum()))
out["replication"]["lawlor"]["beta_frac_detected_pct"] = 100 * rep.loc["lawlor", "beta_frac_detected"]
out["replication"]["lawlor"]["stellate_frac_detected_pct"] = 100 * rep.loc["lawlor", "stellate_frac_detected"]

tos = pd.read_csv(R / "tosti.tsv", sep="\t", index_col=0)["value"].to_dict()
out["tosti"] = tos
td = pd.read_csv(R / "tosti_donors.tsv", sep="\t")
out["tosti"]["donor_age_min"], out["tosti"]["donor_age_max"] = float(td.age.min()), float(td.age.max())
out["tosti"]["adult_donors"] = int((td.age >= 18).sum())
out["tosti"]["fold_noendo"] = tos["stellate_cpm_noendo"] / tos["beta_cpm_noendo"]
out["tosti"]["stellate_over_beta_FMO1"] = tos["stellate_FMO1_cpm"] / tos["beta_FMO1_cpm"]
tc = pd.read_csv(R / "tosti_clusters.tsv", sep="\t", index_col=0)
out["tosti"]["acinar_share"] = float(tc.loc[[i for i in tc.index if i.startswith("Acinar")], "FMO3_share"].sum())

so = pd.read_csv(R / "sorted.tsv", sep="\t")
ab = so[so["sample"].str.startswith("Adult Beta")]
aa = so[so["sample"].str.startswith("Adult Alpha")]
out["sorted"] = dict(adult_beta_samples=len(ab), adult_beta_FMO3_zero=int((ab.FMO3 == 0).sum()),
                     adult_beta_FMO1_zero=int((ab.FMO1 == 0).sum()), adult_alpha_samples=len(aa),
                     adult_alpha_FMO3_zero=int((aa.FMO3 == 0).sum()),
                     adult_beta_COL1A1_max=float(ab.COL1A1.max()), adult_beta_PDGFRB_max=float(ab.PDGFRB.max()))

out["lcm"] = pd.read_csv(R / "lcm.tsv", sep="\t", index_col=0)["value"].to_dict()
ld = pd.read_csv(R / "lcm_donors.tsv", sep="\t")
out["lcm"]["donors_fmo3_lower"] = int((ld.FMO3 < 0).sum())
out["lcm"]["donors_beta_lower"] = int((ld.beta < 0).sum())
out["lcm"]["fmo3_diff_median"] = float(ld.FMO3.median())
out["lcm"]["beta_diff_median"] = float(ld.beta.median())
out["lcm"]["donors_one_islet"] = int(((ld.n_pos == 1) | (ld.n_neg == 1)).sum())   # one islet of either kind

ca = pd.read_csv(R / "cptac_associations.tsv", sep="\t")
out["cptac"] = {g: {r.feature.replace("panel:", "panel_"): dict(n=r.n, spearman=r.spearman, rank_partial=r.rank_partial)
                    for r in t.itertuples()} for g, t in ca.groupby("group")}
cp = pd.read_csv(R / "cptac_partial.tsv", sep="\t")
out["cptac_partial"] = {f"{r.group}: {r.test}": dict(n=r.n, r=r.r, p=r.p) for r in cp.itertuples()}

# human RNA datasets with cell-type resolution: two atlases, four smaller islet sets, sorted cells, whole-pancreas nuclei;
# beta cells are near zero (beta/stellate below 0.1 or no beta counts) in all but the Fluidigm C1 set
ratios = [out["islet48"]["beta"]["FMO3_cpm"] / out["islet48"]["stellate"]["FMO3_cpm"],
          out["hpap"]["beta"]["FMO3_cpm"] / out["hpap"]["stellate"]["FMO3_cpm"]]
ratios += [rep.loc[k, "beta_over_stellate"] for k in ["segerstolpe", "muraro", "enge", "lawlor"]]
ratios += [0.0 if out["sorted"]["adult_beta_FMO3_zero"] == out["sorted"]["adult_beta_samples"] else 1.0,
           tos["beta_cpm"] / tos["stellate_cpm"]]
out["human_datasets"] = len(ratios)
out["human_datasets_beta_low"] = int(sum(r < 0.1 for r in ratios))
(A / "numbers.json").write_text(json.dumps(clean(out), indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
