"""Collect every number shown on the page into numbers.json (raw values and the rounded values used in the text)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def r(x, d):
    return round(float(x), d)


smp = pd.read_csv(RES / "samples.tsv", sep="\t")
rmap = pd.read_csv(RES / "run_map.tsv", sep="\t")
cells = pd.read_csv(RES / "cells_by_dataset.tsv", sep="\t")
qc = pd.read_csv(RES / "sample_qc.tsv", sep="\t")
ms = pd.read_csv(RES / "model_summary.tsv", sep="\t")
rox = pd.read_csv(RES / "rox.tsv", sep="\t")
ident = pd.read_csv(RES / "identity.tsv", sep="\t")
sc = pd.read_csv(RES / "sex_contrast.tsv", sep="\t")

N = {}
# ---------------------------------------------------------------- design
assert (rmap["n_runs"] == 1).all(), "a tissue x sex x age group spans several runs"
N["design"] = {
    "n_libraries": len(smp), "n_runs": int(smp["run"].nunique()),
    "libraries_per_run": sorted(set(smp.groupby("run").size().tolist())),
    "libraries_per_group": sorted(set(rmap["n_samples"].tolist())),
    "groups_per_run": sorted(set(rmap.groupby("run").size().tolist())),
    "run_map": {f"{t.tissue}_{t.sex}_{t.age}": int(t.run) for t in rmap.itertuples()},
    "each_group_one_run": bool((rmap["n_runs"] == 1).all()),
    "n_groups": len(rmap), "ages_days": [5] + sorted(rmap["age"].unique().tolist()), "runs": sorted(smp["run"].unique().tolist()),
    "age_step_days": int(sorted(rmap["age"].unique())[1] - sorted(rmap["age"].unique())[0]),
}
# shared runs between sexes within a tissue
shared = {}
for tis, d in rmap.groupby("tissue"):
    pairs = []
    for run, g in d.groupby("run"):
        if g["sex"].nunique() == 2:
            pairs.append({"run": int(run), "groups": sorted(f"{s}_{a}" for s, a in zip(g["sex"], g["age"]))})
    shared[tis] = pairs
N["design"]["shared_runs"] = shared
# ---------------------------------------------------------------- cells
c5 = cells[cells["age"] == 5]
assert (c5["dataset"] == "FCA").all() and (cells[cells["dataset"] == "FCA"]["age"] == 5).all()
N["cells"] = {t: {"day5_fca": int(c5[c5["tissue"] == t]["n_cells"].sum()),
                  "afca_30_70": int(cells[(cells["tissue"] == t) & (cells["dataset"] == "AFCA")]["n_cells"].sum()),
                  "all_nuclei": int(cells[cells["tissue"] == t]["n_cells"].sum())}
              for t in ("head", "body")}
# ---------------------------------------------------------------- age models
def get(tis, ct):
    return ms[(ms["tissue"] == tis) & (ms["cell_type"] == ct)].iloc[0]


foc = {"cns_neuron": get("head", "CNS neuron"), "glia": get("head", "glial cell"),
       "ensheathing_glia": get("head", "ensheathing glial cell")}
N["models"] = {k: {"rho": v["rho"], "rho_2dp": r(v["rho"], 2), "rho_3dp": r(v["rho"], 3), "n_genes": int(v["n_genes"]),
                   "n_libraries": int(v["n_libraries"]), "fdr05_A": int(v["n_fdr05_A"]), "fdr05_B": int(v["n_fdr05_B"])}
               for k, v in foc.items()}
N["models"]["n_cell_types"] = len(ms)
N["models"]["n_cell_types_head"] = int((ms["tissue"] == "head").sum())
N["models"]["n_cell_types_body"] = int((ms["tissue"] == "body").sum())
N["models"]["rho_range_2dp"] = [r(ms["rho"].min(), 2), r(ms["rho"].max(), 2)]
N["models"]["rho_median_2dp"] = r(ms["rho"].median(), 2)
N["models"]["df_A"] = int(foc["glia"]["df_A"])
N["models"]["df_B"] = int(foc["glia"]["df_B"])
N["identity_max_abs_diff"] = float(ident["max_abs_diff"].max())
N["identity_n_cell_types"] = len(ident)
# ---------------------------------------------------------------- roX
def rx(tis, ct, gene):
    return rox[(rox["tissue"] == tis) & (rox["cell_type"] == ct) & (rox["gene"] == gene)].iloc[0]


g2 = rx("head", "glial cell", "lncRNA:roX2")
g1 = rx("head", "glial cell", "lncRNA:roX1")
n1 = rx("head", "CNS neuron", "lncRNA:roX1")
r1 = rox[rox["gene"] == "lncRNA:roX1"]
big = r1.loc[r1["t_B"].abs().idxmax()]
N["rox"] = {"glia_rox2_tA_2dp": r(g2["t_A"], 2), "glia_rox2_fdrA_3dp": r(g2["fdr_A"], 3),
            "glia_rox1_tB_1dp": r(g1["t_B"], 1), "glia_rox1_tA_1dp": r(g1["t_A"], 1),
            "neuron_rox1_tB_1dp": r(n1["t_B"], 1), "neuron_rox1_tA_1dp": r(n1["t_A"], 1),
            "max_abs_rox1_tB_0dp": r(abs(big["t_B"]), 0), "max_abs_rox1_tB_1dp": r(abs(big["t_B"]), 1),
            "max_abs_rox1_tB_cell": f"{big['tissue']} {big['cell_type']}",
            "max_abs_rox1_tA_1dp": r(r1["t_A"].abs().max(), 1),
            "n_rox1_fdrB_05": int((r1["fdr_B"] < 0.05).sum()), "n_rox1_fdrA_05": int((r1["fdr_A"] < 0.05).sum()),
            "n_rox1_types": len(r1)}
# ---------------------------------------------------------------- sex-contrast test
W = sc.pivot_table(index=["tissue", "cell_type"], columns="age", values="median_abs_t").dropna()
W["min_age"] = W[[30, 50, 70]].idxmin(axis=1)
st = {}
for tis, same in (("head", 30), ("body", 70)):
    w = W.loc[tis]
    st[tis] = {"same_run_age": same, "n_types": len(w), "n_min_at_same_run": int((w["min_age"] == same).sum()),
               "min_age_counts": {int(k): int(v) for k, v in w["min_age"].value_counts().items()}}
N["sex_contrast"] = st
# ---------------------------------------------------------------- per-library QC by group
g = qc.groupby(["tissue", "sex", "age"]).agg(run=("run", "first"), med_counts=("median_counts", "median"),
                                              nuclei=("n_cells", "sum")).reset_index()
N["qc"] = {f"{t.tissue}_{t.sex}_{t.age}": {"run": int(t.run), "median_counts_0dp": r(t.med_counts, 0),
                                            "nuclei": int(t.nuclei)} for t in g.itertuples()}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
