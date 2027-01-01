"""Arg63 at the GKRP interface in PDB 4LC9, and an interface check of the interaction map.

Inputs: DATA/pdb/4LC9.pdb (chain B, human GCK; chain A, rat GKRP), results/site_ranking.tsv (02_scores.py).
Outputs (results/):
  gck_min_dist_to_gkrp.tsv   minimum heavy-atom distance from each GCK residue to GKRP
  structure_summary.json     Arg63 contact, interface residues, and the interface-versus-rest comparison
The check: GCK residues within 4 A of GKRP should, as a group, have lower median interaction scores (among sites
with at least four retained substitutions) than residues away from the interface (one-sided Mann-Whitney test).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
RES = HERE / "results"
atoms = []
for line in open(DATA / SLUG / "pdb" / "4LC9.pdb"):
    if line.startswith("ATOM"):
        el = line[76:78].strip() or line[12:16].strip()[0]
        if el == "H":
            continue
        atoms.append((line[21], int(line[22:26]), line[17:20], line[12:16].strip(),
                      float(line[30:38]), float(line[38:46]), float(line[46:54])))
A = pd.DataFrame(atoms, columns=["chain", "resi", "resn", "atom", "x", "y", "z"])
gk, gkrp = A[A["chain"] == "B"], A[A["chain"] == "A"]
X = gkrp[["x", "y", "z"]].values


def nearest(sub):
    d = np.sqrt(((sub[["x", "y", "z"]].values[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    i, j = np.unravel_index(d.argmin(), d.shape)
    return float(d.min()), sub.iloc[i]["atom"], gkrp.iloc[j]["resn"], int(gkrp.iloc[j]["resi"]), gkrp.iloc[j]["atom"]


rows = []
for r in sorted(gk["resi"].unique()):
    sub = gk[gk["resi"] == r]
    d, a, rn, ri, ra = nearest(sub)
    rows.append(dict(pos=int(r), resn=sub["resn"].iloc[0], min_dist=d, gck_atom=a, gkrp_res=f"{rn}{ri}", gkrp_atom=ra))
md = pd.DataFrame(rows)
md.to_csv(RES / "gck_min_dist_to_gkrp.tsv", sep="\t", index=False, float_format="%.4f")
ne = nearest(gk[(gk["resi"] == 63) & (gk["atom"] == "NE")])
iface = md[md["min_dist"] <= 4.0]["pos"].tolist()
# C-alpha trace of both chains plus the Arg63 NE and GKRP Phe465 CE1 atoms, for the figure
ca = A[(A["atom"] == "CA") | ((A["chain"] == "B") & (A["resi"] == 63) & (A["atom"] == "NE"))
       | ((A["chain"] == "A") & (A["resi"] == 465) & (A["atom"] == "CE1"))]
ca = ca.sort_values(["chain", "resi", "atom"])
ca.to_csv(RES / "ca_trace.tsv", sep="\t", index=False, float_format="%.3f")

rk = pd.read_csv(RES / "site_ranking.tsv", sep="\t").set_index("pos")
rk = rk[rk.index.isin(md["pos"])]
rk["interface"] = rk.index.isin(iface)
x, y = rk[rk["interface"]]["median"], rk[~rk["interface"]]["median"]
u = stats.mannwhitneyu(x, y, alternative="less")
ri = rk[rk["interface"]].sort_values("median", kind="mergesort")
rk[["n", "median", "rank", "interface"]].to_csv(RES / "interface_sites.tsv", sep="\t", float_format="%.6g")
out = {
    "arg63_ne_dist": ne[0], "arg63_ne_partner": f"{ne[2]}{ne[3]} {ne[4]}",
    "arg63_min_dist": float(md.loc[md["pos"] == 63, "min_dist"].iloc[0]),
    "n_interface_residues": len(iface), "interface_residues": iface,
    "n_interface_ranked": int(len(x)), "n_other_ranked": int(len(y)),
    "interface_median_of_medians": float(x.median()), "other_median_of_medians": float(y.median()),
    "mwu_p_one_sided": float(u.pvalue),
    "interface_order": [int(p) for p in ri.index], "arg63_first_among_interface": bool(ri.index[0] == 63),
    "second_interface_pos": int(ri.index[1]), "second_interface_median": float(ri.iloc[1]["median"]),
    "dist_215": float(md.loc[md["pos"] == 215, "min_dist"].iloc[0]),
}
(RES / "structure_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
