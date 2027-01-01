"""FinnGen R12 loss-of-function burden results for PLOD2 across all endpoints.

    python3 -I analysis/plod2-osteoarthritis/01_finngen_lof.py

Reads the public FinnGen R12 LoF burden file (regenie burden test; one row per gene mask and endpoint), keeps the PLOD2
rows, joins endpoint names and case counts from the R12 manifest, and records the mask content from the variant list.
Writes results/lof_plod2_endpoints.tsv and results/lof.json.
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "plod2-osteoarthritis"
DL = DATA / SLUG / "dl" / "finngen_r12"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(parents=True, exist_ok=True)
GENE = "PLOD2"

# Stream the 360 MB file through gzip and awk (fast), keeping the header and the PLOD2 mask rows (ID column 4).
cmd = f"gzip -dc '{DL / 'finngen_R12_lof.txt.gz'}' | awk -F'\\t' 'NR==1 || $4 ~ /^{GENE}\\./'"
txt = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout
lines = [l.split("\t") for l in txt.rstrip("\n").split("\n")]
L = pd.DataFrame(lines[1:], columns=lines[0])
if L.empty:
    raise SystemExit(f"ERROR: no {GENE} rows in the FinnGen LoF file")
for c in ("GENPOS", "A1FREQ", "N", "BETA", "SE", "CHISQ", "LOG10P"):
    L[c] = pd.to_numeric(L[c], errors="coerce")
if L.ID.nunique() != 1:
    raise SystemExit(f"ERROR: expected one {GENE} mask, found {sorted(L.ID.unique())}")
L["OR"] = np.exp(L.BETA)
L["OR_lo"] = np.exp(L.BETA - 1.96 * L.SE)
L["OR_hi"] = np.exp(L.BETA + 1.96 * L.SE)
L["P"] = 10 ** (-L.LOG10P)

man = pd.read_csv(DL / "finngen_R12_manifest.tsv", sep="\t")
man = man.rename(columns={"phenocode": "PHENO", "phenotype": "name", "num_cases": "cases", "num_controls": "controls"})
L = L.merge(man[["PHENO", "name", "category", "cases", "controls"]], on="PHENO", how="left")
missing = L[L.cases.isna()].PHENO.tolist()
if missing:
    print(f"WARNING: {len(missing)} endpoints not in the manifest: {missing[:10]}", file=sys.stderr)
L = L.sort_values("PHENO").reset_index(drop=True)
L[["PHENO", "name", "category", "cases", "controls", "ID", "A1FREQ", "N", "BETA", "SE", "LOG10P", "P", "OR", "OR_lo",
   "OR_hi"]].to_csv(OUT / "lof_plod2_endpoints.tsv", sep="\t", index=False, float_format="%.6g")

# Mask content.
var = {}
for line in open(DL / "finngen_R12_lof_variants.txt"):
    g, v = line.rstrip("\n").split("\t")[:2]
    var[g] = v.split(",")
mask = var[GENE]

KEY = {  # endpoint -> short label used in the figure and the text
    "M13_ARTHROSIS_INCLAVO": "osteoarthritis, any (including primary care)",
    "M13_ARTHROSIS": "osteoarthritis, hospital records",
    "M13_ARTHTROSIS_COX": "hip osteoarthritis",
    "M13_ARTHROSIS_KNEE": "knee osteoarthritis",
    "M13_ARTHTROSIS_COX_PRIM_HIPSURG": "primary hip osteoarthritis with surgery",
    "M13_ARTHROSIS_KNEE_PRIM_KNEESURG": "primary knee osteoarthritis with surgery",
    "M13_RHEUMA": "rheumatoid arthritis",
    "M13_GOUT": "gout",
    "ST19_FRACT_FOREA": "forearm fracture",
    "M13_OSTEOPOROSIS": "osteoporosis",
    # exploratory, for the tolerability question (nominal P values among 2,466 endpoints, no correction)
    "ST19_FRACT_FEMUR": "femur fracture",
    "OSTEOPOROSIS_FRACTURE_FG": "osteoporosis with pathological fracture",
    "ST19_FRACT_WRIST_HAND_LEVEL": "wrist and hand fracture",
    "G6_CARPTU": "carpal tunnel syndrome",
    "K11_FIBROCHIRLIV": "liver fibrosis and cirrhosis",
    "H7_GLAUCOMA": "glaucoma",
}
res = {"mask_id": L.ID.iloc[0], "mask_variants": mask, "n_mask_variants": len(mask), "n_endpoints": int(len(L)),
       "endpoints": {}}
for ph, label in KEY.items():
    s = L[L.PHENO == ph]
    if s.empty:
        print(f"WARNING: endpoint {ph} absent from the {GENE} rows", file=sys.stderr)
        continue
    r = s.iloc[0]
    res["endpoints"][ph] = {"label": label, "name": r["name"], "cases": int(r.cases), "controls": int(r.controls),
                            "N": int(r.N), "A1FREQ": float(r.A1FREQ), "beta": float(r.BETA), "se": float(r.SE),
                            "OR": float(r.OR), "OR_lo": float(r.OR_lo), "OR_hi": float(r.OR_hi), "p": float(r.P),
                            "lower_odds_pct": 100 * (1 - float(r.OR))}
main = res["endpoints"]["M13_ARTHROSIS_INCLAVO"]
res["carriers_est"] = round(2 * main["A1FREQ"] * main["N"])

# Phenome-wide view: Bonferroni threshold over all endpoints tested, ranks of the osteoarthritis endpoints.
bonf = 0.05 / len(L)
res["bonferroni_p"] = bonf
Ls = L.sort_values("LOG10P", ascending=False).reset_index(drop=True)
sig = Ls[Ls.P < bonf]
res["n_bonferroni"] = int(len(sig))
res["bonferroni_endpoints"] = [{"PHENO": a, "name": b, "OR": float(c), "p": float(d)}
                               for a, b, c, d in zip(sig.PHENO, sig.name, sig.OR, sig.P)]
res["n_bonferroni_protective"] = int((sig.BETA < 0).sum())
res["top10"] = [{"PHENO": a, "name": b, "OR": float(c), "p": float(d)}
                for a, b, c, d in zip(Ls.PHENO[:10], Ls.name[:10], Ls.OR[:10], Ls.P[:10])]
res["rank_of"] = {ph: int(Ls.index[Ls.PHENO == ph][0]) + 1 for ph in KEY if (Ls.PHENO == ph).any()}
# The osteoarthritis group, by endpoint code: osteoarthritis (M13_ARTHROSIS*, M13_ARTHTROSIS*, PRIM_*ARTHROSIS) and the
# arthropathy group that contains it (M13_ARTHROPATHIES, anchored so that M13_POLYARTHROPATHIES, the inflammatory
# polyarthropathies, stays outside). The same pattern colors Fig. 1C (05_figures.py).
OA_GROUP = "ARTHROSIS|ARTHTROSIS|^M13_ARTHROPATHIES$"
res["oa_group_regex"] = OA_GROUP
res["n_endpoints_1000_cases"] = int((L.cases >= 1000).sum())


def first_outside(pattern, k=0):
    """k-th lowest-p endpoint (0 = lowest) whose code does not match the pattern, with its rank among all endpoints."""
    out = Ls[~Ls.PHENO.str.contains(pattern, regex=True)]
    return {"PHENO": out.PHENO.iloc[k], "name": out.name.iloc[k], "OR": float(out.OR.iloc[k]),
            "p": float(out.P.iloc[k]), "rank": int(out.index[k]) + 1}


# First endpoint outside the group, and first endpoint unrelated to osteoarthritis (also excluding the drug-purchase
# endpoint for glucosamine, which is taken for osteoarthritis).
res["first_non_oa"] = first_outside(OA_GROUP)
res["first_non_oa_related"] = first_outside(OA_GROUP + "|GLUCOSAMINE")
res["second_non_oa_related"] = first_outside(OA_GROUP + "|GLUCOSAMINE", k=1)
json.dump(res, open(OUT / "lof.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: res[k] for k in ("mask_id", "mask_variants", "n_endpoints", "carriers_est", "n_bonferroni",
                                      "first_non_oa", "first_non_oa_related", "second_non_oa_related")}, indent=1))
for ph, e in res["endpoints"].items():
    print(f"{ph:36s} OR {e['OR']:.3f} ({e['OR_lo']:.3f}-{e['OR_hi']:.3f}) p {e['p']:.3g} cases {e['cases']}")
for s in res["bonferroni_endpoints"]:
    print("bonferroni:", s)
