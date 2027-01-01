"""FinnGen R12 loss-of-function burden results for COL9A3 and its paralogs COL9A1 and COL9A2 across all endpoints.

    python3 -I analysis/col9a3-retinal-detachment/01_finngen_lof.py

Reads the public FinnGen R12 LoF burden file (regenie burden test; one row per gene mask and endpoint), keeps the rows of
the three type IX collagen genes, joins endpoint names and case counts from the R12 manifest, and records each gene's
mask from the variant list. Writes results/lof_col9_endpoints.tsv and results/lof.json.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "col9a3-retinal-detachment"
DL = DATA / SLUG / "dl" / "finngen_r12"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["COL9A1", "COL9A2", "COL9A3"]

cmd = (f"gzip -dc '{DL / 'finngen_R12_lof.txt.gz'}' | "
       "awk -F'\\t' 'NR==1 || $4 ~ /^COL9A1\\./ || $4 ~ /^COL9A2\\./ || $4 ~ /^COL9A3\\./'")
txt = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout
lines = [l.split("\t") for l in txt.rstrip("\n").split("\n")]
L = pd.DataFrame(lines[1:], columns=lines[0])
for c in ("GENPOS", "A1FREQ", "N", "BETA", "SE", "CHISQ", "LOG10P"):
    L[c] = pd.to_numeric(L[c], errors="coerce")
L["gene"] = L.ID.str.split(".").str[0]
L["OR"] = np.exp(L.BETA)
L["OR_lo"] = np.exp(L.BETA - 1.96 * L.SE)
L["OR_hi"] = np.exp(L.BETA + 1.96 * L.SE)
L["P"] = 10 ** (-L.LOG10P)
man = pd.read_csv(DL / "finngen_R12_manifest.tsv", sep="\t")
man = man.rename(columns={"phenocode": "PHENO", "phenotype": "name", "num_cases": "cases", "num_controls": "controls"})
L = L.merge(man[["PHENO", "name", "category", "cases", "controls"]], on="PHENO", how="left")
L = L.sort_values(["gene", "PHENO"]).reset_index(drop=True)
L[["gene", "PHENO", "name", "category", "cases", "controls", "ID", "A1FREQ", "N", "BETA", "SE", "LOG10P", "P", "OR",
   "OR_lo", "OR_hi"]].to_csv(OUT / "lof_col9_endpoints.tsv", sep="\t", index=False, float_format="%.6g")

var = {}
for line in open(DL / "finngen_R12_lof_variants.txt"):
    g, v = line.rstrip("\n").split("\t")[:2]
    var[g] = v.split(",")

KEY = {
    "H7_RETINALBREAK": "retinal breaks without detachment",
    "H7_RETINALDETACH": "retinal detachments and breaks",
    "H7_RETINALDETACHBREAK": "retinal detachment with retinal break",
    "H7_PERIPHRETINADEGEN": "peripheral retinal degeneration",
    "H7_VITROTH": "other disorders of the vitreous body",
    "H7_CATARACTSENILE": "senile cataract",
    "H7_CATARACTOTHER": "other cataract",
    "H7_MYOPIA": "myopia",
    "H7_GLAUCOMA": "glaucoma",
    "H8_HL_SEN_NAS": "sensorineural hearing loss",
    "M13_ARTHROSIS_INCLAVO": "osteoarthritis",
}
res = {"genes": {}}
for g in GENES:
    S = L[L.gene == g].reset_index(drop=True)
    if S.empty:
        print(f"WARNING: no {g} rows in the FinnGen LoF file", file=sys.stderr)
        res["genes"][g] = {"present": False}
        continue
    d = {"present": True, "mask_id": S.ID.iloc[0], "mask_variants": var.get(g, []), "n_endpoints": int(len(S)),
         "endpoints": {}}
    for ph, label in KEY.items():
        s = S[S.PHENO == ph]
        if s.empty:
            continue
        r = s.iloc[0]
        d["endpoints"][ph] = {"label": label, "cases": int(r.cases), "controls": int(r.controls), "N": int(r.N),
                              "A1FREQ": float(r.A1FREQ), "beta": float(r.BETA), "se": float(r.SE),
                              "OR": float(r.OR), "OR_lo": float(r.OR_lo), "OR_hi": float(r.OR_hi), "p": float(r.P)}
    bonf = 0.05 / len(S)
    Ss = S.sort_values("LOG10P", ascending=False).reset_index(drop=True)
    d["bonferroni_p"] = bonf
    d["bonferroni_endpoints"] = [{"PHENO": a, "name": b, "OR": float(c), "p": float(e)}
                                 for a, b, c, e in zip(Ss.PHENO, Ss.name, Ss.OR, Ss.P) if e < bonf]
    d["top10"] = [{"PHENO": a, "name": b, "OR": float(c), "p": float(e), "cases": int(f)}
                  for a, b, c, e, f in zip(Ss.PHENO[:10], Ss.name[:10], Ss.OR[:10], Ss.P[:10], Ss.cases[:10])]
    d["rank_of"] = {ph: int(Ss.index[Ss.PHENO == ph][0]) + 1 for ph in KEY if (Ss.PHENO == ph).any()}
    rb = d["endpoints"].get("H7_RETINALBREAK")
    if rb:
        d["carriers_est"] = round(2 * rb["A1FREQ"] * rb["N"])
    res["genes"][g] = d
c3 = res["genes"]["COL9A3"]
c3["n_endpoints_1000_cases"] = int(((L.gene == "COL9A3") & (L.cases >= 1000)).sum())
json.dump(res, open(OUT / "lof.json", "w"), indent=1, sort_keys=True)
for g in GENES:
    d = res["genes"][g]
    print(g, d.get("mask_variants"), d.get("n_endpoints"), d.get("carriers_est"))
    for ph, e in d.get("endpoints", {}).items():
        print(f"   {ph:24s} OR {e['OR']:.3f} ({e['OR_lo']:.3f}-{e['OR_hi']:.3f}) p {e['p']:.3g} cases {e['cases']}")
    print("   bonferroni:", d.get("bonferroni_endpoints"))
    print("   top10:", [(t["PHENO"], round(t["OR"], 2), f"{t['p']:.2g}") for t in d.get("top10", [])])
