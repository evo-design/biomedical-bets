"""Leu164Pro in two independent genome-editing screens of LDL uptake at the endogenous LDLR locus.

Input: DATA/zhou/LDLR_PE_SuppTable.xlsx, Table S4 of Zhou et al. 2026: per-substitution scores from HCT116 prime-editing
screens (LDLR-FL BEAN score, normalized; LDLR137-219 BEAN score) and from the HepG2 base-editing screen of Ryu et al. 2024 (BEAN score), with
ClinVar labels; results/ldlr_scores.tsv (02_scores.py) for the multiplexed-map scores.
Lower editing scores mean less LDL uptake (more damaging).
Outputs (results/):
  editing_scores.tsv     missense substitutions with editing scores, joined to the map scores
  editing_summary.json   percentiles of Leu164Pro (including the LDLR137-219 library), P/LP medians, flagged-VUS
                         values, and the group comparison with its residue-centered check
"""
import json
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
RES = HERE / "results"
G, LOW = 0.75, 0.25
COLS = {"Ryu et al 2024 BEAN score": "be_hepg2", "LDLR-FL BEAN score": "pe_hct116",
        "LDLR137-219 BEAN score": "pe_137_219"}

wb = openpyxl.load_workbook(DATA / SLUG / "zhou" / "LDLR_PE_SuppTable.xlsx", read_only=True)
rows = list(wb["Table S4"].iter_rows(values_only=True))
hdr = list(rows[0])
z = pd.DataFrame([r for r in rows[1:] if r[0] is not None], columns=hdr)
# codons installed by the full-length prime-editing library and the AlphaMissense score, both listed in Table S4
l164 = z[z["Variant ID"] == "L164P"].iloc[0]
l164_info = {"pe_original_codon": l164["LDLR-FL Original_nts"], "pe_installed_codon": l164["LDLR-FL Mutated_nts"],
             "alphamissense": float(l164["AlphaMissense"]), "ldlra_repeat": int(l164["LDLRA domain"])}
z = z[["Variant ID", "Starting AA", "Position", "Final AA", "LDLRA domain", "cs_simple"] + list(COLS)].rename(
    columns=COLS | {"Variant ID": "vid1"})
for c in COLS.values():
    z[c] = pd.to_numeric(z[c], errors="coerce")
z["kind"] = np.where(z["Final AA"] == z["Starting AA"], "syn",
                     np.where(z["Final AA"].isin(["*", "_", "X", "Ter"]), "stop", "mis"))
zm = z[z["kind"] == "mis"].copy()

sc = pd.read_csv(RES / "ldlr_scores.tsv", sep="\t")
sc = sc[sc["kind"] == "mis"][["vid1", "hgvs_pro", "pos", "uptake", "surface", "vldl"]]
j = zm.merge(sc, on="vid1", how="left")
j = j.sort_values(["Position", "vid1"])
j[["vid1", "hgvs_pro", "Position", "cs_simple", "be_hepg2", "pe_hct116", "uptake", "surface", "vldl"]].to_csv(
    RES / "editing_scores.tsv", sep="\t", index=False, float_format="%.6g")

flag = pd.read_csv(RES / "flagged_vus.tsv", sep="\t")
out = {"screens": {}, "leu164pro_table_s4": l164_info}
# the smaller prime-editing library covering residues 137 to 219 (same study): Leu164Pro and its percentile there
s137 = zm["pe_137_219"].dropna()
v137 = float(zm.loc[zm["vid1"] == "L164P", "pe_137_219"].iloc[0])
out["pe_137_219"] = {"n_missense": int(len(s137)), "leu164pro": v137, "percentile": float((s137 <= v137).mean()),
                     "pos_min": int(zm.loc[zm["pe_137_219"].notna(), "Position"].min()),
                     "pos_max": int(zm.loc[zm["pe_137_219"].notna(), "Position"].max())}
for c in ["be_hepg2", "pe_hct116"]:
    s = zm[c].dropna()
    v = float(zm.loc[zm["vid1"] == "L164P", c].iloc[0])
    out["screens"][c] = {
        "n_missense": int(len(s)), "leu164pro": v, "percentile": float((s <= v).mean()),
        "plp_median": float(zm.loc[zm["cs_simple"] == "p", c].median()),
        "n_plp": int(zm.loc[zm["cs_simple"] == "p", c].notna().sum()),
        "missense_median": float(s.median()),
        "flagged_vus": {f: (float(zm.loc[zm["vid1"] == f, c].iloc[0])
                            if (zm["vid1"] == f).any() and pd.notna(zm.loc[zm["vid1"] == f, c].iloc[0]) else None)
                        for f in flag["vid1"]},
    }
    vals = {k: x for k, x in out["screens"][c]["flagged_vus"].items() if x is not None}
    out["screens"][c]["n_flagged_scored"] = len(vals)
    out["screens"][c]["n_flagged_bottom_decile"] = int(sum((s <= x).mean() <= 0.10 for x in vals.values()))


def auc_lower(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(((a[:, None] < b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()) / (len(a) * len(b)))


# group comparison: among map-retained variants, VLDL-low versus the rest, in the prime-editing screen; positive control
# compares map uptake < 0.25 with > 0.75
x = j.dropna(subset=["pe_hct116"])
pc_lo, pc_hi = x[x["uptake"] < 0.25]["pe_hct116"], x[x["uptake"] > 0.75]["pe_hct116"]
xr = x.dropna(subset=["uptake", "surface", "vldl"])
xr = xr[(xr["uptake"] > G) & (xr["surface"] > G)]
lo, hi = xr[xr["vldl"] < LOW]["pe_hct116"], xr[xr["vldl"] >= LOW]["pe_hct116"]
# residue check: center each prime-editing score on the mean of all scored missense substitutions at its residue; the
# AUC of the centered scores asks whether the group difference holds within residues, and the AUC of the residue means
# alone asks how much of it comes from which residues are affected
resmean = x.groupby("Position")["pe_hct116"].mean()
xr = xr.assign(resmean=xr["Position"].map(resmean))
xr = xr.assign(centered=xr["pe_hct116"] - xr["resmean"])
low_mask = xr["vldl"] < LOW
out["group_residue"] = {"auc_centered": auc_lower(xr.loc[low_mask, "centered"], xr.loc[~low_mask, "centered"]),
                        "auc_residue_means": auc_lower(xr.loc[low_mask, "resmean"], xr.loc[~low_mask, "resmean"])}
out["group"] = {"n_low": int(len(lo)), "n_rest": int(len(hi)), "auc": auc_lower(lo, hi),
                "p_one_sided": float(mannwhitneyu(lo, hi, alternative="less").pvalue),
                "posctrl_n_lo": int(len(pc_lo)), "posctrl_n_hi": int(len(pc_hi)), "posctrl_auc": auc_lower(pc_lo, pc_hi)}
(RES / "editing_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
