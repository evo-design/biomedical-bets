"""LDLR Leu164Pro and the VLDL-competition readout of a multiplexed LDLR map (HeLa landing-pad cells).

Inputs: DATA/mavedb/00001269-{a,b,c}-1.csv (LDL uptake, surface abundance, LDL uptake with excess VLDL; each scaled so
that nonsense variants score about 0 and synonymous variants about 1), results/clinvar_ldlr.tsv (01_clinvar.py),
DATA/clinvar/vcv_251252.xml (ClinVar record of Leu164Pro).
Outputs (results/):
  input_sha256.tsv      SHA-256 of the inputs
  ldlr_scores.tsv       every variant with its three scores and standard errors
  window_164.tsv        missense variants at residues 159-169 measured in all three readouts, with gate calls
  clinvar_groups.tsv    ClinVar label groups (and synonymous variants) with complete, retained, and low counts
  flagged_vus.tsv       uncertain variants that are retained but low with VLDL
  scores_summary.json   counts, tests, and values used on the page
"Retained" means uptake > 0.75 and surface > 0.75; "low with VLDL" means uptake with VLDL < 0.25.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
IN = DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)
G, LOW = 0.75, 0.25
ONE = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K",
           Met="M", Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V", Ter="*")

sha = []
for p in sorted(list((IN / "mavedb").glob("*.csv")) + [IN / "zhou" / "LDLR_PE_SuppTable.xlsx",
                                                      IN / "clinvar" / "vcv_251252.xml",
                                                      IN / "clinvar" / "variant_summary.txt.gz"]):
    h = hashlib.sha256()
    with open(p, "rb") as f:   # streamed: the ClinVar variant summary is about 0.46 GB
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    sha.append((p.relative_to(IN).as_posix(), h.hexdigest()))
pd.DataFrame(sha, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

frames = {}
for s, name in [("a", "uptake"), ("b", "surface"), ("c", "vldl")]:
    df = pd.read_csv(IN / "mavedb" / f"00001269-{s}-1.csv")
    df = df[df["hgvs_pro"].notna() & (df["hgvs_pro"] != "NA")]
    df = df[["hgvs_pro", "score", "se"]].rename(columns={"score": name, "se": name + "_se"})
    if df["hgvs_pro"].duplicated().any():
        raise SystemExit(f"duplicated hgvs_pro in score set {s}")
    frames[name] = df.set_index("hgvs_pro")
m = frames["uptake"].join(frames["surface"], how="outer").join(frames["vldl"], how="outer").reset_index()
p = m["hgvs_pro"].str.extract(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=|del)$")
m["ref"], m["pos"], m["alt"] = p[0], pd.to_numeric(p[1]), p[2]
m = m[m["ref"].notna()].copy()
m["pos"] = m["pos"].astype(int)
m["kind"] = np.select([m["alt"] == "=", m["alt"] == "del", m["alt"] == "Ter"], ["syn", "del", "stop"], "mis")
m["vid1"] = [ONE.get(r, "?") + str(q) + ONE.get(a, "?") if k == "mis" else "" for r, q, a, k in
             zip(m["ref"], m["pos"], m["alt"], m["kind"])]
m = m.sort_values(["pos", "kind", "alt"]).reset_index(drop=True)
m.to_csv(RES / "ldlr_scores.tsv", sep="\t", index=False, float_format="%.6g")

mis = m[m["kind"] == "mis"]
comp = mis.dropna(subset=["uptake", "surface", "vldl"])
ret = comp[(comp["uptake"] > G) & (comp["surface"] > G)]

# Leu164Pro and residue 164
r = m[m["hgvs_pro"] == "p.Leu164Pro"].iloc[0]
syn164 = m[m["hgvs_pro"] == "p.Leu164="].iloc[0]
win = comp[(comp["pos"] >= 159) & (comp["pos"] <= 169)].copy()
win["retained"] = (win["uptake"] > G) & (win["surface"] > G)
win["low"] = win["retained"] & (win["vldl"] < LOW)
win.to_csv(RES / "window_164.tsv", sep="\t", index=False, float_format="%.6g")
site, fl = win[win["pos"] == 164], win[win["pos"] != 164]

# synonymous floor
syn = m[m["kind"] == "syn"].dropna(subset=["uptake", "surface", "vldl"])
syn_ret = syn[(syn["uptake"] > G) & (syn["surface"] > G)]

# ClinVar label groups
cv = pd.read_csv(RES / "clinvar_ldlr.tsv", sep="\t")
el = cv[cv["eligible"]]
sets = {lab: set(el.loc[el["label"] == lab, "protein"]) for lab in ["U", "C", "P", "B"]}
shared = sets["P"] & sets["B"]
groups = []
for lab, name in [("P", "Pathogenic or likely pathogenic"), ("B", "Benign or likely benign"),
                  ("U", "Uncertain significance"), ("C", "Conflicting")]:
    sub = comp[comp["hgvs_pro"].isin(sets[lab])]
    rr = sub[(sub["uptake"] > G) & (sub["surface"] > G)]
    groups.append(dict(label=lab, name=name, proteins=len(sets[lab]), complete=len(sub), retained=len(rr),
                       low=int((rr["vldl"] < LOW).sum())))
groups.append(dict(label="S", name="Synonymous", proteins=None, complete=len(syn), retained=len(syn_ret),
                   low=int((syn_ret["vldl"] < LOW).sum())))
groups.append(dict(label="M", name="All missense", proteins=None, complete=len(comp), retained=len(ret),
                   low=int((ret["vldl"] < LOW).sum())))
gr = pd.DataFrame(groups)
gr["frac_low"] = gr["low"] / gr["retained"]
gr.to_csv(RES / "clinvar_groups.tsv", sep="\t", index=False, float_format="%.6g")
g = gr.set_index("label")
f_pb = fisher_exact([[g.loc["P", "low"], g.loc["P", "retained"] - g.loc["P", "low"]],
                     [g.loc["B", "low"], g.loc["B", "retained"] - g.loc["B", "low"]]])
f_us = fisher_exact([[g.loc["U", "low"], g.loc["U", "retained"] - g.loc["U", "low"]],
                     [g.loc["S", "low"], g.loc["S", "retained"] - g.loc["S", "low"]]], alternative="greater")


def auc_lower(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(((a[:, None] < b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()) / (len(a) * len(b)))


Pp = ret[ret["hgvs_pro"].isin(sets["P"] - shared)]
Bb = ret[ret["hgvs_pro"].isin(sets["B"] - shared)]
auc_pb = auc_lower(Pp["vldl"], Bb["vldl"])

flag = ret[ret["hgvs_pro"].isin(sets["U"]) & (ret["vldl"] < LOW)].sort_values("pos")
flag[["hgvs_pro", "vid1", "pos", "uptake", "uptake_se", "surface", "surface_se", "vldl", "vldl_se"]].to_csv(
    RES / "flagged_vus.tsv", sep="\t", index=False, float_format="%.6g")

# ClinVar record of Leu164Pro
x = (IN / "clinvar" / "vcv_251252.xml").read_text()
ep = re.search(r"classified as (Uncertain significance[^.]*?) by applying ACMG/AMP evidence codes ([^.]*?) as defined by "
               r"the ClinGen Familial Hypercholesterolemia Expert Panel.*?on (\d+ \w+ \d{4})", x, re.S)
if ep is None:
    raise SystemExit("expert-panel statement not found in the ClinVar record")
out = {
    "missense_with_uptake": int(mis["uptake"].notna().sum()), "missense_with_vldl": int(mis["vldl"].notna().sum()),
    "missense_all_three": int(len(comp)), "missense_retained": int(len(ret)), "missense_retained_low": int((ret["vldl"] < LOW).sum()),
    "leu164pro": {k: float(r[k]) for k in ["uptake", "uptake_se", "surface", "surface_se", "vldl", "vldl_se"]},
    "leu164pro_adverse": {"uptake": float(r["uptake"] - 1.96 * r["uptake_se"]),
                          "surface": float(r["surface"] - 1.96 * r["surface_se"]),
                          "vldl": float(r["vldl"] + 1.96 * r["vldl_se"])},
    "leu164_syn": {k: float(syn164[k]) for k in ["uptake", "surface", "vldl"]},
    "res164": {"measured": int(len(site)), "retained": int(site["retained"].sum()), "low": int(site["low"].sum()),
               "low_variants": site[site["low"]]["hgvs_pro"].tolist()},
    "flank": {"measured": int(len(fl)), "retained": int(fl["retained"].sum()), "low": int(fl["low"].sum()),
              "low_variants": fl[fl["low"]]["hgvs_pro"].tolist()},
    "groups": {row["label"]: {k: (None if pd.isna(row[k]) else (float(row[k]) if k == "frac_low" else int(row[k])))
                              for k in ["proteins", "complete", "retained", "low", "frac_low"]} for _, row in gr.iterrows()},
    "fisher_pb_p": float(f_pb.pvalue), "fisher_pb_or": float(f_pb.statistic),
    "fisher_vus_syn_p": float(f_us.pvalue),
    "auc_pb_retained": auc_pb, "auc_n_p": int(len(Pp)), "auc_n_b": int(len(Bb)),
    "flagged_vus": flag["vid1"].tolist(),
    "clinvar_251252": {"expert_panel_call": ep.group(1).strip(), "codes": re.sub(r"\s+", " ", ep.group(2)).strip(),
                       "date": ep.group(3)},
}
(RES / "scores_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1))
