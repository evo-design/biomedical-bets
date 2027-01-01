"""Glucokinase Arg63: selective loss of GKRP interaction in published yeast maps, and the ClinVar allele Arg63Cys.

Inputs: DATA/mavedb/{00000096-a-1, 00000096-b-1, 00001247-a-1}.csv (activity, abundance, GKRP interaction; each
scaled so that nonsense variants score about 0 and synonymous variants about 1), results/clinvar_gck.tsv (01_clinvar.py).
Outputs (results/):
  input_sha256.tsv        SHA-256 of the inputs
  gck_scores.tsv          variants measured in all three assays (missense, synonymous, nonsense)
  arg63.tsv               every Arg63 substitution with its three scores and standard errors
  window.tsv              missense variants at residues 58-68 with the gate call
  site_ranking.tsv        sites with at least four retained substitutions, ranked by median interaction
  sensitivity.tsv         Arg63 rank under three gate pairs x three variant sets
  delta_ranking.tsv       gate-free ranking by median (interaction - abundance), sites with at least 10 missense
  activity_bins.tsv       share of retained variants with low interaction by activity bin, outside residues 58-68 and 215
  matched_controls.tsv    for each low-interaction Arg63 substitution, 20 activity- and abundance-matched controls
  clinvar_scored.tsv      eligible ClinVar GCK missense alleles with scores, gate calls, and the adverse-shift test
  scores_summary.json     counts and values used on the page

"Retained" means activity > 0.65 and abundance > 0.75; "low interaction" means interaction < 0.25 (central gates).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
IN = DATA / SLUG / "mavedb"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SETS = {"activity": "00000096-a-1.csv", "abundance": "00000096-b-1.csv", "interaction": "00001247-a-1.csv"}
A_GATE, B_GATE, LOW = 0.65, 0.75, 0.25
GATES = [(0.50, 0.58), (0.65, 0.75), (0.80, 0.80)]
PAT = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=|Ter)$")
AA = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
      "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
      "Tyr": "Y", "Val": "V"}

# ---- inputs and their checksums
sha = []
for p in sorted(list(IN.glob("*.csv")) + [DATA / SLUG / "pdb" / "4LC9.pdb"]):
    sha.append((p.relative_to(DATA / SLUG).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest()))
pd.DataFrame(sha, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)


def load(name, fn):
    d = pd.read_csv(IN / fn)
    d = d[d["hgvs_pro"].notna() & (d["hgvs_pro"] != "NA") & d["score"].notna()]
    if d["hgvs_pro"].duplicated().any():
        raise SystemExit(f"duplicated hgvs_pro in {fn}")
    return d[["hgvs_pro", "score", "se"]].rename(columns={"score": name, "se": name + "_se"})


raw_n = {k: int(len(pd.read_csv(IN / v))) for k, v in SETS.items()}
m = None
for k, v in SETS.items():
    t = load(k, v)
    m = t if m is None else m.merge(t, on="hgvs_pro")
p = m["hgvs_pro"].str.extract(PAT)
m["wt"], m["pos"], m["mt"] = p[0], pd.to_numeric(p[1]), p[2]
m = m[m["wt"].notna()].copy()
m["pos"] = m["pos"].astype(int)
m["kind"] = np.where(m["mt"] == "=", "syn", np.where(m["mt"] == "Ter", "non", "mis"))
m = m.sort_values(["pos", "kind", "mt"]).reset_index(drop=True)
m.to_csv(RES / "gck_scores.tsv", sep="\t", index=False, float_format="%.6g")
mis = m[m["kind"] == "mis"].copy()


def retained(df, a=A_GATE, b=B_GATE):
    return df[(df["activity"] > a) & (df["abundance"] > b)]


def ranking(df, a=A_GATE, b=B_GATE, nmin=4):
    g = retained(df, a, b).groupby("pos")["interaction"].agg(n="size", median="median",
                                                             low=lambda x: int((x < LOW).sum()))
    g = g[g["n"] >= nmin].sort_values(["median"], kind="mergesort")
    g["rank"] = np.arange(1, len(g) + 1)
    return g


# ---- Arg63 and its flanks
a63 = mis[mis["pos"] == 63].copy()
a63["retained"] = (a63["activity"] > A_GATE) & (a63["abundance"] > B_GATE)
a63["low"] = a63["interaction"] < LOW
a63 = a63.sort_values("interaction")
a63.to_csv(RES / "arg63.tsv", sep="\t", index=False, float_format="%.6g")
r63 = a63[a63["retained"]]
flank = mis[(mis["pos"] >= 58) & (mis["pos"] <= 68) & (mis["pos"] != 63)]
rflank = retained(flank)
win = mis[(mis["pos"] >= 58) & (mis["pos"] <= 68)].copy()
win["retained"] = (win["activity"] > A_GATE) & (win["abundance"] > B_GATE)
win["low"] = win["interaction"] < LOW
win.to_csv(RES / "window.tsv", sep="\t", index=False, float_format="%.6g")
flank_low = rflank[rflank["interaction"] < LOW]["hgvs_pro"].tolist()

# ---- protein-wide ranking (central gates) and sensitivity
rk = ranking(mis)
rk.to_csv(RES / "site_ranking.tsv", sep="\t", float_format="%.6g")
cv = pd.read_csv(RES / "clinvar_gck.tsv", sep="\t")
in_clinvar = set(cv["protein"])
variant_sets = {
    "all": mis,
    "se_below_0.2": mis[(mis["activity_se"] < 0.2) & (mis["abundance_se"] < 0.2) & (mis["interaction_se"] < 0.2)],
    "without_clinvar": mis[~mis["hgvs_pro"].isin(in_clinvar)],
}
sens = []
for vs, df in variant_sets.items():
    for a, b in GATES:
        g = ranking(df, a, b)
        s = retained(df[df["pos"] == 63], a, b)
        runner = g[g.index != 63].iloc[0]
        sens.append(dict(variant_set=vs, activity_gate=a, abundance_gate=b, n_sites=len(g),
                         arg63_rank=int(g.loc[63, "rank"]) if 63 in g.index else None,
                         arg63_median=float(g.loc[63, "median"]) if 63 in g.index else None,
                         arg63_retained=len(s), arg63_low=int((s["interaction"] < LOW).sum()),
                         runner_up_pos=int(runner.name), runner_up_median=float(runner["median"])))
sens = pd.DataFrame(sens)
sens.to_csv(RES / "sensitivity.tsv", sep="\t", index=False, float_format="%.6g")

# fraction-low view: sites with at least half of >= 4 retained substitutions low
half = rk[rk["low"] / rk["n"] >= 0.5].index.tolist()

# ---- gate-free ranking by median (interaction - abundance)
mis["delta"] = mis["interaction"] - mis["abundance"]
gd = mis.groupby("pos").agg(n=("delta", "size"), median_delta=("delta", "median"))
gd = gd[gd["n"] >= 10].sort_values("median_delta", kind="mergesort")
gd["rank"] = np.arange(1, len(gd) + 1)
gd.to_csv(RES / "delta_ranking.tsv", sep="\t", float_format="%.6g")

# ---- does hyperactivity alone lower the interaction score? (outside residues 58-68 and 215)
ret_all = retained(mis)
far = ret_all[~ret_all["pos"].between(58, 68) & (ret_all["pos"] != 215)]
bins = [(0.65, 1.18), (1.18, 1.5), (1.5, 2.0), (2.0, np.inf)]
ab = []
for lo, hi in bins:
    s = far[(far["activity"] > lo) & (far["activity"] <= hi)]
    ab.append(dict(bin=f"({lo}, {hi}]", lo=lo, hi=hi, n=len(s), n_low=int((s["interaction"] < LOW).sum()),
                   frac_low=float((s["interaction"] < LOW).mean())))
ab = pd.DataFrame(ab)
ab.to_csv(RES / "activity_bins.tsv", sep="\t", index=False, float_format="%.6g")

# ---- matched controls: 20 retained substitutions outside +/-5 nearest in (activity, abundance)
mc = []
for _, r in r63[r63["interaction"] < LOW].iterrows():
    pool = ret_all[(ret_all["pos"] < 58) | (ret_all["pos"] > 68)].copy()
    pool["dist"] = (pool["activity"] - r["activity"]).abs() + (pool["abundance"] - r["abundance"]).abs()
    nn = pool.sort_values(["dist", "hgvs_pro"]).head(20)
    for _, c in nn.iterrows():
        mc.append(dict(focal=r["hgvs_pro"], focal_interaction=r["interaction"], control=c["hgvs_pro"],
                       control_activity=c["activity"], control_abundance=c["abundance"],
                       control_interaction=c["interaction"], dist=c["dist"]))
mc = pd.DataFrame(mc)
mc.to_csv(RES / "matched_controls.tsv", sep="\t", index=False, float_format="%.6g")
mcs = mc.groupby("focal").agg(median=("control_interaction", "median"), max_dist=("dist", "max"),
                              n_lower=("control_interaction", lambda x: 0))
for f in mcs.index:
    s = mc[mc["focal"] == f]
    mcs.loc[f, "n_lower"] = int((s["control_interaction"] < s["focal_interaction"]).sum())

# ---- ClinVar: eligible germline alleles (criteria provided or higher) with all three scores
el = cv[cv["germline"] & cv["criteria"]]
j = el.merge(m[m["kind"] == "mis"], left_on="protein", right_on="hgvs_pro").drop_duplicates("protein").copy()
j["passes_gates"] = (j["activity"] > A_GATE) & (j["abundance"] > B_GATE) & (j["interaction"] < LOW)
j["act_adverse"] = j["activity"] - 1.96 * j["activity_se"]
j["abu_adverse"] = j["abundance"] - 1.96 * j["abundance_se"]
j["int_adverse"] = j["interaction"] + 1.96 * j["interaction_se"]
j["passes_adverse"] = (j["act_adverse"] > A_GATE) & (j["abu_adverse"] > B_GATE) & (j["int_adverse"] < LOW)
j = j.sort_values("protein")
j[["VariationID", "protein", "class", "ClinicalSignificance", "activity", "activity_se", "abundance", "abundance_se",
   "interaction", "interaction_se", "passes_gates", "act_adverse", "abu_adverse", "int_adverse",
   "passes_adverse"]].to_csv(RES / "clinvar_scored.tsv", sep="\t", index=False, float_format="%.6g")

# ---- summary
rc = m[m["hgvs_pro"] == "p.Arg63Cys"].iloc[0]
syn63 = m[m["hgvs_pro"] == "p.Arg63="].iloc[0]
cvr = cv[cv["protein"] == "p.Arg63Cys"].iloc[0]
gn = json.loads((DATA / SLUG / "gnomad" / "7-44153322-G-A.json").read_text())["data"]["variant"]
ac = gn["exome"]["ac"] + gn["genome"]["ac"]
an = gn["exome"]["an"] + gn["genome"]["an"]
hyper63 = int((r63["activity"] > 1.18).sum())
out = {
    "raw_rows": raw_n,
    "n_complete": int(len(m)), "n_missense": int(len(mis)), "n_synonymous": int((m["kind"] == "syn").sum()),
    "n_missense_retained": int(len(ret_all)),
    "arg63": {"measured": int(len(a63)), "retained": int(len(r63)), "low": int(r63["low"].sum()),
              "median_retained": float(r63["interaction"].median()),
              "not_low": r63[~r63["low"]]["hgvs_pro"].tolist(),
              "not_low_interaction": float(r63[~r63["low"]]["interaction"].iloc[0]),
              "hyperactive_118": hyper63, "median_activity_retained": float(r63["activity"].median()),
              "all_retained_median_activity": float(ret_all["activity"].median())},
    "flank": {"measured": int(len(flank)), "retained": int(len(rflank)), "low": len(flank_low),
              "low_variants": flank_low, "median_retained": float(rflank["interaction"].median())},
    "ranking": {"n_sites": int(len(rk)), "arg63_rank": int(rk.loc[63, "rank"]),
                "arg63_median": float(rk.loc[63, "median"]),
                "second_pos": int(rk.index[1]), "second_median": float(rk.iloc[1]["median"]),
                "third_pos": int(rk.index[2]), "third_median": float(rk.iloc[2]["median"]),
                "sites_half_low": half},
    "sensitivity": {"n_combos": int(len(sens)), "n_rank1": int((sens["arg63_rank"] == 1).sum()),
                    "n_sites_min": int(sens["n_sites"].min()), "n_sites_max": int(sens["n_sites"].max())},
    "sens_se": {"retained": int(sens.query("variant_set=='se_below_0.2' and activity_gate==0.65").arg63_retained.iloc[0]),
                "low": int(sens.query("variant_set=='se_below_0.2' and activity_gate==0.65").arg63_low.iloc[0])},
    "sens_noclinvar": {"retained": int(sens.query("variant_set=='without_clinvar' and activity_gate==0.65").arg63_retained.iloc[0]),
                       "low": int(sens.query("variant_set=='without_clinvar' and activity_gate==0.65").arg63_low.iloc[0])},
    "delta": {"n_sites": int(len(gd)), "arg63_rank": int(gd.loc[63, "rank"]),
              "arg63_median_delta": float(gd.loc[63, "median_delta"]),
              "second_pos": int(gd.index[1]), "second_median_delta": float(gd.iloc[1]["median_delta"])},
    "activity_bins": {r["bin"]: {"n": int(r["n"]), "n_low": int(r["n_low"]), "frac_low": float(r["frac_low"])}
                      for _, r in ab.iterrows()},
    "arg63_low_activity": {v: float(a63.loc[a63["hgvs_pro"] == v, "activity"].iloc[0])
                           for v in ["p.Arg63Ile", "p.Arg63Leu", "p.Arg63Phe"]},
    "arg63_low_activity_interaction": {v: float(a63.loc[a63["hgvs_pro"] == v, "interaction"].iloc[0])
                                       for v in ["p.Arg63Ile", "p.Arg63Leu", "p.Arg63Phe"]},
    "matched": {"n_focal": int(len(mcs)), "n_focal_all_controls_higher": int((mcs["n_lower"] == 0).sum()),
                "arg63cys_median": float(mcs.loc["p.Arg63Cys", "median"]),
                "arg63cys_max_dist": float(mcs.loc["p.Arg63Cys", "max_dist"]),
                "arg63cys_n_lower": int(mcs.loc["p.Arg63Cys", "n_lower"])},
    "arg63cys": {"activity": float(rc["activity"]), "activity_se": float(rc["activity_se"]),
                 "abundance": float(rc["abundance"]), "abundance_se": float(rc["abundance_se"]),
                 "interaction": float(rc["interaction"]), "interaction_se": float(rc["interaction_se"]),
                 "act_adverse": float(rc["activity"] - 1.96 * rc["activity_se"]),
                 "abu_adverse": float(rc["abundance"] - 1.96 * rc["abundance_se"]),
                 "int_adverse": float(rc["interaction"] + 1.96 * rc["interaction_se"]),
                 "clinvar_id": int(cvr["VariationID"]), "clinvar_significance": cvr["ClinicalSignificance"],
                 "clinvar_submitters": int(cvr["NumberSubmitters"]), "rsid": int(cvr["RS# (dbSNP)"]),
                 "gnomad_ac": int(ac), "gnomad_an": int(an), "gnomad_af": ac / an,
                 "gnomad_exome_ac": int(gn["exome"]["ac"]), "gnomad_genome_ac": int(gn["genome"]["ac"])},
    "syn63": {"activity": float(syn63["activity"]), "abundance": float(syn63["abundance"]),
              "interaction": float(syn63["interaction"])},
    "clinvar": {"eligible_scored": int(len(j)),
                "eligible_by_class": {k: int(v) for k, v in j["class"].value_counts().sort_index().items()},
                "pass_gates": j[j["passes_gates"]]["protein"].tolist(),
                "pass_adverse": j[j["passes_adverse"]]["protein"].tolist(),
                "vus_scored": int((j["class"] == "VUS").sum()),
                "vus_pass_act_abu": int(((j["class"] == "VUS") & (j["activity"] > A_GATE) & (j["abundance"] > B_GATE)).sum()),
                "arg63_records": cv[cv["protein"].str.startswith("p.Arg63")][["protein", "ClinicalSignificance"]].values.tolist()},
    "known": {v: [float(x) for x in m.loc[m["hgvs_pro"] == v, ["activity", "abundance", "interaction"]].iloc[0]]
              for v in ["p.Val62Met", "p.Thr60Ala", "p.Ala201Val", "p.Ser64Pro", "p.Arg63Asn"]},
}
(RES / "scores_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: out[k] for k in ["arg63", "flank", "ranking", "sensitivity", "delta", "matched", "arg63cys",
                                      "clinvar"]}, indent=1))
