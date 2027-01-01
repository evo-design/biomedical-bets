"""Collect the values quoted on the page into analysis/metformin-insr-muscle/numbers.json. Reads only results/."""
import json

import numpy as np
import pandas as pd

from common import AN, RES, TAB, read_tsv

ms = read_tsv(RES / "miles_summary.tsv")
mf = read_tsv(RES / "miles_filters.tsv").set_index("item").value
sp = read_tsv(TAB / "miles_subject_psi.tsv")
c1 = read_tsv(RES / "c1.tsv").set_index("counts")
lc = read_tsv(TAB / "c1_inclusion_complexity.tsv").set_index("run")
mt = read_tsv(RES / "masters_summary.tsv")
gs = read_tsv(RES / "gse224900_summary.tsv")
gd = read_tsv(RES / "gse224900_describe.tsv", header=None, index_col=0)[1]


def f(x):
    return None if pd.isna(x) else float(x)


def est(r, keys=("dpsi", "lo", "hi")):
    return {"est": f(r[keys[0]]), "lo": f(r[keys[1]]), "hi": f(r[keys[2]])}


N = {}
# ---------------- MILES ----------------
N["miles"] = {}
for _, r in ms.iterrows():
    k = f"{r.event}_{r.tissue.lower()}_{r.set}"
    N["miles"][k] = {"n_pairs": int(r.n_pairs)}
    if not pd.isna(r.get("dpsi")):
        N["miles"][k].update(est(r), psi_pla=f(r.psi_pla), psi_met=f(r.psi_met), half=f(r.half),
                             median_den=f(r.median_den))
N["miles"]["filters"] = {k: int(v) for k, v in mf.items()}
mu = sp[(sp.event == "INSR_ex11") & (sp.tissue == "Muscle") & sp.evaluable]
z = mu[mu.flag_met == "zero_inc"].iloc[0]
N["miles"]["zero_inclusion_example"] = {"subject": z.subject, "skip": f(z.skip_met), "inclusion": f(z.inc1_met + z.inc2_met),
                                        "psi": f(z.psi_met)}
# discordant libraries in muscle: one inclusion junction without reads, the other with many
disc = []
for a in ("pla", "met"):
    x = mu[mu[f"flag_{a}"] == "discordant_inc"]
    disc += [max(i1, i2) for i1, i2 in zip(x[f"inc1_{a}"], x[f"inc2_{a}"]) if min(i1, i2) == 0]
N["miles"]["discordant_other_junction_range"] = [f(min(disc)), f(max(disc))]
N["miles"]["subjects"] = int(sp.subject.nunique())

# ---------------- k-mer counter check (C1) ----------------
N["c1"] = {k: {"n_runs": int(r.n_runs), "pearson_r": f(r.pearson_r), "median_abs_diff": f(r.median_abs_diff),
               "passed": bool(r.passed)} for k, r in c1.iterrows()}
N["c1"]["SRR6365516_inclusion"] = {"raw": int(lc.loc["SRR6365516", "raw"]), "uniq_seq": int(lc.loc["SRR6365516", "uniq_seq"])}

# ---------------- MASTERS ----------------
N["masters"] = {}
for _, r in mt.iterrows():
    k = f"{r.event}_{r.counts}_den{int(r.min_den)}"
    d = {"n_met": int(r.n_met), "n_pla": int(r.n_pla), "n_met_paired": int(r.n_met_paired),
         "n_pla_paired": int(r.n_pla_paired), "baseline_met": f(r.baseline_met), "baseline_pla": f(r.baseline_pla),
         "median_den_met": f(r.median_den_met), "median_den_pla": f(r.median_den_pla)}
    if not pd.isna(r.get("did")):
        d.update(est(r, ("did", "lo", "hi")), half=f(r.half), p=f(r.p))
    for arm in ("met", "pla"):
        if not pd.isna(r.get(f"within_{arm}")):
            d[f"within_{arm}"] = est(r, (f"within_{arm}", f"within_{arm}_lo", f"within_{arm}_hi"))
    if isinstance(r.decision, str) and r.decision:
        d["decision"] = r.decision
    N["masters"][k] = d
N["masters"]["baseline_mean"] = f(np.mean([N["masters"]["INSR_ex11_raw_den20"]["baseline_met"],
                                           N["masters"]["INSR_ex11_raw_den20"]["baseline_pla"]]))
N["masters"]["n_runs"] = len(read_tsv(TAB / "masters_design.tsv"))

# ---------------- GSE224900 ----------------
N["gse224900"] = {}
for _, r in gs.iterrows():
    k = f"{r.timepoint}_den{int(r.min_den)}"
    N["gse224900"][k] = dict(est(r, ("did", "lo", "hi")), half=f(r.half), p=f(r.p), n_met=int(r.n_met), n_pla=int(r.n_pla),
                             within_met=est(r, ("within_met", "within_met_lo", "within_met_hi")),
                             within_pla=est(r, ("within_pla", "within_pla_lo", "within_pla_hi")))
N["gse224900"]["describe"] = {k: f(v) for k, v in gd.items()}

# ---------------- junction k-mers ----------------
N["kmers"] = {"n_kmers12": int(len(read_tsv(TAB / "kmers12.tsv"))), "n_kmers24": int(len(read_tsv(TAB / "kmers24.tsv")))}

# ---------------- across cohorts ----------------
ups = [N["miles"]["INSR_ex11_muscle_all"]["hi"], N["masters"]["INSR_ex11_raw_den20"]["hi"], N["gse224900"]["wk2_den10"]["hi"]]
N["upper_bounds_primary"] = [min(ups), max(ups)]

# ---------------- exposure (unit conversion of quoted label and paper values) ----------------
MW = 129.16  # metformin free base, g/mol
label = {"500": 0.6, "1000": 1.1, "1500": 1.4, "2000": 1.8}  # mcg/mL, extended-release label, peak plasma
um = {k: v / MW * 1000 for k, v in label.items()}
N["exposure"] = {"mw": MW, "label_peak_mcg_ml": label, "label_peak_um": um,
                 "label_peak_um_range": [min(um.values()), max(um.values())],
                 "ir_steady_state_um_max": 1 / MW * 1000,
                 "fold_gap": [10000 / max(um.values()), 25000 / min(um.values())],
                 "miles_plasma_um": [12.0, 24.0], "sca8_mouse_um": 10.0, "cells_mm": [10.0, 25.0],
                 "cells_psi_25mm": [0.18, 0.34], "cells_shift_25mm": 0.16, "assumed_shift": 0.10}

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=False)
print(json.dumps(N, indent=1)[:3000])
