#!/usr/bin/env python3
"""TCGA arm-level loss frequencies (Taylor et al. 2018 arm calls) for 3p and for the arms that carry other degrader E3s.

One tumour per patient: primary (-01, -03) preferred; metastatic (-06) used only when no primary exists (mostly SKCM).
Arm calls: -1 loss, 0 neutral, +1 gain, blank = not called; frequencies use called tumours only.
Outputs: results/tcga_3p_by_type.tsv, results/tcga_e3_arm_loss.tsv, numbers in numbers_tcga_arms.json
"""
import io, json, os
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
os.makedirs(RES, exist_ok=True)
ARMS = DATA / "degraders-on-3p" / "dl" / "tcga_arms" / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt"


def load_arm_calls():
    t = open(ARMS).read().replace("\r\n", "\n").replace("\r", "\n")
    d = pd.read_csv(io.StringIO(t), sep="\t")
    d.columns = [c.split(" (")[0] for c in d.columns]  # "13 (13q)" -> "13"
    d = d.rename(columns={"13": "13q", "14": "14q", "15": "15q", "21": "21q", "22": "22q"})
    d["patient"] = d.Sample.str[:12]
    d["st"] = d.Sample.str[-2:]
    d["rank"] = d.st.map({"01": 0, "03": 0, "05": 1, "06": 2, "02": 3}).fillna(9)
    d = d.sort_values(["patient", "rank"]).drop_duplicates("patient")
    return d


if __name__ == "__main__":
    d = load_arm_calls()
    n_pat = len(d)
    called = d[d["3p"].notna()]
    by = called.groupby("Type")["3p"].agg(n="size", loss=lambda s: (s == -1).sum(), gain=lambda s: (s == 1).sum())
    by["loss_frac"] = by.loss / by.n
    by["gain_frac"] = by.gain / by.n
    by = by.sort_values("loss_frac", ascending=False)
    by.to_csv(f"{RES}/tcga_3p_by_type.tsv", sep="\t")
    print(by.round(3).to_string())

    # E3 receptor arms (verified loci in 03_e3_loci.py)
    e3_arm = {"CRBN": "3p", "VHL": "3p", "DCAF1": "3p", "DCAF15": "19p", "KEAP1": "19p", "DCAF16": "4p", "RNF4": "4p",
              "DCAF11": "14q", "KLHDC2": "14q", "FEM1B": "15q", "FBXO22": "15q", "RNF114": "20q", "MDM2": "12q",
              "BIRC2": "11q", "TRIM21": "11p", "AHR": "7p", "XIAP": "X"}
    rows = []
    for g, a in e3_arm.items():
        if a not in d.columns:
            rows.append({"gene": g, "arm": a, "n": np.nan, "loss_frac": np.nan, "gain_frac": np.nan})
            continue
        s = d[a].dropna()
        rows.append({"gene": g, "arm": a, "n": len(s), "loss_frac": (s == -1).mean(), "gain_frac": (s == 1).mean()})
    e3 = pd.DataFrame(rows)
    e3.to_csv(f"{RES}/tcga_e3_arm_loss.tsv", sep="\t", index=False)
    print(e3.round(3).to_string(index=False))

    allarms = [c for c in d.columns if c[:-1].isdigit() and c[-1] in "pq"]
    arm_loss = {a: float((d[a].dropna() == -1).mean()) for a in allarms}
    rank = sorted(arm_loss, key=arm_loss.get, reverse=True)
    print("arm loss ranking:", [(a, round(arm_loss[a], 3)) for a in rank[:10]])

    # E3-arm loss map across the tumour types where 3p loss is common (plus pan-cancer)
    arm_rows = [("3p", "CRBN, VHL, DCAF1"), ("4p", "DCAF16, RNF4"), ("14q", "KLHDC2, DCAF11"), ("15q", "FEM1B, FBXO22"),
                ("19p", "KEAP1, DCAF15"), ("11q", "BIRC2"), ("12q", "MDM2"), ("20q", "RNF114")]
    types = ["LUSC", "KIRC", "HNSC", "ESCA", "LUAD", "CESC", "BRCA", "OV"]
    hm = []
    for a, lab in arm_rows:
        r = {"arm": a, "genes": lab, "Pan-cancer": float((d[a].dropna() == -1).mean())}
        for t in types:
            s = d.loc[d.Type == t, a].dropna()
            r[t] = float((s == -1).mean())
        # among 3p-loss tumours (pan-cancer)
        s = d.loc[d["3p"] == -1, a].dropna()
        r["in_3p_loss"] = float((s == -1).mean())
        hm.append(r)
    hm = pd.DataFrame(hm)
    hm.to_csv(f"{RES}/tcga_e3_arm_map.tsv", sep="\t", index=False)
    print(hm.round(3).to_string(index=False))

    s3 = called["3p"]
    big = by[by.n >= 100]
    nums = {
        "tcga_arm_patients": int(n_pat),
        "tcga_3p_called": int(len(s3)),
        "tcga_3p_loss_n": int((s3 == -1).sum()),
        "tcga_3p_loss_frac_pancan": round(float((s3 == -1).mean()), 3),
        "tcga_3p_gain_frac_pancan": round(float((s3 == 1).mean()), 3),
        "tcga_3p_loss_rank_among_arms": int(rank.index("3p") + 1),
        "tcga_n_arms": len(allarms),
        "tcga_3p_types_over50pct": [t for t in by.index if by.loc[t, "loss_frac"] > 0.5],
        "tcga_3p_by_type_top": {t: {"n": int(by.loc[t, "n"]), "loss_frac": round(float(by.loc[t, "loss_frac"]), 3)}
                                 for t in by.index[:12]},
        "tcga_arm_loss_frac": {a: round(v, 3) for a, v in arm_loss.items()},
        # gain fractions (20q is quoted in the web text) and every type's 3p loss
        "tcga_arm_gain_frac": {a: round(float((d[a].dropna() == 1).mean()), 3) for a in allarms},
        "tcga_3p_loss_frac_by_type": {t: round(float(by.loc[t, "loss_frac"]), 3) for t in sorted(by.index)},
    }
    nums["tcga_e3_arm_map"] = {row["arm"]: {k: round(float(row[k]), 3) for k in ["Pan-cancer"] + types + ["in_3p_loss"]}
                               for _, row in hm.iterrows()}
    json.dump(nums, open(f"{RES}/numbers_tcga_arms.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in nums.items() if k not in ("tcga_arm_loss_frac", "tcga_arm_gain_frac")}, indent=1))
