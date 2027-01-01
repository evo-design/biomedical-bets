#!/usr/bin/env python3
"""Calibration: the same share measure on two tumour-specific events and two known normal-tissue splice variants.

Tumour-specific: EGFRvIII (EGFR exon 1 to exon 8; genomic deletion in glioblastoma) and MET exon 14 skipping (somatic
splice-site mutations in lung cancer). Normal variants: ERBB4 exon 26 skipping (CYT-2 isoform) and the Bcl-xS donor of
BCL2L1. Share = target / (target + mean of reference junctions); informative at >= 20 reads; positive at >= 2 target
reads. TCGA aliquots of one sample (15-character barcode) are summed. d16HER2 is summarised the same way from
results/sample_shares.tsv.gz.
Outputs: results/controls_groups.tsv, results/n07.json
"""
import json
from common import *


def read_any(path):
    with gzip.open(path, "rt") as f:
        if f.read().count("\n") < 2:
            return {}
    return read_snaptron(path)


g = pd.read_csv(SNAP / "gtexv2_samples.tsv", sep="\t", dtype=str, usecols=["rail_id", "SAMPID", "SMTSD"], low_memory=False)
g["rail_id"] = g.rail_id.astype(int)
t = pd.read_csv(SNAP / "tcgav2_samples.tsv", sep="\t", dtype=str, low_memory=False,
                usecols=["rail_id", "tcga_barcode", "gdc_cases.project.project_id", "gdc_cases.samples.sample_type"])
t["rail_id"] = t.rail_id.astype(int)
st = t["gdc_cases.samples.sample_type"].replace({"Primary solid Tumor": "Primary Tumor"})
t["group"] = np.where(st == "Primary Tumor", t["gdc_cases.project.project_id"] + " tumour",
                      np.where(st == "Solid Tissue Normal", t["gdc_cases.project.project_id"] + " adjacent normal", None))
g["group"] = g.SMTSD
g["sample"] = g.SAMPID.astype(str)                       # runs of one GTEx sample are summed (as in 03_shares.py)
t["sample"] = t.tcga_barcode.astype(str).str[:15]      # aliquots of one TCGA sample are summed (as in 03_shares.py)

rows, N = [], {}
for name, c in CONTROLS.items():
    tag = name.replace(" ", "_").replace("-", "")
    for comp, meta in [("gtexv2", g), ("tcgav2", t)]:
        jx = [read_any(SNAP / f"ctrl_{tag}_{comp}_{k}.tsv.gz") for k in range(1 + len(c["ref"]))]
        rails = meta.rail_id.tolist()
        tgt = counts(jx[0], c["target"], rails)
        ref = np.mean([counts(jx[k + 1], r, rails) for k, r in enumerate(c["ref"])], axis=0)
        d = meta[["rail_id", "sample", "group"]].copy()
        d["target"], d["ref"] = tgt, ref
        d = d.groupby("sample", as_index=False).agg(group=("group", "first"), target=("target", "sum"),
                                                     ref=("ref", "sum"))
        d["inf"] = d.target + d.ref
        d["share"] = np.where(d.inf >= MIN_INF, d.target / d.inf.where(d.inf > 0, 1), np.nan)
        src = "GTEx" if comp == "gtexv2" else "TCGA"
        N.setdefault(name, {})[f"{src}_n"] = int(len(d))
        N[name][f"{src}_n_positive"] = int((d.target >= 2).sum())
        N[name][f"{src}_n_informative"] = int(d.share.notna().sum())
        N[name][f"{src}_share_p99"] = float(d.share.quantile(0.99))
        N[name][f"{src}_n_share_ge_0.2"] = int((d.share >= 0.2).sum())
        for k, x in d[d.group.notna()].groupby("group"):
            i = x[x.share.notna()]
            rows.append({"event": name, "kind": c["kind"], "source": src, "group": k, "n": int(len(x)),
                         "n_positive": int((x.target >= 2).sum()), "n_informative": int(len(i)),
                         "median_share": float(i.share.median()) if len(i) >= MIN_N else np.nan,
                         "pooled_share": float(x.target.sum() / (x.target.sum() + x.ref.sum())) if x.inf.sum() else np.nan})
# d16HER2 in the same format
S = pd.read_csv(RES / "sample_shares.tsv.gz", sep="\t", low_memory=False)
S = S[S.source.isin(["GTEx", "TCGA"]) & S.group.notna()]
for (src, k), x in S.groupby(["source", "group"]):
    i = x[x.inf >= MIN_INF]
    rows.append({"event": "d16HER2", "kind": "test", "source": src, "group": k, "n": int(len(x)),
                 "n_positive": int((x.skip >= 2).sum()), "n_informative": int(len(i)),
                 "median_share": float(i.share.median()) if len(i) >= MIN_N else np.nan,
                 "pooled_share": float(x.skip.sum() / (x.skip.sum() + ((x.inc1 + x.inc2) / 2).sum()))})
C = pd.DataFrame(rows).sort_values(["event", "source", "group"])
C.to_csv(RES / "controls_groups.tsv", sep="\t", index=False, float_format="%.6g")


def med(ev, src, grp):
    x = C[(C.event == ev) & (C.source == src) & (C.group == grp)]
    return float(x.median_share.iloc[0]) if len(x) else None


def tissue_summary(ev):
    x = C[(C.event == ev) & (C.source == "GTEx") & C.median_share.notna()]
    y = C[(C.event == ev) & (C.source == "TCGA") & C.group.str.endswith("tumour") & C.median_share.notna()]
    return {"gtex_median_of_medians": float(x.median_share.median()) if len(x) else None, "n_gtex_tissues": int(len(x)),
            "tumour_median_of_medians": float(y.median_share.median()) if len(y) else None, "n_tumour_types": int(len(y))}


for ev in list(CONTROLS) + ["d16HER2"]:
    N.setdefault(ev, {}).update(tissue_summary(ev))
    N[ev]["heart_aa_median"] = med(ev, "GTEx", "Heart - Atrial Appendage")
    N[ev]["heart_lv_median"] = med(ev, "GTEx", "Heart - Left Ventricle")
gbm = C[(C.event == "EGFRvIII") & (C.group == "TCGA-GBM tumour")].iloc[0]
N["EGFRvIII"]["gbm_n"], N["EGFRvIII"]["gbm_n_positive"] = int(gbm.n), int(gbm.n_positive)
N["EGFRvIII"]["gbm_pooled_share"] = float(gbm.pooled_share)
for p in ["TCGA-LUAD tumour", "TCGA-LUSC tumour"]:
    x = C[(C.event == "METex14") & (C.group == p)].iloc[0]
    N["METex14"][p] = {"n": int(x.n), "n_positive": int(x.n_positive), "median_share": float(x.median_share)}
json.dump(N, open(RES / "n07.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(N, indent=1, sort_keys=True, default=float))
