#!/usr/bin/env python3
"""Review of the SRA-wide study scan (contamination or mislabelled samples, and the adult-tissue question).

Input: sra_scan_review.tsv (labels written by a large language model from study titles, abstracts and sample attributes). It covers every study in results/sra_study_scan.tsv with >= 20% L1-MET prevalence among well-covered runs
that the keyword filter did not flag as cancer, cell line or stem cell, every unflagged non-placental study with any
positive well-covered run, and three flagged studies that contain normal or stem-cell material. A row can restrict a
study to runs whose sample attributes, sample title or experiment title match a regular expression.
For each row: well-covered runs (host >= R90), positives (>= 2 J1 reads) and the pooled share J1 / (J1 + H23), over
the well-covered runs and over all runs of the row (the latter is the pooling used for every bar of Fig. 1C).
Second part (library type, for genomic DNA or intronic noise): placenta_library_review.tsv records, as read by the same model from the SRA library fields and protocol
text, which placental tissue studies used poly(A) selection or rRNA depletion; well-covered runs and positives are
counted by library type and compartment.
Outputs: results/sra_scan_review.tsv, results/placenta_library_types.tsv, results/numbers_sra_review.json."""
import json
import re
import pandas as pd
from common import BIG, RES, HERE, MIN_READS

R90 = json.load(open(RES / "numbers_power.json"))["R90_host_reads"]
S_T = json.load(open(RES / "numbers_power.json"))["s_T"]
rev = pd.read_csv(HERE / "sra_scan_review.tsv", sep="\t", dtype=str).fillna("")
scan = pd.read_csv(RES / "sra_study_scan.tsv", sep="\t")
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
ms = ms[ms.comp == "srav3h"][["rail_id", "J1", "H23"]]
meta = pd.read_csv(BIG / "meta_sra.tsv.gz", sep="\t", dtype=str,
                   usecols=["rail_id", "study", "sample_attributes", "sample_title", "experiment_title"])
meta["rail_id"] = meta.rail_id.astype(int)
meta = meta[meta.study.isin(set(rev.study))].merge(ms, on="rail_id", how="left").fillna({"J1": 0, "H23": 0})
meta["txt"] = (meta.sample_attributes.fillna("") + " " + meta.sample_title.fillna("") + " "
               + meta.experiment_title.fillna(""))

# every unflagged study with >= 20% prevalence, or with any positive and no placenta label, must have a review row
need = scan[(~scan.cancer_or_line_or_stem) & ((scan.prev_wp >= 0.2) | ((scan.pos_wp > 0) & ~scan.placenta_labelled))]
missing = sorted(set(need.study) - set(rev.study))
if missing:
    raise SystemExit(f"studies without a review row: {missing}")

rows = []
for _, r in rev.iterrows():
    x = meta[meta.study == r.study]
    if r.regex:
        x = x[x.txt.str.contains(r.regex, regex=True)]
    if not len(x):
        raise SystemExit(f"no runs for review row {r.study} {r.subset}")
    w = x[x.H23 >= R90]
    j, h = float(w.J1.sum()), float(w.H23.sum())
    ja, ha = float(x.J1.sum()), float(x.H23.sum())
    rows.append({"study": r.study, "subset": r.subset, "review_class": r.review_class, "runs": len(x),
                 "n_wp": len(w), "pos_wp": int((w.J1 >= MIN_READS).sum()),
                 "pooled_share_wp": round(j / (j + h), 4) if j + h > 0 else float("nan"),
                 "pooled_share_all": round(ja / (ja + ha), 4) if ja + ha > 0 else float("nan"), "note": r.note})
out = pd.DataFrame(rows)
out.to_csv(RES / "sra_scan_review.tsv", sep="\t", index=False)
print(out.drop(columns="note").to_string())

N = {"n_review_rows": len(out), "n_review_studies": int(out.study.nunique()),
     "n_unflagged_ge20": int(((~scan.cancer_or_line_or_stem) & (scan.prev_wp >= 0.2)).sum())}
cls = out.groupby("review_class").agg(rows=("study", "size"), n_wp=("n_wp", "sum"), pos_wp=("pos_wp", "sum"))
N["by_class"] = {k: {kk: int(vv) for kk, vv in v.items()} for k, v in cls.to_dict("index").items()}
# unflagged studies with >= 50% prevalence that are not cancers, cell lines, placenta or reference RNA
hi = scan[(~scan.cancer_or_line_or_stem) & (scan.prev_wp >= 0.5)].merge(
    rev[["study", "review_class"]].drop_duplicates("study"), on="study", how="left")
N["unflagged_ge50"] = int(len(hi))
N["unflagged_ge50_normal_adult"] = int(hi.review_class.str.startswith("normal").sum())
normal = out[out.review_class.str.startswith("normal")]
N["normal_adult"] = {"studies": int(normal.study.nunique()), "n_wp": int(normal.n_wp.sum()),
                     "pos_wp": int(normal.pos_wp.sum()),
                     "max_prev_pct": round(100 * float((normal.pos_wp / normal.n_wp).max()), 1),
                     "max_pooled_share": float(normal.pooled_share_wp.max()),
                     "max_pooled_share_over_sT": round(float(normal.pooled_share_wp.max()) / S_T, 3),
                     # pooled over every run of the row, as for the other groups of Fig. 1C
                     "max_pooled_share_all": float(normal.pooled_share_all.max()),
                     "max_pooled_share_all_study": str(normal.loc[normal.pooled_share_all.idxmax(), "study"]),
                     "max_pooled_share_all_over_sT": round(float(normal.pooled_share_all.max()) / S_T, 3)}
for key, st, sub in [("nasal_rop", "SRP131083", "all"), ("airway_mock", "SRP115192", "mock"),
                     ("lusc_normal", "SRP114315", "normal lung"), ("lusc_tumour", "SRP114315", "tumour"),
                     ("h1_esc", "SRP000941", "H1"), ("biochain_pool", "DRP001150", "Biochain normal pool")]:
    r = out[(out.study == st) & (out.subset == sub)].iloc[0]
    N[key] = {"n_wp": int(r.n_wp), "pos_wp": int(r.pos_wp), "pooled_share": float(r.pooled_share_wp)}

# library type of well-covered placental tissue runs
lib = pd.read_csv(HERE / "placenta_library_review.tsv", sep="\t")
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
ti = pr[pr.group == "tissue"].merge(ms, on="rail_id", how="left").fillna({"J1": 0, "H23": 0})
ti = ti[ti.H23 >= R90].merge(lib[["study", "library_type"]], on="study", how="left")
ti["library_type"] = ti.library_type.fillna("not stated")
ti["side"] = ti.compartment.map(lambda c: "decidua" if c == "decidua" else "villi, whole or other")
lt = (ti.groupby(["library_type", "side"]).agg(studies=("study", "nunique"), n_wp=("rail_id", "size"),
                                               pos_wp=("J1", lambda v: int((v >= MIN_READS).sum())))
      .reset_index())
lt.to_csv(RES / "placenta_library_types.tsv", sep="\t", index=False)
print(lt.to_string())
N["library"] = {f"{r.library_type}|{r.side}": {"studies": int(r.studies), "n_wp": int(r.n_wp), "pos_wp": int(r.pos_wp)}
                for r in lt.itertuples()}
json.dump(N, open(RES / "numbers_sra_review.json", "w"), indent=1)
print(json.dumps(N, indent=1))
