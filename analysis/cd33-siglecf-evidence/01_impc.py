#!/usr/bin/env python3
"""Which mouse genes supply the Open Targets IMPC (animal model) evidence of each human target, and whether each
mouse gene sits in the target's MGI homology class.

For each release (25.12, 26.09, 26.12):
  1. Read the IMPC evidence rows (human target, disease, mouse gene).
  2. Classify each (human target, mouse gene) pair with the MGI mouse-human homology classes: in class (the mouse gene
     shares a class with the human gene), out of class (it does not), mouse gene absent from the MGI classes, or human
     gene absent (not assessable). Rows from out-of-class or absent mouse genes count as outside the class.
  3. Platform-wide rates, and for CD33, FCGR2B, and DNMT3B the rows and diseases contributed by each mouse gene.
For 26.12, also count the direct associations whose only data type is animal model and whose assessable IMPC rows
all come from mouse genes outside the target's class.

Writes results/release_<rel>.json, results/mouse_genes.tsv, results/assoc_26.12.json, results/assoc_26.12_targets.tsv.
Needs about 4 GB of memory for release 26.09 (6.9 million rows); run through SLURM (see run_all.sh).
"""
import glob
import json
import sys
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
D = DATA / "cd33-siglecf-evidence"
RELEASES = ["25.12", "26.09", "26.12"]
NAMED = ["CD33", "FCGR2B", "DNMT3B", "CEACAM5"]
OUTSIDE = ("out_of_class", "mouse_not_in_MGI_HOM")


def log(*a):
    print(*a, flush=True)


# --- MGI homology classes and HGNC ids ------------------------------------------------------------------------------
hom = pd.read_csv(D / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hum = hom[hom["NCBI Taxon ID"] == "9606"]
mou = hom[hom["NCBI Taxon ID"] == "10090"]
hgnc_classes = hum.groupby("HGNC ID")["DB Class Key"].apply(set).to_dict()
mgi_classes = mou.groupby("Mouse MGI ID")["DB Class Key"].apply(set).to_dict()
hg = pd.read_csv(D / "hgnc" / "hgnc_complete_set.txt.gz", sep="\t", dtype=str,
                 usecols=["hgnc_id", "symbol", "ensembl_gene_id"]).dropna(subset=["ensembl_gene_id"])
ens2hgnc = dict(zip(hg.ensembl_gene_id, hg.hgnc_id))
ens2sym = dict(zip(hg.ensembl_gene_id, hg.symbol))
sym2ens = dict(zip(hg.symbol, hg.ensembl_gene_id))
log("MGI classes: human genes", len(hgnc_classes), "mouse genes", len(mgi_classes))


def status(human_ens, mouse_mgi):
    h = ens2hgnc.get(human_ens)
    if h is None or h not in hgnc_classes:
        return "human_not_in_MGI_HOM"
    m = mgi_classes.get(mouse_mgi)
    if m is None:
        return "mouse_not_in_MGI_HOM"
    return "in_class" if hgnc_classes[h] & m else "out_of_class"


def read_impc(rel):
    paths = sorted(glob.glob(str(D / f"ot_{rel}" / "evidence_impc" / "*.parquet")))
    if not paths:
        raise SystemExit(f"no IMPC evidence files for release {rel}")
    names = pq.ParquetFile(paths[0]).schema_arrow.names
    tcol = "targetId" if "targetId" in names else "targetFromSourceId"
    cols = [tcol, "diseaseId", "targetInModelMgiId", "targetInModel"]
    missing = [c for c in cols if c not in names]
    if missing:
        raise SystemExit(f"release {rel}: IMPC evidence lacks columns {missing}")
    if "targetInModelEnsemblId" in names:
        cols.append("targetInModelEnsemblId")
    parts = [pq.read_table(p, columns=cols).to_pandas(strings_to_categorical=True) for p in paths]
    ev = pd.concat(parts, ignore_index=True)
    for c in cols:
        ev[c] = ev[c].astype(str).astype("category")
    ev = ev.rename(columns={tcol: "t"})
    log(f"release {rel}: {len(paths)} files, {len(ev):,} rows, target column {tcol}")
    return ev, tcol


gene_rows, keep = [], {}
for rel in RELEASES:
    ev, tcol = read_impc(rel)
    pairs = ev[["t", "targetInModelMgiId"]].drop_duplicates()
    pairs["mgi"] = [status(a, b) for a, b in zip(pairs.t, pairs.targetInModelMgiId)]
    ev = ev.merge(pairs, on=["t", "targetInModelMgiId"], how="left")
    ev["out"] = ev.mgi.isin(OUTSIDE)
    ea = ev[ev.mgi != "human_not_in_MGI_HOM"]
    td = ea.groupby(["t", "diseaseId"], observed=True).out.agg(["all", "any"]).reset_index()
    tg = ea.groupby("t", observed=True).out.agg(["mean", "any"]).reset_index()
    out = {
        "release": rel, "target_column": tcol, "rows": len(ev), "rows_assessable": len(ea),
        "rows_by_status": {k: int(v) for k, v in ev.mgi.value_counts().items()},
        "rows_outside": int(ea.out.sum()), "share_rows_outside": float(ea.out.mean()),
        "targets": int(tg.t.nunique()), "targets_any_outside": int(tg["any"].sum()),
        "targets_majority_outside": int((tg["mean"] > 0.5).sum()),
        "pairs": len(td), "pairs_only_outside": int(td["all"].sum()), "share_pairs_only_outside": float(td["all"].mean()),
        "named": {},
    }
    for s in NAMED:
        e = sym2ens[s]
        sub = ev[ev.t == e]
        dd = sub.groupby("diseaseId", observed=True).out.agg(["all", "any"])
        out["named"][s] = {"ensembl": e, "rows": len(sub), "rows_outside": int(sub.out.sum()),
                           "share_outside": float(sub.out.mean()) if len(sub) else None,
                           "diseases": len(dd), "diseases_only_outside": int(dd["all"].sum())}
        for (mg, msym), g in sub.groupby(["targetInModelMgiId", "targetInModel"], observed=True):
            mens = g["targetInModelEnsemblId"].iloc[0] if "targetInModelEnsemblId" in g else ""
            gene_rows.append({"release": rel, "target": s, "mouse_gene": msym, "mgi_id": mg, "mouse_ensembl": mens,
                              "rows": len(g),
                              "diseases": int(g.diseaseId.nunique()), "mgi_status": g.mgi.iloc[0]})
    (RES / f"release_{rel}.json").write_text(json.dumps(out, indent=1) + "\n")
    log(json.dumps({k: v for k, v in out.items() if k != "named"}))
    log(json.dumps(out["named"]))
    if rel == "26.12":
        keep["only_out"] = (ea.groupby(["t", "diseaseId"], observed=True).out.all().reset_index()
                            .rename(columns={"t": "targetId", "out": "impc_only_outside"}))
        keep["only_out"]["targetId"] = keep["only_out"]["targetId"].astype(str)
        keep["only_out"]["diseaseId"] = keep["only_out"]["diseaseId"].astype(str)
    del ev, ea, td, tg
pd.DataFrame(gene_rows).to_csv(RES / "mouse_genes.tsv", sep="\t", index=False)

# --- 26.12 associations that exist only through out-of-class IMPC rows ----------------------------------------------
parts = []
for p in sorted(glob.glob(str(D / "ot_26.12" / "association_by_datatype_direct" / "*.parquet"))):
    a = pd.read_parquet(p, columns=["diseaseId", "targetId", "aggregationType", "aggregationValue"])
    parts.append(a[a.aggregationType == "datatypeId"][["diseaseId", "targetId", "aggregationValue"]])
if not parts:
    raise SystemExit("no 26.12 association files")
a = pd.concat(parts, ignore_index=True)
dt = a.groupby(["targetId", "diseaseId"]).aggregationValue.apply(frozenset).reset_index()
dt["has_am"] = dt.aggregationValue.apply(lambda s: "animal_model" in s)
dt["am_only"] = dt.aggregationValue.apply(lambda s: s == frozenset({"animal_model"}))
dt = dt.merge(keep["only_out"], on=["targetId", "diseaseId"], how="left")
dt["flag"] = dt.am_only & (dt.impc_only_outside == True)  # noqa: E712
res = {"associations": len(dt), "with_animal_model": int(dt.has_am.sum()), "animal_model_only": int(dt.am_only.sum()),
       "animal_model_only_and_impc_only_outside": int(dt.flag.sum()),
       "targets_with_flagged": int(dt[dt.flag].targetId.nunique()), "named": {}}
for s in NAMED:
    x = dt[dt.targetId == sym2ens[s]]
    res["named"][s] = {"associations": len(x), "with_animal_model": int(x.has_am.sum()),
                       "animal_model_only": int(x.am_only.sum()), "flagged": int(x.flag.sum())}
(RES / "assoc_26.12.json").write_text(json.dumps(res, indent=1) + "\n")
top = dt[dt.flag].groupby("targetId").size().rename("flagged").reset_index()
top["symbol"] = top.targetId.map(ens2sym)
top.sort_values(["flagged", "symbol"], ascending=[False, True]).to_csv(RES / "assoc_26.12_targets.tsv", sep="\t",
                                                                        index=False)
log(json.dumps(res))
log("DONE")
