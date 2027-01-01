#!/usr/bin/env python3
"""Single-cell check: pseudobulk of absorptive epithelial cells, pouch against prepouch ileum, per donor.

GSE242086: 6 donors after colectomy for ulcerative colitis, all annotated without pouchitis; one pouch and one
prepouch ileum library each. GSE246987: 11 participants (5 controls with a normal pouch, 6 with Crohn's-like disease
of the pouch), one pouch and one ileum RNA library each. Only the per-sample deposited RNA matrices are read (from the
RAW archives), never GSE246987's merged matrix, whose block labelled pouch_cdp_1 repeats participant cdp_1's ileum
block. Participant cdp_1 is kept in the main analysis because its per-sample libraries are distinct, and is dropped
in a sensitivity analysis.

Cells: absorptive epithelial cells, defined as cells with at least 2 of 6 epithelial markers (EPCAM, KRT8, KRT18,
KRT19, CDH1, CDH17) and at least 2 of 6 absorptive enterocyte markers (SI, ALPI, ANPEP, VIL1, DPP4, SLC5A1) detected
and no PTPRC count. A looser definition (absorptive markers only) is a sensitivity analysis. Counts are summed over
these cells per sample. Relative change = log2((SLC13A1 + 0.5) / (SLC10A2 + 0.5)) in the pouch minus the same in the
prepouch ileum; single genes as log2 counts per million of the pseudobulk (pseudocount 0.5). Donors enter the main
analysis when both samples have at least 100 absorptive epithelial cells.
Writes results/sc_samples.tsv, results/sc_donors.tsv, results/n02.json.
"""
import gzip
import os
import re
import tarfile
import multiprocessing

from scipy.io import mmread

from common import *

EPI = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "CDH17"]
ABS = ["SI", "ALPI", "ANPEP", "VIL1", "DPP4", "SLC5A1"]
TARGET = ["SLC13A1", "SLC10A2", "FABP6"]
MIN_CELLS = 100


def samples_242086():
    m, _ = read_series(GEO / "GSE242086_series_matrix.txt.gz", table=False)
    out = []
    for gsm, r in m.iterrows():
        donor, loc = re.fullmatch(r"scRNA_(OR\d+)-(POU|PP)", r.title).groups()
        out.append(dict(study="GSE242086", gsm=gsm, donor=donor, site="pouch" if loc == "POU" else "ileum",
                        group="no pouchitis" if r["pouchitis diagnosis"] == "No" else r["pouchitis diagnosis"]))
    return out


def samples_246987():
    m, _ = read_series(GEO / "GSE246987_series_matrix.txt.gz", table=False)
    out = []
    for gsm, r in m.iterrows():
        g = re.fullmatch(r"(pouch|ileum)_(ctrl|cdp)(\d+), scRNA-seq", r.title)
        if g is None:
            continue
        site, grp, k = g.groups()
        out.append(dict(study="GSE246987", gsm=gsm, donor=f"{grp}_{k}", site=site,
                        group="normal pouch" if grp == "ctrl" else "Crohn's-like disease"))
    return out


def load(tar, members, gsm):
    def one(suffix):
        hits = [u for u in members if u.name.startswith(gsm + "_") and u.name.endswith(suffix)]
        if len(hits) != 1:
            raise ValueError(f"{gsm}: expected one *{suffix}, found {[u.name for u in hits]}")
        return gzip.GzipFile(fileobj=tar.extractfile(hits[0]))
    feats = pd.read_csv(one("features.tsv.gz"), sep="\t", header=None)
    bars = pd.read_csv(one("barcodes.tsv.gz"), sep="\t", header=None)[0]
    M = mmread(one("matrix.mtx.gz")).tocsr()          # genes x cells
    if M.shape != (len(feats), len(bars)):
        raise ValueError(f"{gsm}: matrix shape {M.shape} does not match features/barcodes")
    return feats[1].astype(str).values, bars, M


def process(task):
    tarname, s = task
    with tarfile.open(GEO / tarname) as tar:
        members = [u for u in tar.getmembers() if u.name.startswith(s["gsm"] + "_")]
        names, bars, M = load(tar, members, s["gsm"])
    total = np.asarray(M.sum(axis=0)).ravel()
    idx = {}
    for g in EPI + ABS + TARGET + ["PTPRC"]:
        w = np.where(names == g)[0]
        if len(w) != 1:
            raise ValueError(f"{s['gsm']}: {len(w)} features named {g}")
        idx[g] = w[0]
    sub = M[[idx[g] for g in EPI + ABS + TARGET + ["PTPRC"]], :].toarray()
    A = pd.DataFrame(sub.T, columns=EPI + ABS + TARGET + ["PTPRC"])
    epi = (A[EPI] > 0).sum(axis=1) >= 2
    ab = (A[ABS] > 0).sum(axis=1) >= 2
    filters = {"all": total > 0, "absorptive": ab.values, "absorptive_epithelial": (epi & ab & (A.PTPRC == 0)).values}
    out = []
    for lab, f in filters.items():
        out.append(dict(**s, filter=lab, cells_total=int(len(bars)), cells=int(f.sum()), umi=int(total[f].sum()),
                        **{g: int(A.loc[f, g].sum()) for g in TARGET},
                        **{f"det_{g}": int((A.loc[f, g] > 0).sum()) for g in TARGET}))
    print(s["gsm"], s["donor"], s["site"], len(bars), int(filters["absorptive_epithelial"].sum()), flush=True)
    return out


tasks = [("GSE242086_RAW.tar", s) for s in samples_242086()] + [("GSE246987_RAW.tar", s) for s in samples_246987()]
with multiprocessing.get_context("fork").Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as pool:
    rows = [r for out in pool.map(process, tasks, chunksize=1) for r in out]

SS = pd.DataFrame(rows).sort_values(["study", "donor", "site", "filter"]).reset_index(drop=True)
SS.to_csv(RES / "sc_samples.tsv", sep="\t", index=False)


def lcpm(n, umi):
    return np.log2((n + 0.5) / umi * 1e6)


don = []
for (study, donor, filt), g in SS.groupby(["study", "donor", "filter"]):
    if set(g.site) != {"pouch", "ileum"} or len(g) != 2:
        raise ValueError(f"{study} {donor}: sites {list(g.site)}")
    p, i = g[g.site == "pouch"].iloc[0], g[g.site == "ileum"].iloc[0]
    rel = (np.log2((p.SLC13A1 + 0.5) / (p.SLC10A2 + 0.5))) - (np.log2((i.SLC13A1 + 0.5) / (i.SLC10A2 + 0.5)))
    don.append(dict(study=study, donor=donor, group=p.group, filter=filt, cells_pouch=p.cells, cells_ileum=i.cells,
                    counts_SLC13A1_pouch=p.SLC13A1, counts_SLC13A1_ileum=i.SLC13A1,
                    counts_SLC10A2_pouch=p.SLC10A2, counts_SLC10A2_ileum=i.SLC10A2,
                    d_SLC13A1=lcpm(p.SLC13A1, p.umi) - lcpm(i.SLC13A1, i.umi),
                    d_SLC10A2=lcpm(p.SLC10A2, p.umi) - lcpm(i.SLC10A2, i.umi),
                    d_FABP6=lcpm(p.FABP6, p.umi) - lcpm(i.FABP6, i.umi),
                    d_det_SLC13A1=p.det_SLC13A1 / max(p.cells, 1) - i.det_SLC13A1 / max(i.cells, 1),
                    d_det_SLC10A2=p.det_SLC10A2 / max(p.cells, 1) - i.det_SLC10A2 / max(i.cells, 1),
                    rel=rel, enough_cells=bool(min(p.cells, i.cells) >= MIN_CELLS)))
DD = pd.DataFrame(don).sort_values(["study", "filter", "donor"]).reset_index(drop=True)
DD.to_csv(RES / "sc_donors.tsv", sep="\t", index=False, float_format="%.6f")

N = {"min_cells": MIN_CELLS}
for study in ["GSE242086", "GSE246987"]:
    for filt in ["absorptive_epithelial", "absorptive"]:
        d = DD[(DD.study == study) & (DD["filter"] == filt)]
        key = f"{study}_{filt}"
        ok = d[d.enough_cells]
        res = {"n_donors": len(d), "n_enough": len(ok), "excluded": d[~d.enough_cells].donor.tolist(),
               "rel": sign_summary(ok.rel), "SLC13A1": sign_summary(ok.d_SLC13A1), "SLC10A2": sign_summary(ok.d_SLC10A2),
               "det_rel_down": int((ok.d_det_SLC13A1 < ok.d_det_SLC10A2).sum()),
               "rel_all_donors": sign_summary(d.rel)}
        for grp in sorted(set(ok.group)):
            res[f"group_{grp}"] = {"rel": sign_summary(ok[ok.group == grp].rel), "SLC13A1": sign_summary(ok[ok.group == grp].d_SLC13A1),
                                   "SLC10A2": sign_summary(ok[ok.group == grp].d_SLC10A2)}
        if study == "GSE246987":
            no1 = ok[ok.donor != "cdp_1"]
            res["without_cdp_1"] = {"rel": sign_summary(no1.rel)}
        N[key] = res
        print(key, {k: (v["down"], v["n"], round(v["mean"], 3)) for k, v in res.items() if isinstance(v, dict) and "down" in v},
              res["excluded"])
dump(N, RES / "n02.json")
