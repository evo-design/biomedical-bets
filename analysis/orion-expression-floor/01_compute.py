#!/usr/bin/env python3
"""Step 01: per-perturbation statistics of the PIE release of X-Atlas/Orion.

For every (cell line, perturbation) row: the number of differentially expressed genes (DEGs; FDR < 0.05 over tested
genes) at four |log2FC| thresholds, the target's control mean (or its absence from the released gene list), the mean
log2FC of mitochondrially encoded genes, and whether an expressed neighbouring gene is knocked down. Also: the first
singular vector of the HEK293T signatures whose target is barely expressed, which Orion targets the release keeps
(guide library), and HEK293 bulk expression of the targets (Human Protein Atlas).

Inputs (fetch_data.sh): PIE preprocessed arrays and meta.json; Orion guide library; HPA rna_celline; GENCODE v44 GTF.
Outputs (results/): per_pert.tsv, sv1_hek293t.tsv, sv1_top_genes.tsv, selection.tsv, numbers_01.json.
Set BB_SLICE=<n> to run on the first n rows only (a quick test; skips checksums; writes to results_slice/).
"""
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
SLICE = int(os.environ.get("BB_SLICE", "0"))
RES = HERE / ("results_slice" if SLICE else "results")
RES.mkdir(exist_ok=True)
P = PUBLIC / "data" / "perturb_pie" / "x_atlas_orion"
DL = DATA / "orion-expression-floor" / "dl"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"

FDR = 0.05
LFC_THR = (0.0, 0.25, 0.5, 1.0)
FLOOR = 0.01           # working definition of "barely expressed": control mean (log1p CP10k) below this
K_HIT = 50             # a perturbation with at least this many DEGs counts as a hit
LFC_HEAD = 0.25        # headline |log2FC| threshold
NB_KB = 10             # neighbour window around a CRISPRi guide site, in kb
N = {}

meta = json.loads((P / "meta.json").read_text())
genes = list(meta["genes"])
G = len(genes)
gidx = {g: i for i, g in enumerate(genes)}
id2pert = {v: k for k, v in meta["pert_to_id"].items()}
ctx_name = {v: k for k, v in meta["context_to_id"].items()}

# ------------------------------------------------------------------ checksums against the release's own meta.json
if not SLICE:
    for f in ("ctrl_means.npy", "ctx_ids.npy", "pert_ids.npy", "tested.npy", "fdr.npy", "lfc_true.npy"):
        h = hashlib.sha256()
        with open(P / f, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 24), b""):
                h.update(b)
        assert h.hexdigest() == meta["array_sha256"][f], f"checksum mismatch for {f}"
    N["checksums_verified"] = True

ctx = np.load(P / "ctx_ids.npy")
pid = np.load(P / "pert_ids.npy")
cm = np.load(P / "ctrl_means.npy")
fdr = np.load(P / "fdr.npy", mmap_mode="r")
tested = np.load(P / "tested.npy", mmap_mode="r")
lfc = np.load(P / "lfc_true.npy", mmap_mode="r")
n_rows = len(ctx) if not SLICE else SLICE
N["rows"], N["genes"] = int(len(ctx)), int(G)
targets = np.array([id2pert[p] for p in pid])
mt_idx = np.array([i for i, g in enumerate(genes) if g.startswith("MT-")])
N["n_mt_genes_in_list"] = int(len(mt_idx))

# ------------------------------------------------------------------ guide library: Ensembl IDs and guide sites
lib = pd.read_csv(DL / "orion_guide_library.csv")
N["library_guide_pairs"] = int(len(lib))
N["library_targets"] = int(lib["target_gene_name"].nunique())
ens_of = lib.drop_duplicates("target_gene_name").set_index("target_gene_name")["target_gene_id"].to_dict()
sites = {}
for col in ("id_a (Replogle et al)", "id_b (Replogle et al)"):
    for name, gid in zip(lib["target_gene_name"], lib[col].astype(str)):
        m = re.match(r".+_([+-])_(\d+)\.\d+-", gid)
        if m:
            sites.setdefault(name, set()).add(int(m.group(2)))
N["library_targets_with_sites"] = len(sites)
N["release_perts_in_library"] = int(np.isin(np.unique(targets), lib["target_gene_name"].unique()).sum())
N["release_unique_perts"] = int(len(np.unique(targets)))

# ------------------------------------------------------------------ GENCODE v44: gene chromosome and transcript TSSs
gchr, tss_rows = {}, []
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 8)
        if f[2] not in ("gene", "transcript"):
            continue
        gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1).split(".")[0]
        gname = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        if f[2] == "gene":
            gchr[gid] = f[0]
            gchr.setdefault("name:" + gname, f[0])
        else:
            tss = int(f[3]) if f[6] == "+" else int(f[4])
            tss_rows.append((f[0], tss, gid, gname))
tss = pd.DataFrame(tss_rows, columns=["chrom", "tss", "gene_id", "gene_name"]).drop_duplicates()
# a gene in the PIE list is either a symbol or an Ensembl ID (unnamed genes)
tss["pie_index"] = [gidx.get(n, gidx.get(i, -1)) for n, i in zip(tss["gene_name"], tss["gene_id"])]
tss = tss[tss["pie_index"] >= 0]
tss_by_chr = {c: d.sort_values("tss") for c, d in tss.groupby("chrom")}


def neighbours(target):
    """PIE gene indices (other than the target) with a transcript TSS within NB_KB kb of a guide site."""
    s = sites.get(target)
    ens = ens_of.get(target)
    chrom = gchr.get(ens) or gchr.get("name:" + target)
    if not s or chrom is None or chrom not in tss_by_chr:
        return None
    d = tss_by_chr[chrom]
    out = set()
    for pos in s:
        lo, hi = np.searchsorted(d["tss"].to_numpy(), [pos - NB_KB * 1000, pos + NB_KB * 1000 + 1])
        out |= set(d["pie_index"].to_numpy()[lo:hi].tolist())
    out.discard(gidx.get(target, -2))
    return np.array(sorted(out), dtype=int)


nb_cache = {t: neighbours(t) for t in np.unique(targets)}
N["targets_with_neighbour_map"] = int(sum(v is not None for v in nb_cache.values()))

# ------------------------------------------------------------------ pass over all rows
ndeg = np.zeros((n_rows, len(LFC_THR)), dtype=np.int32)
ntest = np.zeros(n_rows, dtype=np.int32)
mt_lfc = np.full(n_rows, np.nan)
self_lfc = np.full(n_rows, np.nan)
self_fdr = np.full(n_rows, np.nan)
nb_expr = np.zeros(n_rows, dtype=np.int32)
nb_down = np.zeros(n_rows, dtype=np.int32)
nb_exp = np.zeros(n_rows)
nb_min_lfc = np.full(n_rows, np.nan)
for s0 in range(0, n_rows, 400):
    e0 = min(n_rows, s0 + 400)
    F = np.asarray(fdr[s0:e0])
    T = np.asarray(tested[s0:e0])
    L = np.asarray(lfc[s0:e0])
    sig = (F < FDR) & T
    A = np.abs(np.nan_to_num(L, nan=0.0))
    for k, th in enumerate(LFC_THR):
        ndeg[s0:e0, k] = (sig & (A > th)).sum(1)
    ntest[s0:e0] = T.sum(1)
    Lm = np.where(T[:, mt_idx], L[:, mt_idx], np.nan)
    with np.errstate(all="ignore"):
        mt_lfc[s0:e0] = np.nanmean(Lm, axis=1)
    for j in range(e0 - s0):
        r = s0 + j
        c = ctx[r]
        t = targets[r]
        if t in gidx and T[j, gidx[t]]:
            self_lfc[r] = L[j, gidx[t]]
            self_fdr[r] = F[j, gidx[t]]
        nb = nb_cache.get(t)
        if nb is None or len(nb) == 0:
            continue
        expr = cm[c] >= FLOOR
        nbe = nb[expr[nb] & T[j, nb]]
        nb_expr[r] = len(nbe)
        if len(nbe):
            down = sig[j, nbe] & (L[j, nbe] < 0)
            nb_down[r] = int(down.sum())
            nb_min_lfc[r] = float(np.nanmin(L[j, nbe]))
            # chance expectation: share of expressed tested genes that are significantly down in this row
            pool = expr & T[j]
            frac = (sig[j] & pool & (L[j] < 0)).sum() / max(1, pool.sum())
            nb_exp[r] = frac * len(nbe)
    print("rows", s0, file=sys.stderr, flush=True)

rows = []
for r in range(n_rows):
    c = ctx[r]
    t = targets[r]
    absent = t not in gidx
    rows.append({"row": r, "context": ctx_name[c], "target": t, "ensembl": ens_of.get(t, ""),
                 "target_absent": absent, "target_ctrl_mean": np.nan if absent else float(cm[c, gidx[t]]),
                 **{f"ndeg_lfc{th}": int(ndeg[r, k]) for k, th in enumerate(LFC_THR)},
                 "n_tested": int(ntest[r]), "mt_mean_lfc": mt_lfc[r], "self_lfc": self_lfc[r],
                 "self_fdr": self_fdr[r], "nb_expressed": int(nb_expr[r]), "nb_down": int(nb_down[r]),
                 "nb_down_expected": nb_exp[r], "nb_min_lfc": nb_min_lfc[r]})
pp = pd.DataFrame(rows)
pp["barely_expressed"] = pp["target_absent"] | (pp["target_ctrl_mean"] < FLOOR)
pp["hit"] = pp[f"ndeg_lfc{LFC_HEAD}"] >= K_HIT

# ------------------------------------------------------------------ HPA HEK293 bulk RNA (consensus nTPM)
txt = subprocess.run(["bash", "-c", f"unzip -p '{DL / 'hpa' / 'rna_celline.tsv.zip'}' | awk -F'\\t' 'NR==1 || $3==\"HEK293\"'"],
                     capture_output=True, text=True, check=True).stdout
hpa = pd.read_csv(io.StringIO(txt), sep="\t")
assert len(hpa) > 15000, len(hpa)
N["hpa_hek293_genes"] = int(len(hpa))
ntpm = hpa.set_index("Gene")["nTPM"]
pp["hpa_hek293_ntpm"] = pp["ensembl"].map(ntpm)
pp.to_csv(RES / "per_pert.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ SV1 of HEK293T signatures with barely expressed targets
ci = meta["context_to_id"]["hek293t"]
gh = pp[(pp["context"] == "hek293t") & pp["hit"] & pp["barely_expressed"]]
ex = pp[(pp["context"] == "hek293t") & pp["hit"] & ~pp["barely_expressed"]]


def sig_matrix(rows_, drop_cols=()):
    X = np.stack([np.where(np.asarray(tested[r]), np.nan_to_num(np.asarray(lfc[r]), nan=0.0), 0.0) for r in rows_])
    X = np.clip(X, -10, 10)
    for i, r in enumerate(rows_):
        t = targets[r]
        if t in gidx:
            X[i, gidx[t]] = 0.0                    # each perturbation's own target column
    if len(drop_cols):
        X[:, drop_cols] = 0.0
    return X


sv = {}
if len(gh) >= 3:
    for tag, drop in (("all", ()), ("nomt", mt_idx)):
        X = sig_matrix(gh["row"].tolist(), drop)
        U, S, Vt = np.linalg.svd(X, full_matrices=False)
        ve = S ** 2 / (S ** 2).sum()
        v1 = Vt[0]
        cos = X @ v1 / np.linalg.norm(X, axis=1)
        if np.median(cos) < 0:                     # fixed orientation: median cosine positive
            cos, v1 = -cos, -v1
        Xe = sig_matrix(ex["row"].tolist(), drop)
        cos_e = Xe @ v1 / np.linalg.norm(Xe, axis=1)
        sv[tag] = (ve, v1, cos, cos_e)
        N[f"sv1_{tag}_var_explained"] = float(ve[0])
        N[f"sv2_{tag}_var_explained"] = float(ve[1])
        N[f"sv1_{tag}_n_abs_cos_ge_0.30"] = int((np.abs(cos) >= 0.30).sum())
        N[f"sv1_{tag}_expressed_hits_n_abs_cos_ge_0.30"] = int((np.abs(cos_e) >= 0.30).sum())
        N[f"sv1_{tag}_median_abs_cos_ghost"] = float(np.median(np.abs(cos)))
        N[f"sv1_{tag}_median_abs_cos_expressed"] = float(np.median(np.abs(cos_e)))
    ve, v1, cos, cos_e = sv["nomt"]
    out = pd.concat([pd.DataFrame({"target": gh["target"].values, "group": "barely_expressed_target",
                                   "cos_sv1_all": sv["all"][2], "cos_sv1_nomt": cos,
                                   "mt_mean_lfc": gh["mt_mean_lfc"].values,
                                   "ndeg": gh[f"ndeg_lfc{LFC_HEAD}"].values}),
                     pd.DataFrame({"target": ex["target"].values, "group": "expressed_target",
                                   "cos_sv1_all": sv["all"][3], "cos_sv1_nomt": cos_e,
                                   "mt_mean_lfc": ex["mt_mean_lfc"].values,
                                   "ndeg": ex[f"ndeg_lfc{LFC_HEAD}"].values})])
    out.sort_values(["group", "target"]).to_csv(RES / "sv1_hek293t.tsv", sep="\t", index=False, float_format="%.6g")
    # which genes load on SV1: their expression in control cells
    order = np.argsort(-np.abs(sv["all"][1]))[:200]
    top = pd.DataFrame({"gene": [genes[j] for j in order], "loading": sv["all"][1][order],
                        "ctrl_mean_hek293t": cm[ci, order]})
    top.to_csv(RES / "sv1_top_genes.tsv", sep="\t", index=False, float_format="%.6g")
    tested_any = np.asarray(tested[gh["row"].tolist()]).any(0)
    N["sv1_top200_median_ctrl_mean"] = float(np.median(cm[ci, order]))
    N["sv1_tested_genes_median_ctrl_mean"] = float(np.median(cm[ci, tested_any]))
    N["sv1_top200_n_ensg_or_lnc"] = int(sum(bool(re.match(r"ENSG|LINC|.*-AS\d|.*-DT$", genes[j])) for j in order))

# ------------------------------------------------------------------ selection: which Orion targets the release keeps
kept = set(zip(pp["context"], pp["target"]))
sel = []
for cname, c in sorted(meta["context_to_id"].items()):
    for t in sorted(lib["target_gene_name"].unique()):
        if t in gidx:
            m = float(cm[c, gidx[t]])
            cls = "below_floor" if m < FLOOR else "expressed"
        else:
            m, cls = np.nan, "absent"
        sel.append({"context": cname, "target": t, "ctrl_mean": m, "class": cls, "kept": (cname, t) in kept})
pd.DataFrame(sel).to_csv(RES / "selection.tsv", sep="\t", index=False, float_format="%.6g")

(RES / "numbers_01.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
