"""How often is a K562 genome-wide Perturb-seq profile explained by knockdown of a seed-matched off-target gene?

For both guides of every guide pair of the K562 genome-wide library, find NGG-PAM protospacers within 3 kb of every
MANE Select transcription start site (TSS) whose PAM-proximal end matches the guide over at least 11 contiguous
nucleotides (the seed). Sites are proximal (-100 to +300 bp of the TSS, in transcript orientation) or distal controls
(1 to 3 kb away on either side). For each eligible pair of perturbation P and seed-matched gene X, a hit needs
  (a) X mRNA under P in the bottom 1% of X across all targeting perturbations (X's own rows excluded), and
  (b) P's nearest neighbour (Pearson r on the 2,000 most variable genes, among phenotypic perturbations of other genes)
      is X's own knockdown or a perturbation whose profile correlates with X's at r >= 0.5.
The distal hit rate gives the number of proximal hits expected by chance. The GMIP -> MRPS33 seed is the calibration
case that these rules must recover.

Outputs: DATA/.../work/scope_seed_sites.tsv.gz (all sites), results/scope_tuples.tsv.gz (all perturbation-gene
pairs with a site), results/scope_proximal_hits.tsv, results/scope_summary.json
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyfaidx

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "gmip-guide-mrps33" / "dl"
WORK = DATA / "gmip-guide-mrps33" / "work"
WORK.mkdir(parents=True, exist_ok=True)
R = A / "results"
R.mkdir(exist_ok=True)
FLANK, PAD, W = 3000, 25, 11

# ---------------------------------------------------------------- library
lib = pd.read_csv(DL / "lib" / "sgrna_replogle.csv")
lib = lib.rename(columns={"unique sgRNA pair ID": "pair", "ensembl gene id": "ensg", "targeting sequence A": "seqA",
                          "targeting sequence B": "seqB"})
lib = lib[~lib.gene.astype(str).str.contains("non-targeting")].copy()
# a few library rows lack an Ensembl ID; fall back to the symbol so that same-gene checks still work
lib["gkey"] = lib.ensg.where(lib.ensg.notna(), "SYM:" + lib.gene.astype(str))
guides = []
for r in lib.itertuples():
    for ab, s in (("A", r.seqA), ("B", r.seqB)):
        s = str(s).upper()
        if len(s) != 20 or any(c not in "ACGT" for c in s):
            raise SystemExit(f"unexpected spacer {s} for {r.pair}")
        guides.append((r.pair, r.gene, r.ensg, r.gkey, ab, s))
G = pd.DataFrame(guides, columns=["pair", "gene", "ensg", "gkey", "ab", "spacer"])
enc = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate("ACGT"):
    enc[ord(c)] = i
    enc[ord(c.lower())] = i
pw = (4 ** np.arange(W - 1, -1, -1)).astype(np.int64)


def code_of(s):
    return int(enc[np.frombuffer(s.encode(), dtype=np.uint8)].astype(np.int64) @ pw)


G["seed_code"] = [code_of(s[-W:]) for s in G.spacer]
seed_codes = np.unique(G.seed_code.values)
seed_to_guides = G.groupby("seed_code").indices
print("library pairs", len(lib), "guides", len(G), flush=True)

# ---------------------------------------------------------------- MANE Select TSS
m = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
m = m[(m.MANE_status == "MANE Select") & m.GRCh38_chr.str.startswith("NC_")].copy()
m["chr"] = m.GRCh38_chr.map(lambda x: {23: "chrX", 24: "chrY"}.get(int(x.split("_")[1].split(".")[0]),
                                                                    "chr" + str(int(x.split("_")[1].split(".")[0]))))
m["ensg"] = m.Ensembl_Gene.str.split(".").str[0]
m["tss"] = np.where(m.chr_strand == "+", m.chr_start, m.chr_end).astype(int)   # 1-based
m = m.drop_duplicates("ensg").sort_values(["chr", "tss", "ensg"]).reset_index(drop=True)
print("MANE Select genes", len(m), flush=True)

# ---------------------------------------------------------------- scan
fa = pyfaidx.Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
comp = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
hits = []
for r in m.itertuples():
    if r.chr not in fa.keys():
        continue
    s0 = max(0, r.tss - 1 - FLANK - PAD)
    s1 = min(len(fa[r.chr]), r.tss - 1 + FLANK + PAD + 1)
    b = enc[np.frombuffer(fa[r.chr][s0:s1].encode(), dtype=np.uint8)]
    for strand in ("+", "-"):
        bb = b if strand == "+" else comp[b[::-1]]
        n = len(bb)
        p = np.arange(19, n - 3)            # p = PAM-proximal protospacer base; PAM at p+1..p+3 must be NGG
        p = p[(bb[p + 2] == 2) & (bb[p + 3] == 2)]
        if len(p) == 0:
            continue
        km = bb[p[:, None] - np.arange(W - 1, -1, -1)[None, :]]
        ok = (km < 4).all(1)
        p, km = p[ok], km[ok].astype(np.int64)
        codes = km @ pw
        sel = np.isin(codes, seed_codes)
        for pp, cc in zip(p[sel], codes[sel]):
            g_idx = s0 + pp if strand == "+" else s0 + (n - 1 - pp)   # 0-based coordinate of the PAM-proximal base
            tss0 = r.tss - 1
            rel = (g_idx - tss0) if r.chr_strand == "+" else (tss0 - g_idx)
            proto = bb[pp - 19: pp + 1]
            pam = "".join("ACGTN"[x] for x in bb[pp + 1: pp + 4])
            for k in seed_to_guides[int(cc)]:
                eq = enc[np.frombuffer(G.spacer.values[k].encode(), dtype=np.uint8)] == proto
                L = 0
                for e in eq[::-1]:
                    if not e:
                        break
                    L += 1
                hits.append((k, r.ensg, r.symbol, r.chr, r.chr_strand, int(r.tss), strand, int(g_idx), int(rel), L,
                             int((~eq).sum()), pam, "".join("ACGTN"[x] for x in proto)))
H = pd.DataFrame(hits, columns=["gidx", "x_ensg", "x_symbol", "chr", "x_strand", "x_tss", "proto_strand", "site0", "rel",
                                "seed_len", "mm20", "pam", "protospacer"])
H = H.join(G.drop(columns=["seed_code"]), on="gidx").drop(columns="gidx")
H = H.sort_values(["pair", "ab", "x_ensg", "site0", "proto_strand"]).reset_index(drop=True)
H.to_csv(WORK / "scope_seed_sites.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
print("seed sites (>= 11 nt, NGG) within 3 kb of a TSS:", len(H), flush=True)

# ---------------------------------------------------------------- windows and exclusions
H["window"] = np.where((H.rel >= -100) & (H.rel <= 300), "proximal",
                       np.where(((H.rel >= -3000) & (H.rel <= -1000)) | ((H.rel >= 1000) & (H.rel <= 3000)),
                                "distal", "other"))
H = H[H.window != "other"].copy()
H["stratum"] = pd.cut(H.seed_len, [10, 12, 16, 19, 20], labels=["11-12", "13-16", "17-19", "20"]).astype(str)
tss_by_ensg = m.set_index("ensg")[["chr", "tss"]]
near_perfect = set(map(tuple, H.loc[H.mm20 <= 1, ["pair", "x_ensg"]].values))


def excl(row):
    if row.x_ensg == row.gkey:
        return "same_gene"
    if (row.pair, row.x_ensg) in near_perfect:
        return "near_perfect_in_window"
    if row.gkey in tss_by_ensg.index:
        t = tss_by_ensg.loc[row.gkey]
        if t.chr == row.chr and abs(int(t.tss) - int(row.x_tss)) <= 5000:
            return "target_tss_within_5kb"
    if row.seed_len == 20:
        return "perfect_20"
    return ""


H["exclusion"] = [excl(r) for r in H.itertuples()]
print("window sites:", H.window.value_counts().to_dict(), "exclusions:", H.exclusion.value_counts().to_dict(), flush=True)

# ---------------------------------------------------------------- K562 genome-wide Perturb-seq
a = ad.read_h5ad(DL / "gwps" / "K562_gwps_normalized_bulk_01.h5ad")
obs = a.obs.copy()
obs["row"] = np.arange(len(obs))
lib_idx = lib.set_index("pair")
obs_t = obs[~obs.index.str.contains("non-targeting")].copy()
miss = [p for p in obs_t.index if p not in lib_idx.index]
if miss:
    print(f"WARNING: {len(miss)} targeting rows not in the library table, e.g. {miss[:5]}", flush=True)
obs_t = obs_t[obs_t.index.isin(lib_idx.index)]
obs_t["gene"] = lib_idx.loc[obs_t.index, "gene"].values
obs_t["gkey"] = lib_idx.loc[obs_t.index, "gkey"].values
p = obs_t.energy_test_p_value.values.astype(float)
n = len(p)
o = np.argsort(p, kind="stable")
q = p[o] * n / np.arange(1, n + 1)
q = np.minimum.accumulate(q[::-1])[::-1]
qq = np.empty(n)
qq[o] = np.minimum(q, 1)
obs_t["q"] = qq
X = np.asarray(a.X, dtype=np.float32)
fidx = {g: i for i, g in enumerate(a.var.index.astype(str))}
v = X[obs_t.row.values].var(0)
top = np.argsort(-v, kind="stable")[:2000]
ph = obs_t[obs_t.q < 0.05].copy()
print("targeting rows", len(obs_t), "phenotypic (BH q < 0.05)", len(ph), flush=True)
Z = X[ph.row.values][:, top].astype(np.float64)
Z = (Z - Z.mean(1, keepdims=True)) / Z.std(1, keepdims=True)
Rm = (Z @ Z.T) / Z.shape[1]
ph_pos = {lab: i for i, lab in enumerate(ph.index)}
ph_key = ph.gkey.values
nn = np.empty(len(ph), dtype=np.int64)
nnr = np.empty(len(ph))
for i in range(len(ph)):
    rr = Rm[i].copy()
    rr[ph_key == ph_key[i]] = -np.inf
    nn[i] = int(np.argmax(rr))
    nnr[i] = rr[nn[i]]
rep = obs_t.sort_values(["num_cells_filtered", "row"], ascending=[False, True]).drop_duplicates("gkey")
rep_label = dict(zip(rep.gkey, rep.index))
thr_cache = {}


def bottom1(xe):
    if xe not in thr_cache:
        thr_cache[xe] = float(np.percentile(X[obs_t.row.values[obs_t.gkey.values != xe], fidx[xe]], 1))
    return thr_cache[xe]


E = H[H.exclusion == ""].copy()
rows = []
for (pair, xe), g in E.groupby(["pair", "x_ensg"], sort=True):
    win = "proximal" if (g.window == "proximal").any() else "distal"
    best = g[g.window == win].sort_values(["seed_len", "mm20", "ab", "site0"], ascending=[False, True, True, True]).iloc[0]
    rec = dict(pair=pair, target=best.gene, x_ensg=xe, x_symbol=best.x_symbol, window=win, seed_len=int(best.seed_len),
               stratum=best.stratum, mm20=int(best.mm20), rel=int(best.rel), guide=best.ab, spacer=best.spacer,
               protospacer=best.protospacer, pam=best.pam)
    rec["P_in_screen"] = pair in obs_t.index
    rec["P_phenotypic"] = pair in ph_pos
    rec["X_measured"] = xe in fidx
    rec["X_row_phenotypic"] = bool(xe in rep_label and rep_label[xe] in ph_pos)
    rec["eligible"] = rec["P_phenotypic"] and rec["X_measured"] and rec["X_row_phenotypic"]
    if rec["P_in_screen"]:
        rec["target_control_expr"] = float(obs_t.loc[pair, "control_expr"])
        rec["P_ncells"] = float(obs_t.loc[pair, "num_cells_filtered"])
    if rec["P_in_screen"] and rec["X_measured"]:
        zx = float(X[obs_t.loc[pair, "row"], fidx[xe]])
        rec["z_X_in_P"] = zx
        rec["X_bottom1_thr"] = bottom1(xe)
        rec["a_X_down"] = zx <= rec["X_bottom1_thr"]
    if rec["eligible"]:
        xi, pi = ph_pos[rep_label[xe]], ph_pos[pair]
        module = set(np.where(Rm[xi] >= 0.5)[0]) | {xi}
        rec["module_size"] = len(module)
        rec["r_P_X"] = float(Rm[pi, xi])
        rec["nn_gene"] = ph.gene.values[nn[pi]]
        rec["nn_r"] = float(nnr[pi])
        rec["b_module"] = bool(nn[pi] in module)
        rec["hit"] = bool(rec["a_X_down"] and rec["b_module"])
    rows.append(rec)
T = pd.DataFrame(rows)
T.to_csv(R / "scope_tuples.tsv.gz", sep="\t", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})

# ---------------------------------------------------------------- summary
summ = {"n_pairs_library": int(len(lib)), "n_targeting_rows": int(len(obs_t)), "n_phenotypic_rows": int(len(ph)),
        "n_seed_sites": int(len(H)), "exclusions": {k: int(v) for k, v in H.exclusion.value_counts().sort_index().items()}}
el = T[T.eligible].copy()
el["hit"] = el.hit.astype(bool)
for st in ["11-12", "13-16", "all"]:
    s = el if st == "all" else el[el.stratum == st]
    d, pr = s[s.window == "distal"], s[s.window == "proximal"]
    rate_d = float(d.hit.mean())
    summ[f"stratum_{st}"] = dict(
        proximal_tuples=int(len(pr)), proximal_hit_tuples=int(pr.hit.sum()),
        proximal_hit_perturbations=int(pr[pr.hit].pair.nunique()), proximal_rate=float(pr.hit.mean()),
        distal_tuples=int(len(d)), distal_hit_tuples=int(d.hit.sum()), distal_rate=rate_d,
        expected_proximal_hits=rate_d * len(pr), excess=int(pr.hit.sum()) - rate_d * len(pr))
cal = T[(T.target == "GMIP") & (T.x_symbol == "MRPS33")]
summ["calibration_GMIP_MRPS33"] = cal.to_dict(orient="records")
hp = el[(el.window == "proximal") & el.hit].copy()
hp["barely_expressed"] = hp.target_control_expr < 0.1
summ["proximal_hit_perturbations_all"] = int(hp.pair.nunique())
summ["proximal_hit_perturbations_barely_expressed"] = int(hp[hp.barely_expressed].pair.nunique())
hc = pd.read_csv(DL / "hartman" / "replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
                 usecols=["gene", "guide_id", "offtarget_gene", "offtarget_ensembl"])
pairmap = {f"{r.sgID_A}|{r.sgID_B}": r.pair for r in lib.itertuples()}
hc["pair"] = hc.guide_id.map(pairmap)
summ["hartman_rows"] = int(len(hc))
summ["hartman_rows_unmapped"] = int(hc.pair.isna().sum())
hset = set(zip(hc.pair, hc.offtarget_ensembl))
hp["in_published_table"] = [(a_, b_) in hset for a_, b_ in zip(hp.pair, hp.x_ensg)]
summ["proximal_hits_in_published_table"] = int(hp.in_published_table.sum())
summ["proximal_hits_total"] = int(len(hp))
summ["barely_expressed_hits_in_published_table"] = int(hp[hp.barely_expressed].in_published_table.sum())
# guide pairs of barely expressed targets that have any row in the published table, whatever its off-target gene
# (the table lists a pair only if a guide pair of its target passed the pipeline's on-target knockdown test)
pub_pairs = set(hc.pair.dropna())
summ["barely_expressed_pairs_with_any_published_row"] = int(
    hp[hp.barely_expressed].pair.drop_duplicates().isin(pub_pairs).sum())
hp = hp.sort_values(["r_P_X", "pair"], ascending=[False, True])
hp.to_csv(R / "scope_proximal_hits.tsv", sep="\t", index=False, float_format="%.6g")
(R / "scope_summary.json").write_text(json.dumps(summ, indent=1, default=str) + "\n")
print(json.dumps({k: v for k, v in summ.items() if k != "calibration_GMIP_MRPS33"}, indent=1, default=str))
print("calibration:", cal[["pair", "x_symbol", "window", "seed_len", "mm20", "rel", "pam", "z_X_in_P", "hit"]].to_string())
