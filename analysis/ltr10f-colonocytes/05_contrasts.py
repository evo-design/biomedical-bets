"""Subfamily-level LTR10F accessibility by population, the primary contrasts and their controls (step 05).

Reads DATA/ltr10f-colonocytes/agg and regions; writes results/:
  donor_values.tsv        per population and donor: cells, insertions, promoter enrichment, LTR10F/LTR10A raw E,
                          promoter-normalised and local-flank values, AP-1 index, TSS enrichment
  contrasts.tsv           primary and sensitivity contrasts with two-level bootstrap 95% CIs
  leave_one_out.tsv       primary contrast with each donor left out
  marker_controls.tsv     colonocyte and stem marker promoters by population and donor (label checks)
  shuffle_null.tsv        LTR10F and LTR10A against 100 GC- and length-matched shuffled sets, by population
  quality_matched.tsv     primary contrast with tumour cells reweighted to the colonocytes' quality distribution
                          (colonocytes in quality bins that hold no tumour cells are dropped)
  mappable.tsv            primary contrast on copies with Umap k100 fraction >= 0.9, copy-and-donor bootstrap
  subfamilies.tsv         colonocyte-versus-tumour contrast for every LTR subfamily with >= 100 copies (specificity)
  group_ranking.tsv       promoter-normalised LTR10F accessibility of every labelled cell group, by dataset
  composition.tsv         share of normal-tissue cells and LTR10F insertions contributed by colonocytes
  numbers_05.json         values quoted in the text
"""
import json

import numpy as np
import pandas as pd

from ltrlib import (AGG, POPS, REG, RES, BootCache, by_donor, effective_genome, in_pop, lg_with_totals, load_cells,
                    set_bp, stable_rng)

cells = load_cells()
G = effective_genome()
BP = set_bp()
BP["bg"] = G
copies = pd.read_csv(REG / "ltr_copies.tsv.gz", sep="\t")
lg = pd.read_csv(AGG / "lg.tsv", sep="\t")
lgt = lg_with_totals(cells, lg)
mats = np.load(AGG / "lg_mats.npz", allow_pickle=False)
NUM = {}


def pop(p):
    return cells[in_pop(cells, p)]


# ---------------------------------------------------------------- per-cell quality
cells["tsse"] = ((cells.tss_core + 0.5) / BP["tss_core"]) / ((cells.tss_flank + 0.5) / BP["tss_flank"])
cells["logfrag"] = np.log10(cells.n_frag)

# ---------------------------------------------------------------- GSE184462 colonocyte-like group (marker promoters)
genes = pd.read_csv(REG / "promoters_gene.tsv.gz", sep="\t")
COLMARK = ["CA1", "CA2", "CA4", "SLC26A3", "SLC26A2", "AQP8", "CEACAM7", "GUCA2A", "GUCA2B", "KRT20"]
STEMMARK = ["LGR5", "ASCL2", "SMOC2", "OLFM4"]
gi_col = genes.index[genes.gene.isin(COLMARK)].to_numpy()
gi_stem = genes.index[genes.gene.isin(STEMMARK)].to_numpy()
if len(gi_col) != len(COLMARK) or len(gi_stem) != len(STEMMARK):
    raise SystemExit("marker gene missing from the promoter table")
PG = mats["promgene"]
mk_rows = []
for p in POPS:
    donors, M, prom, bg = by_donor(lgt, PG, p)
    for i, d in enumerate(donors):
        allp = M[i].sum() / len(genes)
        mk_rows.append(dict(pop=p, donor=d, colonocyte_markers=M[i, gi_col].sum() / len(gi_col) / allp,
                            stem_markers=M[i, gi_stem].sum() / len(gi_stem) / allp))
mk = pd.DataFrame(mk_rows)
mk.to_csv(RES / "marker_controls.tsv", sep="\t", index=False, float_format="%.6g")
g184 = mk[mk["pop"].isin(["G184_ep1", "G184_ep2", "G184_ep3"])].groupby("pop").colonocyte_markers.mean()
G184_COL = g184.idxmax()
print("GSE184462 colonocyte-like group:", G184_COL, g184.round(3).to_dict(), flush=True)
POPS["G184_col"] = POPS[G184_COL]

# ---------------------------------------------------------------- donor-level table
rows = []
for p in POPS:
    c = pop(p)
    if c.empty:
        raise SystemExit(f"empty population {p}")
    g = c.groupby("donor").agg(n_cells=("barcode", "size"), bg=("bg", "sum"), prom=("prom", "sum"),
                               LTR10F=("LTR10F", "sum"), LTR10A=("LTR10A", "sum"), fF=("flank_LTR10F", "sum"),
                               fA=("flank_LTR10A", "sum"), ap1=("ap1", "sum"), tc=("tss_core", "sum"),
                               tf=("tss_flank", "sum"), n_frag=("n_frag", "sum"), short=("n_short", "sum"),
                               med_tsse=("tsse", "median"), med_logfrag=("logfrag", "median"))
    bgd = g.bg / G
    g["E_prom"] = g.prom / BP["prom"] / bgd
    for s, f in (("LTR10F", "fF"), ("LTR10A", "fA")):
        g[f"E_{s}"] = g[s] / BP[s] / bgd
        g[f"N_{s}"] = g[f"E_{s}"] / g.E_prom
        g[f"L_{s}"] = (g[s] / BP[s]) / (g[f] / BP[f"flank_{s}"])
    g["E_ap1"] = g.ap1 / BP["ap1"] / bgd
    g["N_ap1"] = g.E_ap1 / g.E_prom
    g["tsse"] = (g.tc / BP["tss_core"]) / (g.tf / BP["tss_flank"])
    g["frac_short"] = g.short / g.n_frag
    g.insert(0, "pop", p)
    rows.append(g.reset_index())
dv = pd.concat(rows, ignore_index=True)
dv.to_csv(RES / "donor_values.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- contrasts
bc = BootCache(cells, BP)
spec = {  # name: (pop A, pop B, numerator, denominator)
    "T_vs_Ncol_norm_F": ("T", "N_col", "LTR10F", "prom"),
    "T_vs_Ncol_raw_F": ("T", "N_col", "LTR10F", "bg"),
    "T_vs_Ncol_local_F": ("T", "N_col", "LTR10F", "flank_LTR10F"),
    "Tstrict_vs_Ncol_norm_F": ("T_strict", "N_col", "LTR10F", "prom"),
    "Tstem_vs_Ncol_norm_F": ("T_stem", "N_col", "LTR10F", "prom"),
    "TTA_vs_Ncol_norm_F": ("T_TA", "N_col", "LTR10F", "prom"),
    "T_vs_NFAPcol_norm_F": ("T", "NFAP_col", "LTR10F", "prom"),
    "NFAPcol_vs_Ncol_norm_F": ("NFAP_col", "N_col", "LTR10F", "prom"),
    "T_vs_Nstem_norm_F": ("T", "N_stem", "LTR10F", "prom"),
    "T_vs_NTA_norm_F": ("T", "N_TA", "LTR10F", "prom"),
    "Ncol_vs_Nstem_norm_F": ("N_col", "N_stem", "LTR10F", "prom"),
    "Ncol_vs_NTA_norm_F": ("N_col", "N_TA", "LTR10F", "prom"),
    "Ncol_vs_Nstem_local_F": ("N_col", "N_stem", "LTR10F", "flank_LTR10F"),
    "P_vs_Ncol_norm_F": ("P_epi", "N_col", "LTR10F", "prom"),
    "P_vs_Nstem_norm_F": ("P_epi", "N_stem", "LTR10F", "prom"),
    "Ttissue_vs_Ntissue_norm_F": ("T_tissue", "N_tissue", "LTR10F", "prom"),
    "Ttissue_vs_Ntissue_raw_F": ("T_tissue", "N_tissue", "LTR10F", "bg"),
    "Ttissue_vs_Ntissue_local_F": ("T_tissue", "N_tissue", "LTR10F", "flank_LTR10F"),
    "T_vs_Ncol_norm_A": ("T", "N_col", "LTR10A", "prom"),
    "T_vs_Ncol_local_A": ("T", "N_col", "LTR10A", "flank_LTR10A"),
    "Ncol_vs_Nstem_norm_A": ("N_col", "N_stem", "LTR10A", "prom"),
    "G273col_vs_G273stem_norm_F": ("G273_col", "G273_stem", "LTR10F", "prom"),
    "G273col_vs_G273stem_local_F": ("G273_col", "G273_stem", "LTR10F", "flank_LTR10F"),
    "G184col_vs_G184goblet_norm_F": ("G184_col", "G184_goblet", "LTR10F", "prom"),
    "TCGA_vs_G273col_norm_F": ("TCGA_mal", "G273_col", "LTR10F", "prom"),
    "TCGA_vs_G273col_raw_F": ("TCGA_mal", "G273_col", "LTR10F", "bg"),
    "TCGA_vs_G273col_local_F": ("TCGA_mal", "G273_col", "LTR10F", "flank_LTR10F"),
    "TCGA_vs_G184col_norm_F": ("TCGA_mal", "G184_col", "LTR10F", "prom"),
    "TCGA_vs_G184col_raw_F": ("TCGA_mal", "G184_col", "LTR10F", "bg"),
    "TCGA_vs_G184col_local_F": ("TCGA_mal", "G184_col", "LTR10F", "flank_LTR10F"),
    "TCGA_vs_G273stem_norm_F": ("TCGA_mal", "G273_stem", "LTR10F", "prom"),
    "TCGA_vs_Ncol_norm_F": ("TCGA_mal", "N_col", "LTR10F", "prom"),
    "T_vs_G273col_norm_F": ("T", "G273_col", "LTR10F", "prom"),
    "TCGA_vs_T_norm_F": ("TCGA_mal", "T", "LTR10F", "prom"),
    "TCGA_vs_G273col_norm_A": ("TCGA_mal", "G273_col", "LTR10A", "prom"),
    "TCGA_vs_G184col_norm_A": ("TCGA_mal", "G184_col", "LTR10A", "prom"),
    "T_vs_Ncol_norm_ap1": ("T", "N_col", "ap1", "prom"),
    "Ncol_vs_Nstem_norm_ap1": ("N_col", "N_stem", "ap1", "prom"),
    "TCGA_vs_G273col_norm_ap1": ("TCGA_mal", "G273_col", "ap1", "prom"),
    "T_vs_Ncol_raw_prom": ("T", "N_col", "prom", "bg"),
}
out = []
for k, (a, b, n_, d_) in spec.items():
    r = bc.contrast(a, b, n_, d_, name=k)
    r.update(name=k, pop_a=a, pop_b=b, num=n_, den=d_)
    out.append(r)
    print(k, round(r["est"], 3), round(r["lo"], 3), round(r["hi"], 3), r["n_a"], r["n_b"], flush=True)


def save_contrasts(rows, path):
    t = pd.DataFrame(rows)
    t["donors_a"] = t.donors_a.map(lambda x: json.dumps(x, sort_keys=True))
    t["donors_b"] = t.donors_b.map(lambda x: json.dumps(x, sort_keys=True))
    cols = [c for c in ["name", "pop_a", "pop_b", "num", "den", "left_out", "est", "lo", "hi", "n_a", "n_b", "cells_a",
                        "cells_b", "donors_a", "donors_b"] if c in t.columns]
    t[cols].to_csv(path, sep="\t", index=False, float_format="%.6g")
    return t


ct = save_contrasts(out, RES / "contrasts.tsv").set_index("name")

# ---------------------------------------------------------------- leave one donor out (primary contrast)
T_cells, N_cells = pop("T"), pop("N_col")
loo = []
for grp, c in (("T", T_cells), ("N_col", N_cells)):
    for d in sorted(c.donor.unique()):
        ca = T_cells[T_cells.donor != d] if grp == "T" else T_cells
        cb = N_cells[N_cells.donor != d] if grp == "N_col" else N_cells
        r = BootCache(pd.concat([ca, cb]), BP, B=2000).contrast("T", "N_col", "LTR10F", "prom", name=f"loo|{d}")
        r.update(name="T_vs_Ncol_norm_F", left_out=d, pop_a="T", pop_b="N_col", num="LTR10F", den="prom")
        loo.append(r)
        print("leave out", d, round(r["est"], 3), round(r["lo"], 3), round(r["hi"], 3), flush=True)
loo = save_contrasts(loo, RES / "leave_one_out.tsv")

# ---------------------------------------------------------------- quality-matched
qb_t = np.quantile(N_cells.tsse, [0.2, 0.4, 0.6, 0.8])
qb_d = np.quantile(N_cells.logfrag, [0.2, 0.4, 0.6, 0.8])


def qbin(c):
    return np.digitize(c.tsse, qb_t) * 5 + np.digitize(c.logfrag, qb_d)


bt, bn = qbin(T_cells), qbin(N_cells)
pt = np.bincount(bt, minlength=25) / len(bt)
keep_n = pt[bn] > 0
pn_k = np.bincount(bn[keep_n], minlength=25) / keep_n.sum()
w_t = np.where(pt[bt] > 0, pn_k[bt] / np.where(pt[bt] > 0, pt[bt], 1.0), 0.0)
qcache = BootCache(pd.concat([T_cells, N_cells[keep_n]]), BP)
qm = []
for label, n_, d_ in (("norm", "LTR10F", "prom"), ("local", "LTR10F", "flank_LTR10F"), ("raw", "LTR10F", "bg")):
    r = qcache.contrast("T", "N_col", n_, d_, wa=w_t, tag_a="qmatch", name=f"qmatch|{label}")
    r.update(name=f"T_vs_Ncol_{label}_F_quality_matched", pop_a="T", pop_b="N_col", num=n_, den=d_)
    qm.append(r)
    print("quality matched", label, round(r["est"], 3), round(r["lo"], 3), round(r["hi"], 3), flush=True)
qm = save_contrasts(qm, RES / "quality_matched.tsv")
NUM["quality_matched_tumour_cells_with_weight"] = int((w_t > 0).sum())
NUM["quality_matched_colonocytes_kept"] = int(keep_n.sum())
NUM["median_tsse_T"] = float(np.median(T_cells.tsse))
NUM["median_tsse_Ncol"] = float(np.median(N_cells.tsse))
NUM["median_frag_T"] = float(np.median(T_cells.n_frag))
NUM["median_frag_Ncol"] = float(np.median(N_cells.n_frag))

# ---------------------------------------------------------------- shuffled matched sets
CP = mats["copy"]
copy_ids = mats["copy_ids"].astype(str)
cinfo = copies.set_index("copy_id").loc[copy_ids].reset_index()
sh_rows = []
for p in ["N_col", "N_stem", "T", "TCGA_mal", "G273_col", "G184_col", "N_tissue"]:
    m = in_pop(lgt, p)
    for s, key in (("LTR10F", "shufF"), ("LTR10A", "shufA")):
        obs = CP[m][:, (cinfo.subfamily == s).to_numpy()].sum()
        null = mats[key][m].sum(0)
        sh_rows.append(dict(pop=p, subfamily=s, observed=int(obs), null_mean=float(null.mean()),
                            null_p99=float(np.percentile(null, 99)), null_max=int(null.max()),
                            ratio_to_null_mean=float(obs / null.mean()), n_null_ge_obs=int((null >= obs).sum())))
sh = pd.DataFrame(sh_rows)
sh.to_csv(RES / "shuffle_null.tsv", sep="\t", index=False, float_format="%.6g")


# ---------------------------------------------------------------- mappability-restricted copies
def copy_contrast(pa, pb, sel, B=2000, name=""):
    """Mean donor log2(copy density / promoter density), A minus B; bootstrap over copies, then donors."""
    lens = cinfo.length.to_numpy(float)[sel]
    grp = {}
    for p in (pa, pb):
        donors, M, prom, bg = by_donor(lgt, CP[:, sel], p)
        grp[p] = (M.astype(float), prom / BP["prom"])

    def vals(p, w):
        M, pd_ = grp[p]
        return np.log2(((M @ w) / (lens @ w)) / pd_)

    n = int(sel.sum())
    w1 = np.ones(n)
    est = vals(pa, w1).mean() - vals(pb, w1).mean()
    rng = stable_rng("copyboot", name)
    reps = np.empty(B)
    for i in range(B):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        a, b = vals(pa, w), vals(pb, w)
        reps[i] = a[rng.integers(0, len(a), len(a))].mean() - b[rng.integers(0, len(b), len(b))].mean()
    lo, hi = np.percentile(reps, [2.5, 97.5])
    return dict(est=float(est), lo=float(lo), hi=float(hi), n_copies=n)


isF = (cinfo.subfamily == "LTR10F").to_numpy()
mp_rows = []
for label, sel in (("all", isF), ("umap_ge_0.9", isF & (cinfo.umap_frac >= 0.9).to_numpy())):
    for pa, pb in (("T", "N_col"), ("TCGA_mal", "G273_col")):
        r = copy_contrast(pa, pb, sel, name=f"{label}|{pa}|{pb}")
        r.update(copies=label, pop_a=pa, pop_b=pb)
        mp_rows.append(r)
        print("copy bootstrap", label, pa, pb, round(r["est"], 3), round(r["lo"], 3), round(r["hi"], 3), flush=True)
mp = pd.DataFrame(mp_rows)
mp.to_csv(RES / "mappable.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- every LTR subfamily (specificity)
SF = mats["subfam"]
sub_names = mats["subfam_names"].astype(str)
cs = copies.groupby("subfamily").agg(n_copies=("copy_id", "size"), bp=("length", "sum"),
                                     family=("family", "first")).reindex(sub_names)
pairs = (("T", "N_col"), ("TCGA_mal", "G273_col"), ("TCGA_mal", "G184_col"), ("N_col", "N_stem"))
vals = {}
for p in ["T", "N_col", "N_stem", "TCGA_mal", "G273_col", "G184_col"]:
    donors, M, prom, bg = by_donor(lgt, SF, p)
    # donor x subfamily, 0.5 pseudo-insertion
    vals[p] = np.log2(((M + 0.5) / cs.bp.to_numpy()[None, :]) / (prom / BP["prom"])[:, None])
    vals[p + "_raw"] = np.log2(((M + 0.5) / cs.bp.to_numpy()[None, :]) / (bg / G)[:, None])
sft = cs.reset_index().rename(columns={"index": "subfamily"})
for pa, pb in pairs:
    sft[f"{pa}_vs_{pb}"] = vals[pa].mean(0) - vals[pb].mean(0)
for p in ["N_col", "T", "TCGA_mal", "G273_col"]:
    sft[f"rawE_{p}"] = vals[p + "_raw"].mean(0)
sft = sft[sft.n_copies >= 100].sort_values("subfamily").reset_index(drop=True)
sft.to_csv(RES / "subfamilies.tsv", sep="\t", index=False, float_format="%.6g")
erv1 = sft[(sft.family == "ERV1") & sft.n_copies.between(192, 768)]
sfi = sft.set_index("subfamily")
for pa, pb in pairs:
    col = f"{pa}_vs_{pb}"
    v = sfi[col]
    NUM[f"subfam_rank_{col}_LTR10F"] = int((v < v["LTR10F"]).sum() + 1)  # 1 = most negative
    NUM[f"subfam_rank_{col}_LTR10A"] = int((v < v["LTR10A"]).sum() + 1)
    NUM[f"erv1_rank_{col}_LTR10F"] = int((erv1[col] < v["LTR10F"]).sum() + 1)
    NUM[f"erv1_median_{col}"] = float(erv1[col].median())
    NUM[f"subfam_median_{col}"] = float(v.median())
    NUM[f"subfam_frac_negative_{col}"] = float((v < 0).mean())
NUM["n_subfamilies_100"] = int(len(sft))
NUM["n_erv1_matched"] = int(len(erv1))
NUM["rawE_rank_Ncol_LTR10F"] = int((sfi.rawE_N_col > sfi.loc["LTR10F", "rawE_N_col"]).sum() + 1)
NUM["rawE_rank_T_LTR10F"] = int((sfi.rawE_T > sfi.loc["LTR10F", "rawE_T"]).sum() + 1)

# ---------------------------------------------------------------- every labelled cell group (where LTR10F is most open)
gr = []
for ds in ["becker", "gse273194", "gse184462", "tcga"]:
    c = cells[cells.dataset == ds]
    if ds == "gse184462":
        c = c[c["sample"].str.startswith("colon_transverse")]
    for (cls, grp), g in c.groupby(["sample_class", "group"], observed=True):
        if len(g) < 200:
            continue
        d = g.groupby("donor")[["LTR10F", "LTR10A", "prom", "bg"]].sum()
        d = d[(d.prom > 0) & (d.LTR10F > 0)]
        if d.empty:
            continue
        v = np.log2((d.LTR10F / BP["LTR10F"]) / (d.prom / BP["prom"]))
        va = np.log2((d.LTR10A.clip(lower=0.5) / BP["LTR10A"]) / (d.prom / BP["prom"]))
        vr = np.log2((d.LTR10F / BP["LTR10F"]) / (d.bg / G))
        gr.append(dict(dataset=ds, sample_class=cls, group=grp, n_cells=len(g), n_donors=len(d),
                       norm_LTR10F=float(v.mean()), raw_LTR10F=float(vr.mean()), norm_LTR10A=float(va.mean())))
gr = pd.DataFrame(gr).sort_values(["dataset", "norm_LTR10F", "group"], ascending=[True, False, True])
gr = gr.reset_index(drop=True)
gr.to_csv(RES / "group_ranking.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- composition of normal tissue (bulk dilution)
comp = []
for p_t, p_c in (("N_tissue", "N_col"), ("G273_tissue", "G273_col"), ("G184_tissue", "G184_col")):
    ct_, cc_ = pop(p_t), pop(p_c)
    for d in sorted(ct_.donor.unique()):
        a, b = ct_[ct_.donor == d], cc_[cc_.donor == d]
        comp.append(dict(tissue=p_t, colonocytes=p_c, donor=d, n_cells=len(a), n_colonocytes=len(b),
                         frac_cells=len(b) / len(a), frac_LTR10F_insertions=b.LTR10F.sum() / a.LTR10F.sum(),
                         frac_insertions=b.n_ins.sum() / a.n_ins.sum()))
comp = pd.DataFrame(comp)
comp.to_csv(RES / "composition.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- numbers
for k in ct.index:
    for f in ("est", "lo", "hi"):
        NUM[f"{k}_{f}"] = float(ct.loc[k, f])
    for f in ("n_a", "n_b", "cells_a", "cells_b"):
        NUM[f"{k}_{f}"] = int(ct.loc[k, f])
NUM["loo_min"] = float(loo.est.min())
NUM["loo_max"] = float(loo.est.max())
NUM["loo_hi_max"] = float(loo.hi.max())
for r in qm.itertuples():
    NUM[f"{r.name}_est"], NUM[f"{r.name}_lo"], NUM[f"{r.name}_hi"] = float(r.est), float(r.lo), float(r.hi)
for r in mp.itertuples():
    k = f"copyboot_{r.copies}_{r.pop_a}_vs_{r.pop_b}"
    NUM[f"{k}_est"], NUM[f"{k}_lo"], NUM[f"{k}_hi"] = float(r.est), float(r.lo), float(r.hi)
    NUM[f"{k}_n"] = int(r.n_copies)
for r in sh.itertuples():
    k = f"shuffle_{r.pop}_{r.subfamily}"
    NUM[f"{k}_ratio"], NUM[f"{k}_n_ge"] = float(r.ratio_to_null_mean), int(r.n_null_ge_obs)
    NUM[f"{k}_obs_gt_p99"] = int(r.observed > r.null_p99)
mkd = mk.groupby("pop")[["colonocyte_markers", "stem_markers"]].mean()
for p in ["N_col", "N_stem", "N_TA", "T", "G273_col", "G273_stem", "G184_ep1", "G184_ep2", "G184_ep3", "TCGA_mal"]:
    NUM[f"markers_col_{p}"] = float(mkd.loc[p, "colonocyte_markers"])
    NUM[f"markers_stem_{p}"] = float(mkd.loc[p, "stem_markers"])
k5 = mk[mk["pop"].isin(["N_col", "N_stem"])].pivot(index="donor", columns="pop", values="colonocyte_markers")
NUM["K5_donors_col_gt_stem"] = int((k5.N_col > k5.N_stem).sum())
NUM["K5_n_donors"] = int(len(k5))
NUM["G184_col_group"] = G184_COL
cb = comp.groupby("tissue")[["frac_cells", "frac_LTR10F_insertions"]].mean()
for t in cb.index:
    NUM[f"comp_{t}_frac_cells"] = float(cb.loc[t, "frac_cells"])
    NUM[f"comp_{t}_frac_LTR10F"] = float(cb.loc[t, "frac_LTR10F_insertions"])
nd = dv.groupby("pop").agg(n_donors=("donor", "size"), n_cells=("n_cells", "sum"))
for p in nd.index:
    NUM[f"pop_{p}_donors"] = int(nd.loc[p, "n_donors"])
    NUM[f"pop_{p}_cells"] = int(nd.loc[p, "n_cells"])
top = gr[gr.dataset == "becker"].iloc[0]
NUM["becker_top_group"] = f"{top.sample_class}|{top.group}"
json.dump(NUM, open(RES / "numbers_05.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
