"""Pathway scores and gene-level changes for the surgical-sampling comparison.

Datasets (fetch_data.sh):
  POETIC (GSE105777): core-cut biopsies at baseline and at surgery, randomized to 2 weeks of an aromatase inhibitor
      (AI) or no presurgical treatment.
  Edinburgh (GSE76728): untreated tumors sampled by core biopsy and then by excision biopsy.
  NeoPalAna (GSE93204): biopsies at baseline, after 4 weeks of anastrozole (C1D1), after 2 more weeks with palbociclib
      (C1D15), and at surgery.
  MCF7 (GSE295260): STAR gene counts of cycling cells and of cells after 21 days of palbociclib (also day-18
      palbociclib plus fulvestrant and day-14 doxorubicin).

Scores: the mean of median-collapsed probe values over the Hallmark TNF-alpha signaling via NF-kB (TNF) or E2F
targets genes measured in every sample of a series. Changes are paired (later minus earlier sample of a patient).
Gene-level profiles are the mean paired change of each TNF gene; MCF7 profiles are the change in mean log2(1 + CPM)
from cycling cells. Spearman correlations use the TNF genes measured in NeoPalAna's paired samples, in every POETIC and
Edinburgh sample, and in the MCF7 counts.

Outputs in results/: pairs.tsv (per-patient score changes), contrasts.tsv (summaries), poetic_arms.tsv (arm
comparison), neopalana_scores.tsv (per-sample scores for the trajectories), gene_changes.tsv (gene-level profiles),
correlations.tsv (Spearman correlations and the bootstrap of their difference), mcf7.tsv. Standardized changes are
columns of contrasts.tsv.
"""
import csv
import gzip
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "palbociclib-surgical-sampling"
OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
SEED = 263
N_BOOT = 2000

SHA = {
    "geo/GSE105777_series_matrix.txt.gz": "5b8c839abe5891c323141947ae1bf3a589b99c334b0546279dc2dd391c967f39",
    "geo/GSE76728_series_matrix.txt.gz": "d038aabbc16510944ea39b2d7e27d79920f04273bf179b55994292eb53c0e2c7",
    "geo/GSE93204_series_matrix.txt.gz": "158c07898de101c71b0b3a429721bcc81bbd9d5122d44a12aa2673972bf72aae",
    "geo/GPL10558.annot.gz": "c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45",
    "geo/GPL6480.annot.gz": "aacec81b2d95f183f0827b43e769388a92917811b81920c13ecc8fe148c5a3ab",
    "ref/h.all.v2025.1.Hs.symbols.gmt": "f22066af72e215ccb7b89d88e492c07e1eef17534c2ca7b0f9902cfecbbdd8e9",
    "ref/hgnc_complete_set_2026-12-04.txt": "e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526",
    "geo/mcf7/GSM9844031_MCF7_HS_Cycling_rep1_2_ReadsPerGene.out.tab.gz": "d9efcde8d1bd78d56b25fd92f50075dac2ee944f237b7e5ea6cdab7e2df25d4f",
    "geo/mcf7/GSM9844032_MCF7_HS_Cycling_rep2_3_ReadsPerGene.out.tab.gz": "04714bb99d0983c79735dda4cb77c781ecf8d2f41bea256bccbb4b6d95da2e3d",
    "geo/mcf7/GSM9844033_MCF7_HS_Cycling_rep3_13_ReadsPerGene.out.tab.gz": "a6752b87006b7e2e3987b1c6ee2a163be06731f3024b73768d4b54b8ced99b67",
    "geo/mcf7/GSM9844034_MCF7_HS_Cycling_rep4_14_ReadsPerGene.out.tab.gz": "e6ab3b3f91c1d18116c0420c3d0faff422990a2569dbba9c366d8ed6d5484324",
    "geo/mcf7/GSM9844035_MCF7_HS_day14.Doxo_rep1_6_ReadsPerGene.out.tab.gz": "4e51d21f193ab0ed1805d45ab74d54f7b4689e6c9c6e9bd5c890ffa50673ffed",
    "geo/mcf7/GSM9844036_MCF7_HS_day14.Doxo_rep2_7_ReadsPerGene.out.tab.gz": "9abb419172f264960a073b07683c101a4e1a521f2c3535bfee993004184c0d55",
    "geo/mcf7/GSM9844037_MCF7_HS_day14.Doxo_rep3_8_ReadsPerGene.out.tab.gz": "8e9626d6f60570320370678836b01dc42af69ed902b8d4c18c8569b90c3e8238",
    "geo/mcf7/GSM9844038_MCF7_HS_day21.Palbo_rep1_9_ReadsPerGene.out.tab.gz": "2b6023d3e76c4b57d5545d67303166a377f4a8851ee61b85e9a38d9692005dbf",
    "geo/mcf7/GSM9844039_MCF7_HS_day21.Palbo_rep2_10_ReadsPerGene.out.tab.gz": "66a7a5f0bd657b201dc658afd0873344fc785fd5372fb0a14f8923308d1cd576",
    "geo/mcf7/GSM9844040_MCF7_HS_day21.Palbo_rep3_12_ReadsPerGene.out.tab.gz": "2209a0ae334abd16e1cfd61a724a6c79bfda95e93b4772931bd1d7d091f12e29",
    "geo/mcf7/GSM9844041_MCF7_HS_day18.PalboandFulv_rep1_20_ReadsPerGene.out.tab.gz": "9050ea8b94239037ef0828a442d02e8fc780fa2295fe935ec21a06161fa8cb23",
    "geo/mcf7/GSM9844042_MCF7_HS_day18.PalboandFulv_rep2_21_ReadsPerGene.out.tab.gz": "3020732eec9f861ecc47f1be9662124f1844bfb6201acefccf41a58eeb7a15ab",
}
assert len(list((D / "geo/mcf7").glob("*.gz"))) == 12, "expected the 12 MCF7 count files listed in SHA"
for rel, h in SHA.items():
    got = hashlib.sha256((D / rel).read_bytes()).hexdigest()
    if got != h:
        raise SystemExit(f"{rel}: sha256 {got} differs from the version analyzed ({h})")

sets = {}
for line in (D / "ref/h.all.v2025.1.Hs.symbols.gmt").read_text().splitlines():
    a = line.split("\t")
    sets[a[0]] = a[2:]
TNF, E2F = sets["HALLMARK_TNFA_SIGNALING_VIA_NFKB"], sets["HALLMARK_E2F_TARGETS"]
assert len(TNF) == 200 and len(E2F) == 200
# immediate-early and stress genes, and secreted inflammatory factors (fixed lists, applied to the TNF set)
IEG = set("FOS FOSB JUN JUNB EGR1 EGR2 EGR3 ATF3 DUSP1 DUSP2 NR4A1 NR4A2 NR4A3 IER2 IER3 IER5 KLF2 KLF4 KLF6 ZFP36 "
          "BTG2 PPP1R15A GADD45B CCN1 MAFF SOCS3 CD69 RHOB".split())
SAS = set("IL6 IL1B IL1A CXCL8 CXCL1 CXCL2 CXCL3 CCL2 CCL20 CXCL10 IL1RN SERPINE1 PTGS2 LIF".split())
assert len(IEG) == 28 and len(SAS) == 14  # list sizes stated on the page


def read_series(gse):
    meta = {}
    with gzip.open(D / f"geo/{gse}_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                a = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                meta.setdefault(a[0], []).append(a[1:])
        mat = pd.read_csv(f, sep="\t", index_col=0, comment="!", low_memory=False)
    return meta, mat.apply(pd.to_numeric, errors="coerce")


def annot(gpl):
    m = {}
    with gzip.open(D / f"geo/{gpl}.annot.gz", "rt") as f:
        header = None
        for line in f:
            if line.startswith("ID\t"):
                header = True
                continue
            if header is None or line[0] in "!#":
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) > 2 and a[2].strip() and "///" not in a[2]:
                m[a[0]] = a[2].strip()
    return m


def collapse(mat, amap):
    sub = mat.loc[mat.index.intersection(list(amap))]
    return sub.groupby(sub.index.map(amap)).median()


def score(expr, genes):
    v = expr.reindex([g for g in genes if g in expr.index])
    v = v[v.notna().all(axis=1)]
    return v.mean(axis=0), list(v.index)


def paired(info, a, b):
    """Sample ids (earlier, later) for patients with both time points; first sample per patient and time."""
    A = info[info.time == a].reset_index().drop_duplicates("pid").set_index("pid")
    B = info[info.time == b].reset_index().drop_duplicates("pid").set_index("pid")
    c = sorted(A.index.intersection(B.index))
    return A.loc[c, "gsm"].values, B.loc[c, "gsm"].values, c


# ---- load the three patient series ---------------------------------------------------------------------------------
A10558, A6480 = annot("GPL10558"), annot("GPL6480")
meta, mat = read_series("GSE105777")
gsm = meta["!Sample_geo_accession"][0]
ex_p = collapse(mat[gsm], A10558)
rows = []
for g, t in zip(gsm, meta["!Sample_title"][0]):
    m1 = re.fullmatch(r"AI\.Treated\.(\d+)([BS])", t)
    m2 = re.fullmatch(r"(\d+)([DS]) \[reanalysis\]", t)
    if m1:
        rows.append((g, "AI", "AI" + m1.group(1), "pre" if m1.group(2) == "B" else "post"))
    elif m2:
        rows.append((g, "none", "N" + m2.group(1), "pre" if m2.group(2) == "D" else "post"))
    else:
        raise ValueError(t)
info_p = pd.DataFrame(rows, columns=["gsm", "arm", "pid", "time"]).set_index("gsm")

meta, mat = read_series("GSE76728")
gsm = meta["!Sample_geo_accession"][0]
ex_e = collapse(mat[gsm], A10558)
info_e = pd.DataFrame([(g, *re.fullmatch(r"breast-tum-nit-(\d+)-(CB|EB)", t).groups())
                       for g, t in zip(gsm, meta["!Sample_title"][0])], columns=["gsm", "pid", "time"]).set_index("gsm")

meta, mat = read_series("GSE93204")
gsm = meta["!Sample_geo_accession"][0]
ex_n = collapse(mat[gsm], A6480)
ch = meta["!Sample_characteristics_ch2"]
tr = [r for r in ch if r[0].startswith("treatment:")][0]
pid = [r for r in ch if r[0].startswith("patient id:")][0]
info_n = pd.DataFrame({"gsm": gsm, "time": [x.split(": ", 1)[1] for x in tr],
                       "pid": [x.split(": ", 1)[1] for x in pid]}).set_index("gsm")

EX = {"poetic": ex_p, "edinburgh": ex_e, "neopalana": ex_n}
SC = {}
NGENES = {}
for k, e in EX.items():
    for name, gs in (("TNF", TNF), ("E2F", E2F)):
        SC[(k, name)], used = score(e, gs)
        NGENES[(k, name)] = len(used)
    for name, gs in (("IEG", [g for g in TNF if g in IEG]), ("IL6_IL1B", ["IL6", "IL1B"]),
                     ("TNF_other", [g for g in TNF if g not in IEG and g not in SAS])):
        SC[(k, name)], used = score(e, gs)
        NGENES[(k, name)] = len(used)

# ---- paired contrasts ----------------------------------------------------------------------------------------------
CONTRASTS = [
    ("poetic_none", "poetic", "pre", "post", lambda i: i[i.arm == "none"]),
    ("poetic_ai", "poetic", "pre", "post", lambda i: i[i.arm == "AI"]),
    ("edinburgh", "edinburgh", "CB", "EB", lambda i: i),
    ("neo_surgery", "neopalana", "C1D15", "Surgery", lambda i: i),
    ("neo_palbo", "neopalana", "C1D1", "C1D15", lambda i: i),
    ("neo_anastrozole", "neopalana", "Baseline", "C1D1", lambda i: i),
]
INFO = {"poetic": info_p, "edinburgh": info_e, "neopalana": info_n}
prow, crow, srow = [], [], []
for cname, study, a, b, sel in CONTRASTS:
    pre, post, pids = paired(sel(INFO[study]), a, b)
    for panel in ("TNF", "E2F", "IEG", "IL6_IL1B", "TNF_other"):
        s = SC[(study, panel)]
        d = s[post].values - s[pre].values
        for p_, v in zip(pids, d):
            prow.append(dict(contrast=cname, panel=panel, pid=p_, change=v))
        sd_pre = s[pre].values.std(ddof=1)
        crow.append(dict(contrast=cname, panel=panel, genes=NGENES[(study, panel)], pairs=len(d),
                         n_up=int((d > 0).sum()), mean_change=d.mean(), wilcoxon_p=wilcoxon(d).pvalue,
                         change_over_pre_sd=d.mean() / sd_pre))
pairs = pd.DataFrame(prow)
pairs.to_csv(OUT / "pairs.tsv", sep="\t", index=False, float_format="%.6g")
contrasts = pd.DataFrame(crow)

# bootstrap intervals for the standardized change (patients resampled)
rng = np.random.default_rng(SEED)
lo, hi = [], []
for _, r in contrasts.iterrows():
    study = [c[1] for c in CONTRASTS if c[0] == r.contrast][0]
    cdef = [c for c in CONTRASTS if c[0] == r.contrast][0]
    pre, post, _ = paired(cdef[4](INFO[study]), cdef[2], cdef[3])
    s = SC[(study, r.panel)]
    x0, x1 = s[pre].values, s[post].values
    bs = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(x0), len(x0))
        bs.append((x1[i] - x0[i]).mean() / x0[i].std(ddof=1))
    lo.append(np.percentile(bs, 2.5))
    hi.append(np.percentile(bs, 97.5))
contrasts["sd_lo"], contrasts["sd_hi"] = lo, hi
contrasts.to_csv(OUT / "contrasts.tsv", sep="\t", index=False, float_format="%.6g")

# ---- POETIC arm comparison -----------------------------------------------------------------------------------------
arow = []
for panel in ("TNF", "E2F"):
    a = pairs[(pairs.contrast == "poetic_ai") & (pairs.panel == panel)].change.values
    b = pairs[(pairs.contrast == "poetic_none") & (pairs.panel == panel)].change.values
    bs = [rng.choice(a, len(a)).mean() - rng.choice(b, len(b)).mean() for _ in range(N_BOOT)]
    arow.append(dict(panel=panel, n_ai=len(a), n_none=len(b), mean_ai=a.mean(), mean_none=b.mean(),
                     diff=a.mean() - b.mean(), boot_lo=np.percentile(bs, 2.5), boot_hi=np.percentile(bs, 97.5),
                     mwu_p=mannwhitneyu(a, b).pvalue))
pd.DataFrame(arow).to_csv(OUT / "poetic_arms.tsv", sep="\t", index=False, float_format="%.6g")

# ---- NeoPalAna per-sample scores (trajectories) --------------------------------------------------------------------
traj = info_n.copy()
for panel in ("TNF", "E2F"):
    traj[panel] = SC[("neopalana", panel)].reindex(traj.index).values
traj.reset_index().sort_values(["pid", "time", "gsm"]).to_csv(OUT / "neopalana_scores.tsv", sep="\t", index=False,
                                                             float_format="%.6g")

# ---- MCF7 model ----------------------------------------------------------------------------------------------------
hg = pd.read_csv(D / "ref/hgnc_complete_set_2026-12-04.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
e2s = dict(zip(hg.ensembl_gene_id, hg.symbol))
cpm, conds = {}, {}
for f in sorted((D / "geo/mcf7").glob("*.gz")):
    t = pd.read_csv(f, sep="\t", header=None, index_col=0)
    t = t[t.index.str.startswith("ENSG")]
    c = t[1]                                                    # unstranded counts
    c.index = c.index.str.split(".").str[0]
    s = c.groupby(c.index.map(lambda e: e2s.get(e))).sum()
    cpm[f.name] = np.log2(1 + 1e6 * s / c.sum())
    conds[f.name] = re.search(r"MCF7_HS_(.+?)_rep", f.name).group(1)
mc = pd.DataFrame(cpm)
cs = pd.Series(conds)
mm = mc.T.groupby(cs).mean().T
model = mm.sub(mm["Cycling"], axis=0)
mrow = []
for panel, gs in (("TNF", TNF), ("E2F", E2F)):
    sc_, used = score(mc, gs)
    m_ = sc_.groupby(cs).mean()
    for cond in ("day21.Palbo", "day18.PalboandFulv", "day14.Doxo"):
        mrow.append(dict(panel=panel, condition=cond, genes=len(used), change_vs_cycling=m_[cond] - m_["Cycling"],
                         n_rep=int((cs == cond).sum()), n_cycling=int((cs == "Cycling").sum())))
pd.DataFrame(mrow).to_csv(OUT / "mcf7.tsv", sep="\t", index=False, float_format="%.6g")


# ---- gene-level profiles and correlations --------------------------------------------------------------------------
def gene_change(cname):
    cdef = [c for c in CONTRASTS if c[0] == cname][0]
    pre, post, _ = paired(cdef[4](INFO[cdef[1]]), cdef[2], cdef[3])
    e = EX[cdef[1]]
    d = pd.DataFrame(e[post].values - e[pre].values, index=e.index)
    return d.mean(axis=1), set(d.index[d.notna().all(axis=1)])


neo, neo_complete = gene_change("neo_surgery")
pn, _ = gene_change("poetic_none")
pa, _ = gene_change("poetic_ai")
ed, _ = gene_change("edinburgh")
_, used_p = score(ex_p, TNF)
_, used_e = score(ex_e, TNF)
genes = [g for g in TNF if g in neo_complete and g in set(used_p) and g in set(used_e) and g in model.index]
gc = pd.DataFrame({"gene": genes, "neopalana_surgery": neo[genes].values, "poetic_untreated": pn[genes].values,
                   "poetic_ai": pa[genes].values, "edinburgh_untreated": ed[genes].values,
                   "mcf7_palbo_d21": model.loc[genes, "day21.Palbo"].values,
                   "mcf7_palbo_fulv_d18": model.loc[genes, "day18.PalboandFulv"].values,
                   "mcf7_doxo_d14": model.loc[genes, "day14.Doxo"].values,
                   "ieg": [g in IEG for g in genes], "secreted": [g in SAS for g in genes]})
gc.to_csv(OUT / "gene_changes.tsv", sep="\t", index=False, float_format="%.6g")

REFS = ["poetic_untreated", "edinburgh_untreated", "poetic_ai", "mcf7_palbo_d21", "mcf7_palbo_fulv_d18", "mcf7_doxo_d14"]
crows = []
for subset, keep in (("all", np.ones(len(gc), bool)), ("no_ieg_no_secreted", (~gc.ieg & ~gc.secreted).values),
                     ("ieg_only", gc.ieg.values)):
    sub = gc[keep]
    for ref in REFS:
        crows.append(dict(subset=subset, reference=ref, genes=len(sub),
                          rho=spearmanr(sub.neopalana_surgery, sub[ref]).statistic))
# bootstrap of rho(POETIC untreated) - rho(MCF7 day-21 palbociclib), NeoPalAna patients resampled
pre, post, _ = paired(info_n, "C1D15", "Surgery")
dpat = ex_n.loc[genes, post].values - ex_n.loc[genes, pre].values
bs = []
for _ in range(N_BOOT):
    i = rng.integers(0, dpat.shape[1], dpat.shape[1])
    ref = dpat[:, i].mean(axis=1)
    bs.append(spearmanr(ref, gc.poetic_untreated).statistic - spearmanr(ref, gc.mcf7_palbo_d21).statistic)
crows.append(dict(subset="all", reference="diff_poetic_untreated_minus_mcf7_d21_lo", genes=len(gc),
                  rho=np.percentile(bs, 2.5)))
crows.append(dict(subset="all", reference="diff_poetic_untreated_minus_mcf7_d21_hi", genes=len(gc),
                  rho=np.percentile(bs, 97.5)))
corr = pd.DataFrame(crows)
corr.to_csv(OUT / "correlations.tsv", sep="\t", index=False, float_format="%.6g")

print(contrasts.to_string(index=False))
print(pd.DataFrame(arow).to_string(index=False))
print(pd.DataFrame(mrow).to_string(index=False))
print(corr.to_string(index=False))
