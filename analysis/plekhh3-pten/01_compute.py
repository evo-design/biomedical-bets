#!/usr/bin/env python3
"""Step 01: every computation behind the PLEKHH3 bet. Writes results/*.tsv and results/numbers_01.json.

1. DepMap 24Q4 Chronos co-essentiality of PLEKHH3: plain Pearson r and GLS-whitened r with every gene, z within the
   row, ranks; reciprocal ranks in the PLEKHA1 and PTEN rows; named PI3K-pathway genes.
2. The same in DepMap 26Q1.
3. Robustness in DepMap 24Q4: genes within 1 Mb of PLEKHH3 (shared-locus artefact), dropping the 5% of lines with
   the strongest PTEN knockout effect, PTEN-altered against PTEN-intact lines, expression, and sgRNA mapping.
4. Sanger Project Score (an independent screen of partly overlapping lines).
5. K562 genome-wide Perturb-seq: transcriptional-profile similarity of the PLEKHH3 knockdown.
6. HAP1 quantitative genetic-interaction (qGI) profiles across 222 query genes (one BioGRID ORCS record each).
"""
import json
import zipfile

import h5py
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, pearsonr

from common import (DEP, DL, FOCAL, ORCS, PARTNERS, RES, complete_matrix, gls_whiten, pairwise_corr,
                    read_depmap_matrix, row_table, unit_rows, z_in_every_row, zrow_from_r)

RES.mkdir(exist_ok=True)
out = {}
NAMED = ["PLEKHA1", "PTEN", "TSC1", "TSC2", "NF2", "NPRL2", "PDCD10", "PTPN13", "INPPL1", "PIK3CD", "FOXO1",
         "SHC1", "PIK3CA", "AKT1", "EGFR", "NHERF1"]


def record(prefix, t, names):
    for g in names:
        r = t[t.gene == g]
        if len(r) != 1:
            raise KeyError(f"{prefix}: {g} not in row")
        r = r.iloc[0]
        out[f"{prefix}_{g}_r"] = float(r.r)
        out[f"{prefix}_{g}_z"] = float(r.z)
        out[f"{prefix}_{g}_rank"] = int(r["rank"])


# ---------------------------------------------------------------- 1. DepMap 24Q4
ge = read_depmap_matrix(DEP / "CRISPRGeneEffect.csv")
ge = ge.sort_index()
print("DepMap 24Q4 gene effect", ge.shape, flush=True)
out["dm24_n_lines"] = int(ge.shape[0])
out["dm24_n_genes_all"] = int(ge.shape[1])
genes, M = complete_matrix(ge)
out["dm24_n_genes"] = int(len(genes))
out["dm24_n_partners"] = int(len(genes) - 1)
A_raw = unit_rows(M)
W = gls_whiten(M)
A_gls = unit_rows(W)
t_raw = row_table(A_raw, genes, FOCAL)
t_gls = row_table(A_gls, genes, FOCAL)
record("dm24_raw", t_raw, NAMED)
record("dm24_gls", t_gls, NAMED)
row = t_gls.rename(columns={"r": "gls_r", "z": "gls_z", "rank": "gls_rank"}).merge(
    t_raw.rename(columns={"r": "raw_r", "z": "raw_z", "rank": "raw_rank"}), on="gene")
row = row.sort_values("gls_rank").reset_index(drop=True)
row.to_csv(RES / "depmap24_plekhh3_row.tsv", sep="\t", index=False, float_format="%.6g")
out["dm24_raw_top10"] = t_raw.gene.head(10).tolist()
out["dm24_gls_top10"] = t_gls.gene.head(10).tolist()
out["dm24_raw_third_r"] = float(t_raw.r.iloc[2])
out["dm24_raw_third_gene"] = t_raw.gene.iloc[2]
out["dm24_gls_third_z"] = float(t_gls.z.iloc[2])
out["dm24_gls_third_gene"] = t_gls.gene.iloc[2]
# reciprocal: where does PLEKHH3 rank in the PLEKHA1 and PTEN rows?
for p in PARTNERS:
    for lab, A in (("raw", A_raw), ("gls", A_gls)):
        t = row_table(A, genes, p)
        r = t[t.gene == FOCAL].iloc[0]
        out[f"dm24_{lab}_in_{p}_row_PLEKHH3_rank"] = int(r["rank"])
        out[f"dm24_{lab}_in_{p}_row_PLEKHH3_r"] = float(r.r)
        out[f"dm24_{lab}_in_{p}_row_PLEKHH3_z"] = float(r.z)
        out[f"dm24_{lab}_in_{p}_row_top3"] = t.gene.head(3).tolist()
        q = [x for x in PARTNERS if x != p][0]
        rq = t[t.gene == q].iloc[0]
        out[f"dm24_{lab}_in_{p}_row_{q}_rank"] = int(rq["rank"])
        out[f"dm24_{lab}_in_{p}_row_{q}_z"] = float(rq.z)
        out[f"dm24_{lab}_in_{p}_row_{q}_r"] = float(rq.r)
        out[f"dm24_{lab}_in_{p}_row_top1_r"] = float(t.r.iloc[0])
# raw Pearson with p-values on the original (non-imputed) values
for p in PARTNERS:
    ok = ge[FOCAL].notna() & ge[p].notna()
    r0, p0 = pearsonr(ge.loc[ok, FOCAL], ge.loc[ok, p])
    out[f"dm24_pearson_{p}_r"] = float(r0)
    out[f"dm24_pearson_{p}_n"] = int(ok.sum())

# ---------------------------------------------------------------- 2. DepMap 26Q1
ge26 = read_depmap_matrix(DL / "depmap_26q1" / "CRISPRGeneEffect_26Q1.csv").sort_index()
print("DepMap 26Q1 gene effect", ge26.shape, flush=True)
out["dm26_n_lines"] = int(ge26.shape[0])
out["dm26_n_new_lines"] = int(len(set(ge26.index) - set(ge.index)))
g26, M26 = complete_matrix(ge26)
out["dm26_n_genes"] = int(len(g26))
t26_raw = row_table(unit_rows(M26), g26, FOCAL)
t26_gls = row_table(unit_rows(gls_whiten(M26)), g26, FOCAL)
record("dm26_raw", t26_raw, PARTNERS)
record("dm26_gls", t26_gls, PARTNERS)
del M26

# ---------------------------------------------------------------- 3. robustness in DepMap 24Q4
# 3a. genes near PLEKHH3 (CRISPR cutting or a shared locus could give neighbors the same profile)
gm = pd.read_csv(DL / "depmap_24q4" / "AvanaGuideMap.csv")
gm = gm[gm.Gene.notna() & gm.GenomeAlignment.notna()].copy()
gm["sym"] = gm.Gene.str.replace(r" \(.*\)$", "", regex=True)
gm["chr"] = gm.GenomeAlignment.str.split("_").str[0]
gm["pos"] = pd.to_numeric(gm.GenomeAlignment.str.split("_").str[1], errors="coerce")
fg = gm[gm.sym == FOCAL]
out["guides_n"] = int(len(fg))
out["guides_n_unique"] = int((fg.nAlignments == 1).sum())
out["guides_n_used"] = int(fg.UsedByChronos.astype(bool).sum())
shared = gm[gm.sgRNA.isin(fg.sgRNA) & (gm.sym != FOCAL)]
out["guides_shared_with_other_genes"] = int(len(shared))
loc = gm.groupby("sym").agg(chr=("chr", "first"), pos=("pos", "median"))
c0, p0 = loc.loc[FOCAL, "chr"], loc.loc[FOCAL, "pos"]
near = loc[(loc.chr == c0) & ((loc.pos - p0).abs() <= 1_000_000) & (loc.index != FOCAL)].copy()
gidx = {g: i for i, g in enumerate(genes)}
zrows = {p: z_in_every_row(A_gls, gidx[p]) for p in PARTNERS}
nb = []
for s, rr in near.sort_values("pos").iterrows():
    if s not in gidx:
        continue
    nb.append({"gene": s, "dist_kb": round(float((rr.pos - p0) / 1000), 1),
               "gls_z_PTEN": float(zrows["PTEN"][gidx[s]]), "gls_z_PLEKHA1": float(zrows["PLEKHA1"][gidx[s]])})
nb = pd.DataFrame(nb)
nb.to_csv(RES / "neighbours.tsv", sep="\t", index=False, float_format="%.6g")
out["nb_n_genes"] = int(len(nb))
for p in PARTNERS:
    j = nb[f"gls_z_{p}"].idxmax()
    out[f"nb_max_z_{p}"] = float(nb.loc[j, f"gls_z_{p}"])
    out[f"nb_max_z_{p}_gene"] = nb.loc[j, "gene"]
    out[f"nb_focal_z_{p}"] = float(zrows[p][gidx[FOCAL]])
    bg = np.delete(zrows[p], [gidx[FOCAL]] + [gidx[s] for s in nb.gene])
    out[f"bg_z_{p}_p99"] = float(np.percentile(bg, 99))
    out["bg_n_genes"] = int(len(bg))
pd.DataFrame({"gene": genes, "gls_z_PTEN_in_row": zrows["PTEN"], "gls_z_PLEKHA1_in_row": zrows["PLEKHA1"]}) \
    .drop(index=[gidx["PTEN"], gidx["PLEKHA1"]]).sort_values("gene") \
    .to_csv(RES / "z_of_partner_in_every_row.tsv", sep="\t", index=False, float_format="%.5g")
del zrows

# 3b. lines: gene effects, PTEN status, lineage
mut = read_depmap_matrix(DL / "depmap_24q4" / "OmicsSomaticMutationsMatrixDamaging.csv")
hdr = pd.read_csv(DEP / "OmicsCNGene.csv", nrows=0).columns
cncol = [c for c in hdr if str(c).split(" ")[0] == "PTEN"]
if len(cncol) != 1:
    raise KeyError(f"PTEN copy-number column not unique: {cncol}")
cn = read_depmap_matrix(DEP / "OmicsCNGene.csv", usecols=[hdr[0], cncol[0]])
model = pd.read_csv(DEP / "Model.csv", usecols=["ModelID", "OncotreeLineage"]).set_index("ModelID")
L = ge.index
dam = mut["PTEN"].reindex(L)
cnv = cn["PTEN"].reindex(L)
# PTEN-altered: a damaging mutation or deep deletion (relative copy number below 0.3 of the line's ploidy)
lost = (dam.fillna(0) > 0) | (cnv < 0.3)
known = dam.notna() | cnv.notna()
if not known.all():
    raise ValueError(f"{(~known).sum()} lines lack both PTEN mutation and copy-number calls")
lines = pd.DataFrame({"PLEKHH3": ge[FOCAL], "PLEKHA1": ge["PLEKHA1"], "PTEN": ge["PTEN"],
                      "pten_damaging": dam.fillna(0).values > 0, "pten_rel_cn": cnv.values, "pten_altered": lost.values,
                      "lineage": model.OncotreeLineage.reindex(L).values}, index=L)
lines.to_csv(RES / "lines.tsv", sep="\t", float_format="%.6g")
out["pten_altered_n"] = int(lost.sum())
out["pten_altered_damaging_n"] = int((dam.fillna(0) > 0).sum())
out["pten_altered_deletion_n"] = int((cnv < 0.3).sum())
out["pten_intact_n"] = int((~lost).sum())
for g in [FOCAL, "PLEKHA1", "PTEN"]:
    a, b = ge.loc[~lost, g].dropna(), ge.loc[lost, g].dropna()
    out[f"status_{g}_intact_mean"] = float(a.mean())
    out[f"status_{g}_altered_mean"] = float(b.mean())
    out[f"status_{g}_intact_median"] = float(a.median())
    out[f"status_{g}_altered_median"] = float(b.median())
    out[f"status_{g}_mwu_p_two_sided"] = float(mannwhitneyu(a, b).pvalue)
    out[f"status_{g}_mwu_p_greater"] = float(mannwhitneyu(a, b, alternative="greater").pvalue)
for sub, mask in (("intact", ~lost), ("altered", lost)):
    d = ge.loc[mask, [FOCAL, "PTEN", "PLEKHA1"]].dropna()
    out[f"within_{sub}_r_PLEKHH3_PTEN"] = float(pearsonr(d[FOCAL], d.PTEN)[0])
    out[f"within_{sub}_r_PLEKHH3_PLEKHA1"] = float(pearsonr(d[FOCAL], d.PLEKHA1)[0])
# 3c. drop the 5% of lines with the most positive PTEN effect
cut = ge["PTEN"].quantile(0.95)
keep = ge["PTEN"] < cut
out["drop5_n_lines"] = int(keep.sum())
for p in PARTNERS:
    out[f"drop5_r_{p}"] = float(pearsonr(ge.loc[keep, FOCAL], ge.loc[keep, p])[0])
# 3d. where PTEN knockout speeds growth most
top20 = ge["PTEN"].sort_values(ascending=False).index[:20]
out["top20pten_mean_PLEKHH3"] = float(ge.loc[top20, FOCAL].mean())
out["top20pten_mean_PLEKHA1"] = float(ge.loc[top20, "PLEKHA1"].mean())
out["all_mean_PLEKHH3"] = float(ge[FOCAL].mean())
out["all_mean_PLEKHA1"] = float(ge["PLEKHA1"].mean())
out["all_mean_PTEN"] = float(ge["PTEN"].mean())
out["frac_lines_PLEKHH3_gt0"] = float((ge[FOCAL] > 0).mean())
# 3e. expression of PLEKHH3 in screened lines
hdr = pd.read_csv(DEP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns
ecol = [c for c in hdr if str(c).split(" ")[0] == FOCAL]
ex = read_depmap_matrix(DEP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[hdr[0], ecol[0]])
e = ex[FOCAL].reindex(L).dropna()
out["expr_n_lines"] = int(len(e))
out["expr_frac_ge1"] = float((e >= 1).mean())
out["expr_median"] = float(e.median())
del A_raw, A_gls, W, M

# ---------------------------------------------------------------- 4. Sanger Project Score
with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as z:
    with z.open("EssentialityMatrices/01_corrected_logFCs.tsv") as fh:
        ps = pd.read_csv(fh, sep="\t", index_col=0)
ps = ps.apply(pd.to_numeric, errors="coerce")
ps = ps[ps.isna().mean(axis=1) <= 0.5].sort_index()
out["ps_n_lines"] = int(ps.shape[1])
r = pairwise_corr(ps.values.astype(float), ps.loc[FOCAL].values.astype(float))
t_ps = zrow_from_r(r, ps.index.values, FOCAL)
t_ps.to_csv(RES / "projectscore_plekhh3_row.tsv", sep="\t", index=False, float_format="%.6g")
out["ps_n_partners"] = int(len(t_ps))
record("ps", t_ps, PARTNERS)
out["ps_top5"] = t_ps.gene.head(5).tolist()

# ---------------------------------------------------------------- 5. K562 genome-wide Perturb-seq
with h5py.File(DL / "gwps" / "K562_gwps_normalized_bulk_01.h5ad", "r") as f5:
    gt = np.array([x.decode() if isinstance(x, bytes) else x for x in f5["obs/gene_transcript"][:]])
    ep = f5["obs/energy_test_p_value"][:]
    fe = f5["obs/fold_expr"][:]
    X = f5["X"][:]
sym = np.array([t.split("_")[1] if t.count("_") >= 2 else t for t in gt])
fin = np.isfinite(X).all(axis=0)
X = X[:, fin].astype(np.float64)
out["k562_n_perturbations"] = int(len(gt))
out["k562_n_measured_genes"] = int(fin.sum())
for g in [FOCAL] + PARTNERS:
    i = np.where(sym == g)[0]
    if len(i) != 1:
        raise ValueError(f"K562: expected one perturbation of {g}, found {len(i)}")
    out[f"k562_{g}_energy_p"] = float(ep[i[0]])
    out[f"k562_{g}_fold_expr"] = float(fe[i[0]])
df = pd.DataFrame({"sym": sym, "ep": ep, "i": np.arange(len(sym))})
df = df[(df.ep < 0.05) & ~df.sym.str.contains("non-targeting")]
df = df.sort_values(["ep", "i"]).drop_duplicates("sym").sort_values("sym")
Xs = unit_rows(X[df.i.values])
names = df.sym.values.astype(object)
out["k562_n_rows"] = int(len(names))
out["k562_n_partners"] = int(len(names) - 1)
t_k = row_table(Xs, names, FOCAL)
t_k.to_csv(RES / "k562_plekhh3_row.tsv", sep="\t", index=False, float_format="%.6g")
record("k562", t_k, ["PTEN", "SHC1", "SHOC2", "MAPK1", "INPPL1", "PIK3CA"])
out["k562_top6"] = t_k.gene.head(6).tolist()
out["k562_second_z"] = float(t_k.z.iloc[1])
for q in ["PTEN"]:
    tq = row_table(Xs, names, q)
    r = tq[tq.gene == FOCAL].iloc[0]
    out[f"k562_in_{q}_row_PLEKHH3_rank"] = int(r["rank"])
    out[f"k562_in_{q}_row_PLEKHH3_z"] = float(r.z)
    out[f"k562_in_{q}_row_top5"] = tq.gene.head(5).tolist()
    tq.to_csv(RES / f"k562_{q.lower()}_row.tsv", sep="\t", index=False, float_format="%.6g")
del X, Xs

# ---------------------------------------------------------------- 6. HAP1 qGI (Billmann et al. 2026 via BioGRID ORCS)
idx = pd.read_csv(ORCS / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t", dtype=str)
idx = idx.rename(columns={"#SCREEN_ID": "SCREEN_ID"})
bil = idx[(idx.SOURCE_ID == "42049019") & idx["SCORE.1_TYPE"].str.contains("qGI", na=False)].copy()
out["qgi_n_screens"] = int(len(bil))
frames = []
for sid in sorted(bil.SCREEN_ID, key=int):
    d = pd.read_csv(ORCS / f"BIOGRID-ORCS-SCREEN_{sid}-2.0.19.screen.tab.txt", sep="\t", dtype=str,
                    usecols=["#SCREEN_ID", "IDENTIFIER_ID", "IDENTIFIER_TYPE", "OFFICIAL_SYMBOL", "SCORE.1"])
    frames.append(d)
B = pd.concat(frames, ignore_index=True).rename(columns={"#SCREEN_ID": "SCREEN_ID"})
B["qgi"] = pd.to_numeric(B["SCORE.1"], errors="coerce")
# a few library entries carry identifiers that are not Entrez gene IDs (for example "703U"); they are left out
nonentrez = ~B.IDENTIFIER_ID.str.fullmatch(r"\d+")
out["qgi_rows_non_entrez"] = int(nonentrez.sum())
print(f"qGI: {nonentrez.sum()} of {len(B)} rows without an Entrez identifier left out:",
      sorted(B.loc[nonentrez, "IDENTIFIER_ID"].unique())[:10], flush=True)
B = B[~nonentrez].copy()
B["entrez"] = B.IDENTIFIER_ID.astype(int)
QG = B.pivot_table(index="entrez", columns="SCREEN_ID", values="qgi", aggfunc="mean")
e2s = B.drop_duplicates("entrez").set_index("entrez").OFFICIAL_SYMBOL
QG.index = [e2s[i] for i in QG.index]
QG = QG[~QG.index.duplicated()].sort_index()
out["qgi_n_genes"] = int(QG.shape[0])
r = pairwise_corr(QG.values.astype(float), QG.loc[FOCAL].values.astype(float))
t_q = zrow_from_r(r, QG.index.values, FOCAL)
t_q.to_csv(RES / "qgi_plekhh3_row.tsv", sep="\t", index=False, float_format="%.6g")
out["qgi_n_partners"] = int(len(t_q))
record("qgi", t_q, PARTNERS + ["PIK3CD", "FOXO1"])
out["qgi_top5"] = t_q.gene.head(5).tolist()
# pair score: mean z of the two partners against 10,000 random pairs from the same row (seed fixed)
rng = np.random.default_rng(231)
zv = t_q.z.values
obs = t_q.set_index("gene").loc[PARTNERS, "z"].mean()
draws = np.array([zv[rng.choice(len(zv), 2, replace=False)].mean() for _ in range(10000)])
out["qgi_pair_Zp"] = float((obs - draws.mean()) / draws.std())

(RES / "numbers_01.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(out, indent=1, sort_keys=True))
print("DONE", flush=True)
