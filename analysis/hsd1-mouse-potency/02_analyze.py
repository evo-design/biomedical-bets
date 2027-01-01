"""Step 2: within-paper human-versus-rodent potency panels in BindingDB and ChEMBL 37, with 11beta-HSD1 against other
targets. Reads the outputs of 01_extract.py; writes small tables to results/.

A panel is one target, endpoint, rodent species, and paper with at least 12 compounds measured in human and rodent
and at least 4 distinct values in each species. For each panel: Spearman rho between human and rodent values, the
scatter SD = standard deviation of log10(rodent / human) over its compounds, the human span (max / min), and the
best-case penalty = the best human value among the compounds tied for the best rodent value, over the best human
value in the panel.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

from common import CHEMBL_AGG, CHEMBL_HSD, HSD, MIN_DISTINCT, MIN_PAIRS, NARROW_LOG_SPAN, RES, SLIM

out = {}

# ---------------- BindingDB ----------------
x = pd.read_csv(SLIM, sep="\t", dtype=str, keep_default_na=False, quoting=3)
x = x[x.acc.map(x.groupby("acc").sp.nunique()).eq(1)]
L = []
for ep in ["Ki", "IC50", "Kd", "EC50"]:
    v = pd.to_numeric(x[ep].str.strip(), errors="coerce")
    ok = v.notna() & np.isfinite(v) & (v > 0)
    y = x.loc[ok, ["mon", "chembl", "tname", "rec", "acc", "sp", "pmid", "patent"]].copy()
    y["endpoint"] = ep
    y["nm"] = v[ok].values
    L.append(y)
L = pd.concat(L, ignore_index=True)
L["src"] = np.where(L.pmid.str.isdigit() & L.patent.eq(""), "paper", np.where(L.patent.ne(""), "patent", "other"))
L["doc"] = np.where(L.src.eq("paper"), "PMID:" + L.pmid, np.where(L.src.eq("patent"), "PAT:" + L.patent, ""))
L = L[L.doc.ne("")]
amb = L.groupby(["rec", "sp"]).acc.nunique()
L = L[L.set_index(["rec", "sp"]).index.map(amb).values == 1]
S = L[L.tname.eq(L.rec)]
S = S[S.groupby(["doc", "mon", "rec", "sp", "endpoint"]).nm.transform("size").eq(1)]
d = S[S.src.eq("paper")]
h = d[d.sp.eq("HUMAN")][["doc", "mon", "rec", "endpoint", "nm", "chembl"]].rename(columns={"nm": "human"})
a = d[d.sp.ne("HUMAN")][["doc", "mon", "rec", "endpoint", "sp", "nm"]].rename(columns={"nm": "animal"})
z = a.merge(h, on=["doc", "mon", "rec", "endpoint"])
rows = []
for key, q in z.groupby(["rec", "endpoint", "sp", "doc"]):
    if len(q) < MIN_PAIRS or min(q.human.nunique(), q.animal.nunique()) < MIN_DISTINCT:
        continue
    best = q[q.animal == q.animal.min()]
    rows.append(dict(rec=key[0], endpoint=key[1], sp=key[2], doc=key[3], n=len(q), rho=q.human.rank().corr(q.animal.rank()),
                     scatter_sd=float(np.log10(q.animal / q.human).std()), median_logratio=float(np.log10(q.animal / q.human).median()),
                     span_h=q.human.max() / q.human.min(), span_a=q.animal.max() / q.animal.min(),
                     penalty_best=best.human.min() / q.human.min()))
P = pd.DataFrame(rows).sort_values(["rec", "endpoint", "sp", "doc"]).reset_index(drop=True)
P["log_span_h"] = np.log10(P.span_h)
P["hsd_mouse_ic50"] = P.rec.eq(HSD) & P.sp.eq("MOUSE") & P.endpoint.eq("IC50")
P.round(6).to_csv(RES / "bindingdb_panels.tsv", sep="\t", index=False)
H = P[P.hsd_mouse_ic50]
O_all = P[~P.rec.eq(HSD)]                                   # panels of other targets (any species and endpoint)
O_mi = O_all[O_all.sp.eq("MOUSE") & O_all.endpoint.eq("IC50")]  # other targets, mouse IC50 (matched comparison)
O_nh = P[~P.hsd_mouse_ic50]                                 # every panel except the 11beta-HSD1 mouse IC50 panels
out.update(bdb_panels=len(P), bdb_hsd_panels=len(H), bdb_hsd_median_rho=H.rho.median(),
           bdb_hsd_rho_lt_010=int((H.rho < 0.10).sum()), bdb_hsd_median_penalty=H.penalty_best.median(),
           bdb_hsd_median_sd=H.scatter_sd.median(), bdb_hsd_sd_q25=H.scatter_sd.quantile(0.25), bdb_hsd_sd_q75=H.scatter_sd.quantile(0.75),
           bdb_mouse_ic50_other_panels=len(O_mi), bdb_mouse_ic50_other_targets=O_mi.rec.nunique(),
           bdb_mouse_ic50_other_median_sd=O_mi.scatter_sd.median(),
           bdb_mw_p_mouse_ic50=mannwhitneyu(H.scatter_sd, O_mi.scatter_sd, alternative="two-sided").pvalue,
           bdb_other_all_panels=len(O_all), bdb_other_all_median_sd=O_all.scatter_sd.median(),
           bdb_mw_p_all=mannwhitneyu(H.scatter_sd, O_all.scatter_sd, alternative="two-sided").pvalue,
           bdb_other_all_median_rho=O_all.rho.median(),
           bdb_other_all_rho_lt_010=int((O_all.rho < 0.10).sum()),
           bdb_rho_lt_010_fisher_p=fisher_exact([[int((H.rho < 0.10).sum()), int((H.rho >= 0.10).sum())],
                                                 [int((O_all.rho < 0.10).sum()), int((O_all.rho >= 0.10).sum())]]).pvalue,
           bdb_hsd_median_log_span=H.log_span_h.median())
# the same scatter comparisons with each other target counted once (its median series), since some targets contribute
# several series
tm_mi, tm_all = O_mi.groupby("rec").scatter_sd.median(), O_all.groupby("rec").scatter_sd.median()
out.update(bdb_mouse_ic50_target_median_sd=tm_mi.median(), bdb_other_all_targets=len(tm_all),
           bdb_other_all_target_median_sd=tm_all.median(),
           bdb_mw_p_mouse_ic50_targets=mannwhitneyu(H.scatter_sd, tm_mi, alternative="two-sided").pvalue,
           bdb_mw_p_all_targets=mannwhitneyu(H.scatter_sd, tm_all, alternative="two-sided").pvalue)
# narrow-range series: human span below 10^1.7
nH, nO = H[H.log_span_h < NARROW_LOG_SPAN], O_nh[O_nh.log_span_h < NARROW_LOG_SPAN]
wH = H[H.log_span_h >= NARROW_LOG_SPAN]
out.update(hsd_narrow=len(nH), hsd_narrow_discordant=int((nH.rho < 0.10).sum()), hsd_wide=len(wH),
           hsd_wide_discordant=int((wH.rho < 0.10).sum()), other_narrow=len(nO), other_narrow_discordant=int((nO.rho < 0.10).sum()),
           narrow_fisher_p=fisher_exact([[int((nH.rho < 0.10).sum()), int((nH.rho >= 0.10).sum())],
                                         [int((nO.rho < 0.10).sum()), int((nO.rho >= 0.10).sum())]]).pvalue)
# the same narrow-series test against the matched comparison (other targets, mouse IC50)
nOm = O_mi[O_mi.log_span_h < NARROW_LOG_SPAN]
out.update(other_narrow_mouse_ic50=len(nOm), other_narrow_mouse_ic50_discordant=int((nOm.rho < 0.10).sum()),
           narrow_fisher_p_mouse_ic50=fisher_exact([[int((nH.rho < 0.10).sum()), int((nH.rho >= 0.10).sum())],
                                                    [int((nOm.rho < 0.10).sum()), int((nOm.rho >= 0.10).sum())]]).pvalue)
P["span_over_sd"] = P.log_span_h / P.scatter_sd
out["spearman_rho_vs_span_over_sd"] = spearmanr(P.rho, P.span_over_sd).correlation
disc = H[H.rho < 0.10].sort_values("rho")
disc.round(6).to_csv(RES / "hsd_discordant_panels.tsv", sep="\t", index=False)

# example panel: compounds of the most discordant 11beta-HSD1 series
ex_doc = disc.doc.iloc[0]
ex = z[(z.rec == HSD) & (z.sp == "MOUSE") & (z.endpoint == "IC50") & (z.doc == ex_doc)].sort_values(["animal", "human", "mon"])
ex.to_csv(RES / "example_panel.tsv", sep="\t", index=False)
out.update(example_doc=ex_doc, example_n=len(ex), example_rho=disc.rho.iloc[0], example_penalty=disc.penalty_best.iloc[0],
           example_mouse_best=ex.animal.min(), example_mouse_best_human=sorted(ex[ex.animal == ex.animal.min()].human.tolist()),
           example_human_best=ex.human.min(), example_human_best_mouse=sorted(ex[ex.human == ex.human.min()].animal.tolist()),
           example_span_h=disc.span_h.iloc[0], example_span_m=disc.span_a.iloc[0])

# ---------------- ChEMBL 37 re-analysis (human vs mouse IC50) ----------------
g = pd.read_csv(CHEMBL_AGG, sep="\t")
b = g[(g.standard_type == "IC50") & g.tax_id.isin([9606, 10090])]
w = b.pivot_table(index=["doc_id", "sym", "parent"], columns="tax_id", values="v", aggfunc="first").dropna().reset_index()
w.columns = ["doc_id", "sym", "parent", "h", "m"]
rows = []
for (doc, sym), q in w.groupby(["doc_id", "sym"]):
    if len(q) < MIN_PAIRS or min(q.h.nunique(), q.m.nunique()) < MIN_DISTINCT:
        continue
    rows.append(dict(doc_id=doc, sym=sym, n=len(q), rho=q.h.rank().corr(q.m.rank()), scatter_sd=np.log10(q.m / q.h).std(ddof=1),
                     log_span_h=np.log10(q.h.max() / q.h.min())))
C = pd.DataFrame(rows).sort_values(["sym", "doc_id"]).reset_index(drop=True)
CH, CO = C[C.sym == "HSD11B1"], C[C.sym != "HSD11B1"]
per = (C.groupby("sym").agg(panels=("scatter_sd", "size"), median_sd=("scatter_sd", "median"), median_rho=("rho", "median"))
       .reset_index())
per4 = per[per.panels >= 4].sort_values(["median_sd", "sym"], ascending=[False, True]).reset_index(drop=True)
per4.round(6).to_csv(RES / "chembl_targets_ge4_panels.tsv", sep="\t", index=False)
out.update(chembl_panels=len(C), chembl_targets=C.sym.nunique(), chembl_hsd_panels=len(CH), chembl_hsd_median_sd=CH.scatter_sd.median(),
           chembl_other_panels=len(CO), chembl_other_median_sd=CO.scatter_sd.median(),
           chembl_mw_p=mannwhitneyu(CH.scatter_sd, CO.scatter_sd, alternative="two-sided").pvalue,
           chembl_hsd_median_rho=CH.rho.median(), chembl_targets_ge4=len(per4),
           chembl_hsd_rank_ge4=int(per4.index[per4.sym == "HSD11B1"][0]) + 1)
# narrow-series test in ChEMBL (human IC50 span below 10^1.7)
nCH, nCO = CH[CH.log_span_h < NARROW_LOG_SPAN], CO[CO.log_span_h < NARROW_LOG_SPAN]
out.update(chembl_hsd_narrow=len(nCH), chembl_hsd_narrow_discordant=int((nCH.rho < 0.10).sum()),
           chembl_other_narrow=len(nCO), chembl_other_narrow_discordant=int((nCO.rho < 0.10).sum()),
           chembl_narrow_fisher_p=fisher_exact([[int((nCH.rho < 0.10).sum()), int((nCH.rho >= 0.10).sum())],
                                                [int((nCO.rho < 0.10).sum()), int((nCO.rho >= 0.10).sum())]]).pvalue)

# rows on human and mouse 11beta-HSD1 (assays, documents)
F = pd.read_csv(CHEMBL_HSD, sep="\t", low_memory=False)
docpm = F.drop_duplicates("doc_id").set_index("doc_id").pubmed_id
bdb_pm = set(H.doc.str.replace("PMID:", "", regex=False).astype(float))
CH = CH.assign(pmid=CH.doc_id.map(docpm))
CH = CH.assign(in_bindingdb=CH.pmid.isin(bdb_pm))
non = CH[~CH.in_bindingdb]
out.update(chembl_hsd_shared_with_bdb=int(CH.in_bindingdb.sum()), chembl_hsd_nonoverlap=len(non),
           chembl_hsd_nonoverlap_median_sd=non.scatter_sd.median(),
           chembl_nonoverlap_mw_p=mannwhitneyu(non.scatter_sd, CO.scatter_sd, alternative="two-sided").pvalue)
C.assign(pmid=C.doc_id.map(docpm)).round(6).to_csv(RES / "chembl_mouse_ic50_panels.tsv", sep="\t", index=False)

# within-human cross-assay scatter for 11beta-HSD1 (two largest human assays in a document)
xx = F[F.code.isin(["hHSD1", "mHSD1"]) & (F.standard_type == "IC50") & (F.standard_relation == "=") & (F.standard_units == "nM")
       & (F.standard_value > 0) & F.data_validity_comment.isna() & (F.potential_duplicate.fillna(0) == 0)].copy()
xx["parent"] = xx.parent_molregno.fillna(xx.molregno).astype("int64")
rows = []
for doc, q in xx[xx.code == "hHSD1"].groupby("doc_id"):
    k = q.groupby("assay_id").parent.nunique().reset_index(name="k").sort_values(["k", "assay_id"], ascending=[False, True])
    if len(k) < 2:
        continue
    a1, a2 = k.assay_id.iloc[0], k.assay_id.iloc[1]
    v1 = q[q.assay_id == a1].groupby("parent").standard_value.median()
    v2 = q[q.assay_id == a2].groupby("parent").standard_value.median()
    j = pd.concat([v1, v2], axis=1, join="inner")
    j.columns = ["a", "b"]
    if len(j) < MIN_PAIRS or min(j.a.nunique(), j.b.nunique()) < MIN_DISTINCT:
        continue
    rows.append(dict(doc_id=doc, n=len(j), rho=j.a.rank().corr(j.b.rank()), scatter_sd=np.log10(j.a / j.b).std(ddof=1)))
N = pd.DataFrame(rows).sort_values("doc_id").reset_index(drop=True)
N.round(6).to_csv(RES / "chembl_hsd_human_crossassay.tsv", sep="\t", index=False)
out.update(crossassay_panels=len(N), crossassay_median_sd=N.scatter_sd.median(), crossassay_median_rho=N.rho.median(),
           crossassay_mw_p=mannwhitneyu(CH.scatter_sd, N.scatter_sd, alternative="two-sided").pvalue)
# papers contributing to both the mouse-human and the human-human sets, and the test without them
both = set(CH.doc_id) & set(N.doc_id)
out.update(crossassay_shared_docs=len(both),
           crossassay_mw_p_disjoint=mannwhitneyu(CH[~CH.doc_id.isin(both)].scatter_sd, N[~N.doc_id.isin(both)].scatter_sd,
                                                 alternative="two-sided").pvalue)

# assay descriptions of the discordant series (for the assay-match check)
rows = []
for doc in disc.doc:
    pm = float(doc.replace("PMID:", ""))
    q = F[(F.pubmed_id == pm) & (F.standard_type == "IC50")]
    for (aid, code), gq in q.groupby(["assay_chembl", "code"]):
        rows.append(dict(doc=doc, code=code, assay=aid, n=gq.molregno.nunique(), description=str(gq.assay_description.iloc[0])))
pd.DataFrame(rows).to_csv(RES / "discordant_assays.tsv", sep="\t", index=False)

def plain(v):
    if isinstance(v, list):
        return [plain(t) for t in v]
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        return float(v)
    return v


json.dump({k: plain(v) for k, v in out.items()}, open(RES / "summary.json", "w"), indent=1, sort_keys=True)
for k, v in out.items():
    print(k, v, flush=True)
