"""Recompute the Figure 6C statistics of Saarela et al. 2025 (J Clin Invest 135:e183592) from the published source data.

Inputs (fetch_data.sh): the Figure 6 source-data workbook (sheet Fig6C: 5 controls and 5 CLN3 patients, five
glycerophosphodiesters, whole-cell lysate and LysoIP intensities), the article's JATS XML (quoted sentences), the
Crossref record and PMC bucket listing (corrections, versions), and the authors' Zenodo quantification workbook.

The sheet has no participant identifiers. The retinal-only patient (open circle in the published Figure 6C) is taken
as the case with the lowest LysoIP value; it is the fifth case row of every metabolite block.

Outputs in results/:
  values.tsv        every value, with its fold over the control mean
  folds.tsv         ratio of means, all five cases and the four classic cases, against the printed folds
  pvalues.tsv       pooled and Welch t tests, exact permutation P, two-stage BKY adjusted values at Q = 1% and 5%
  text_checks.tsv   the sentences of the article that the page quotes, found verbatim in the XML
  record_checks.tsv corrections and versions of the article, and the Zenodo copy of the values
"""
import hashlib
import itertools
import json
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "cln3-lysosome-folds"
OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)

SHA = {
    "src/jci-135-183592-s133.xlsx": "9e5fe70e6f6b4999eb5b90ca24d6c59feec92d54a1bcb59e1fcc88f004baa59c",
    "src/PMC11827837.1.pdf": "3d880c23ea638785ce5e7d3646bd47acd415a9e4b4386a0c9899eff392ba531c",
    "src/PMC11827837.1.xml": "95a5f986b7bb8ea7dddbb12d7c3daa8f120848a49c7690df6f3c7d4b0997d174",
}
for rel, h in SHA.items():
    got = hashlib.sha256((D / rel).read_bytes()).hexdigest()
    if got != h:
        raise SystemExit(f"{rel}: sha256 {got} differs from the version analysed ({h})")

METS = ["GPG", "GPI", "GPS", "GPE", "GPC"]          # order of the printed folds
STATED = {"GPG": 830, "GPI": 440, "GPS": 95, "GPE": 42, "GPC": 17}
PRINTED = {("GPG", "LysoIP"): 0.0193, ("GPI", "LysoIP"): 0.0201, ("GPS", "LysoIP"): 0.0035,
           ("GPE", "LysoIP"): 0.0034, ("GPC", "LysoIP"): 0.0020, ("GPS", "WCL"): 0.0451}


def read_sheet(path, sheet):
    """Return {(met, group): array of (WCL, LysoIP)} from a Fig6C-style sheet (5 controls then 5 cases per block)."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = list(wb[sheet].iter_rows(values_only=True))
    data, met, grp = {}, None, None
    for r in rows[2:52]:
        if r[0] is not None:
            grp = "ctrl" if str(r[0]).startswith("Healthy") else "case"
        if r[3] is not None:
            met = r[3]
        data.setdefault((met, grp), []).append((float(r[1]), float(r[2])))
    out = {k: np.array(v) for k, v in data.items()}
    for m in METS:
        assert out[(m, "ctrl")].shape == (5, 2) and out[(m, "case")].shape == (5, 2), m
    # identifiers: any text cell outside the group and metabolite labels
    labels = set()
    for r in rows:
        for v in r:
            if isinstance(v, str):
                labels.add(v.strip())
    return out, sorted(labels)


data, labels = read_sheet(D / "src/jci-135-183592-s133.xlsx", "Fig6C")
FRAC = {"WCL": 0, "LysoIP": 1}


def arr(m, g, f):
    return data[(m, g)][:, FRAC[f]]


# the retinal-only case: lowest LysoIP value among the cases, the same row in every block
low = {m: int(np.argmin(arr(m, "case", "LysoIP"))) for m in METS}
assert len(set(low.values())) == 1, low
LOW = low["GPG"]
# in the published figure the open circle is also the highest whole-cell GPS point
assert int(np.argmax(arr("GPS", "case", "WCL"))) == LOW

# ---- values -------------------------------------------------------------------------------------------------------
rows = []
for m in METS:
    for f in FRAC:
        cm = arr(m, "ctrl", f).mean()
        for g in ("ctrl", "case"):
            for i, v in enumerate(arr(m, g, f)):
                kind = "control" if g == "ctrl" else ("retinal_only" if i == LOW else "classic")
                rows.append(dict(metabolite=m, fraction=f, group=kind, row=i + 1, value=v, fold_vs_control_mean=v / cm))
pd.DataFrame(rows).to_csv(OUT / "values.tsv", sep="\t", index=False, float_format="%.12g")

# ---- folds --------------------------------------------------------------------------------------------------------
frows = []
for m in METS:
    for f in FRAC:
        c, x = arr(m, "ctrl", f), arr(m, "case", f)
        x4 = np.delete(x, LOW)
        r = dict(metabolite=m, fraction=f, stated=STATED[m] if f == "LysoIP" else np.nan,
                 fold_all5=x.mean() / c.mean(), fold_classic4=x4.mean() / c.mean(), fold_retinal=x[LOW] / c.mean(),
                 min_case_gt_max_ctrl=bool(x.min() > c.max()))
        r["relerr_all5"] = r["fold_all5"] / r["stated"] - 1
        r["relerr_classic4"] = r["fold_classic4"] / r["stated"] - 1
        r["all5_over_retinal"] = x.mean() / x[LOW]
        r["classic4_over_retinal"] = x4.mean() / x[LOW]
        frows.append(r)
folds = pd.DataFrame(frows)
folds.to_csv(OUT / "folds.tsv", sep="\t", index=False, float_format="%.12g")


# ---- P values -----------------------------------------------------------------------------------------------------
def perm_p(a, b):
    """Exact two-sided permutation P for the difference in means over all C(10, 5) relabelings."""
    pooled = np.concatenate([a, b])
    obs = abs(a.mean() - b.mean())
    hits = tot = 0
    for idx in itertools.combinations(range(len(pooled)), len(a)):
        mask = np.zeros(len(pooled), bool)
        mask[list(idx)] = True
        hits += abs(pooled[mask].mean() - pooled[~mask].mean()) >= obs - 1e-12
        tot += 1
    return hits / tot, hits, tot


def bh_reject(p, alpha):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    ok = [k + 1 for k in range(m) if p[o[k]] <= alpha * (k + 1) / m]
    rej = np.zeros(m, bool)
    if ok:
        rej[o[:max(ok)]] = True
    return rej


def bh_adjust(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for k in range(m - 1, -1, -1):
        prev = min(prev, p[o[k]] * m / (k + 1))
        q[o[k]] = prev
    return q


def bky(p, Q):
    """Two-stage step-up of Benjamini, Krieger and Yekutieli (2006). Returns (discoveries at Q, adjusted values).

    Stage 1 runs Benjamini-Hochberg at Q/(1+Q); with r1 rejections the number of true nulls is estimated as
    m0 = m - r1, and stage 2 runs Benjamini-Hochberg at Q/(1+Q) * m/m0. The adjusted value reported is the
    Benjamini-Hochberg adjusted P times (1+Q) * m0/m, with m0 from stage 1 at the chosen Q.
    """
    m = len(p)
    q1 = Q / (1 + Q)
    r1 = int(bh_reject(p, q1).sum())
    if r1 == m:
        # every hypothesis rejected at stage 1 (m0 = 0): by convention the adjusted values use m0 = 1
        return np.ones(m, bool), np.minimum(1, bh_adjust(p) * (1 + Q) / m)
    m0 = m - r1
    rej = bh_reject(p, q1 * m / m0) if r1 else np.zeros(m, bool)
    return rej, np.minimum(1, bh_adjust(p) * (1 + Q) * m0 / m)


prows = []
raw = {}
for m in METS:
    for f in FRAC:
        x, c = arr(m, "case", f), arr(m, "ctrl", f)
        pp, hits, tot = perm_p(x, c)
        raw[(m, f)] = dict(p_pooled=stats.ttest_ind(x, c).pvalue, p_welch=stats.ttest_ind(x, c, equal_var=False).pvalue,
                           p_perm=pp, perm_hits=hits, perm_total=tot)
for m in METS:                                          # family: each metabolite's WCL and LysoIP comparisons
    keys = [(m, "WCL"), (m, "LysoIP")]
    p = np.array([raw[k]["p_pooled"] for k in keys])
    res = {Q: bky(p, Q) for Q in (0.01, 0.05)}
    for i, k in enumerate(keys):
        r = dict(metabolite=m, fraction=k[1], **raw[k])
        for Q, tag in ((0.01, "q1"), (0.05, "q5")):
            r[f"adj_{tag}"] = res[Q][1][i]
            r[f"discovery_{tag}"] = bool(res[Q][0][i])
        r["printed"] = PRINTED.get(k, np.nan)
        for tag in ("q1", "q5"):
            r[f"match_{tag}"] = bool(k in PRINTED and abs(r[f"adj_{tag}"] - PRINTED[k]) <= 0.5e-4 + 1e-12)
        prows.append(r)
pv = pd.DataFrame(prows)
pv.to_csv(OUT / "pvalues.tsv", sep="\t", index=False, float_format="%.12g")

# which FDR level Q reproduces the printed values: scan Q and count printed values matched at printed precision
qrows = []
for Q in np.round(np.arange(0.001, 0.1001, 0.0005), 4):
    n_match, wcl = 0, np.nan
    for m in METS:
        keys = [(m, "WCL"), (m, "LysoIP")]
        adj = bky(np.array([raw[k]["p_pooled"] for k in keys]), Q)[1]
        for i, k in enumerate(keys):
            if k in PRINTED:
                n_match += abs(adj[i] - PRINTED[k]) <= 0.5e-4 + 1e-12
            if k == ("GPS", "WCL"):
                wcl = adj[i]
    qrows.append(dict(Q=Q, n_printed_matched=int(n_match), wcl_gps_adjusted=wcl))
qscan = pd.DataFrame(qrows)
qscan.to_csv(OUT / "q_scan.tsv", sep="\t", index=False, float_format="%.12g")

# other test families at Q = 1%: all ten comparisons together, or the five comparisons of each fraction
fam = {"pair (whole cell and lysosome of each metabolite)": [[(m, "WCL"), (m, "LysoIP")] for m in METS],
       "all ten comparisons": [[(m, f) for m in METS for f in FRAC]],
       "five comparisons per fraction": [[(m, f) for m in METS] for f in FRAC]}
famrows = []
for name, groups in fam.items():
    n_match = 0
    for keys in groups:
        adj = bky(np.array([raw[k]["p_pooled"] for k in keys]), 0.01)[1]
        n_match += sum(abs(adj[i] - PRINTED[k]) <= 0.5e-4 + 1e-12 for i, k in enumerate(keys) if k in PRINTED)
    famrows.append(dict(family=name, n_printed_matched_q1=int(n_match)))
pd.DataFrame(famrows).to_csv(OUT / "families.tsv", sep="\t", index=False)
print(pd.DataFrame(famrows).to_string(index=False))

# ---- the article's own sentences ----------------------------------------------------------------------------------
xml = (D / "src/PMC11827837.1.xml").read_text(encoding="utf-8")
text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml)).replace("&gt;", ">")
QUOTES = {
    "results_folds": "an average of 17-to-830–fold accumulation of all 5 annotated GPDs (GPG 830-fold, GPI 440-fold, "
                     "GPS 95-fold, GPE 42-fold, GPC 17-fold) in the lysosomes from patients with CLN3 who had the "
                     "classic 1 kb deletion compared with healthy controls",
    "results_wcl_gps": "At the whole-cell level, a significant increase was only observed for 1 GPD metabolite, "
                       "namely, GPS (8-fold)",
    "results_retinal_vs_control": "but still higher when compared with healthy controls (4-to-30–fold)",
    "discussion_lower": "at least 5-fold (between 4.8-to-43–fold) lower than in patients with CLN3 that are "
                        "homozygous for the common 1 kb deletion",
    "legend_n5_fdr": "Targeted analyses of GPDs in the LysoIPs and corresponding WCLs. Data presented as mean ± SD "
                     "( n = 5). Multiple unpaired t tests with 2-stage step-up method of Benjamini, Krieger, and "
                     "Yekutieli (1% FDR)",
    "methods_p005": "A P value less than 0.05 was considered significant.",
    "results_cohort": "Four of the patients carried a common 1 kb deletion mutation in the homozygous state",
    "results_onset_3rd": "adult onset (3rd decade) retinal-only disease",
    "methods_onset_5th": "adult onset (5th decade) retinal-only disease",
}
trows = [dict(key=k, found=q in text, quote=q) for k, q in QUOTES.items()]
pd.DataFrame(trows).to_csv(OUT / "text_checks.tsv", sep="\t", index=False)
missing = [r["key"] for r in trows if not r["found"]]
if missing:
    raise SystemExit(f"quoted sentences not found in the article XML: {missing}")

# ---- corrections, versions, and the Zenodo copy -------------------------------------------------------------------
cr = json.load(open(D / "meta/crossref_JCI183592.json"))["message"]
listing = (D / "meta/pmc_bucket_listing.xml").read_text()
versions = sorted(set(re.findall(r"<Key>(PMC11827837\.\d+)/", listing)))
zdata, zlabels = read_sheet(D / "zenodo/Quantifications_Saarela_et_al.xlsx", "Fig4C")
n_same = sum(int(np.sum(zdata[(m, g)] == data[(m, g)])) for m in METS for g in ("ctrl", "case"))
n_all = sum(data[(m, g)].size for m in METS for g in ("ctrl", "case"))
ID_LABELS = {"Healthy control", "Batten disease", "Healthy/Batten", "WCL", "LysoIP", "Metabolite", "Condition",
             "Intensity (a.u.)", *METS}
rec = [
    dict(check="crossref_update_to", value=json.dumps(cr.get("update-to", []))),
    dict(check="crossref_updated_by", value=json.dumps(cr.get("updated-by", []))),
    dict(check="crossref_license", value=cr["license"][0]["URL"]),
    dict(check="pmc_versions", value=";".join(versions)),
    dict(check="sheet_text_labels_other_than_groups", value=";".join(sorted(set(labels) - ID_LABELS))),
    dict(check="zenodo_fig4c_values_identical", value=f"{n_same}/{n_all}"),
    dict(check="zenodo_fig4c_text_labels_other_than_groups", value=";".join(sorted(set(zlabels) - ID_LABELS))),
]
pd.DataFrame(rec).to_csv(OUT / "record_checks.tsv", sep="\t", index=False)

print(folds[folds.fraction == "LysoIP"][["metabolite", "stated", "fold_all5", "fold_classic4", "relerr_all5",
                                          "relerr_classic4"]].to_string(index=False))
print(pv[["metabolite", "fraction", "p_pooled", "p_welch", "p_perm", "adj_q1", "adj_q5", "printed", "match_q1",
          "match_q5", "discovery_q1"]].to_string(index=False))
print(pd.DataFrame(rec).to_string(index=False))
