"""Cross-donor identity of BrainSpan matrix columns in five releases, value identity within the flagged pairs,
own-label agreement between the v10 and v3c gene releases, and marker genes of the late-fetal columns.
Inputs: DATA/releases/*.zip. Outputs: results/input_sha256.tsv, release_members.tsv, release_summary.tsv, pair_r.tsv, cross_hist.tsv,
late_best_partner.tsv, pair_identity.tsv, xrelease.tsv, markers.tsv, label_counts.tsv."""
import hashlib

import numpy as np
import pandas as pd

from common import D, LATE, PAIRS, RELEASES, RES, corr_cols, load

# input checksums
rows = []
for rel in RELEASES:
    h = hashlib.sha256()
    with open(D / "releases" / f"{rel}.zip", "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    rows.append((rel, h.hexdigest()))
pd.DataFrame(rows, columns=["release", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
# dates of the files inside each release zip
import zipfile
zr = []
for rel in RELEASES:
    with zipfile.ZipFile(D / "releases" / f"{rel}.zip") as z:
        for i in z.infolist():
            zr.append((rel, i.filename, i.file_size, "%04d-%02d-%02d" % i.date_time[:3]))
pd.DataFrame(zr, columns=["release", "member", "size", "date"]).to_csv(RES / "release_members.tsv", sep="\t", index=False)

BINS = np.round(np.arange(0.0, 1.0001, 0.0025), 4)
summ, prs, hist, best, ident = [], [], [], [], []
keep_for = {}
for rel in RELEASES:
    cm, rm, X = load(rel)
    print(rel, X.shape, flush=True)
    if rel == "array_genes":          # exon-array values are log2 intensities already; keep the upper half by mean
        keep = X.mean(1) >= np.median(X.mean(1))
        L = X[keep]
    else:                             # RNA-seq RPKM; expressed = mean RPKM >= 1
        keep = X.mean(1) >= 1
        L = np.log2(X[keep] + 1)
    R = corr_cols(L)
    donor = cm.donor_name.values
    key = cm.key.tolist()
    iu = np.triu_indices(len(cm), 1)
    same = donor[iu[0]] == donor[iu[1]]
    r = R[iu]
    cross = r[~same]
    pair_idx = set()
    for a, b in PAIRS:
        if a in key and b in key:
            i, j = sorted((key.index(a), key.index(b)))
            pair_idx.add((i, j))
            prs.append(dict(release=rel, late=a, partner=b, r=float(R[i, j])))
    is_pair = np.array([(i, j) in pair_idx for i, j in zip(iu[0], iu[1])])
    other = r[~same & ~is_pair]
    summ.append(dict(release=rel, n_features=int(keep.sum()), n_columns=len(cm), n_cross_pairs=int((~same).sum()),
                     n_cross_ge_0999=int((cross >= 0.999).sum()), n_cross_gt_0995=int((cross > 0.995).sum()),
                     cross_ge_0999_are_flagged=bool(set(np.where(~same & (r >= 0.999))[0]) <= set(np.where(is_pair)[0])),
                     n_other_cross=int(other.size), other_cross_max=float(other.max()),
                     other_cross_p999=float(np.percentile(other, 99.9)), same_donor_max=float(r[same].max())))
    h_other, _ = np.histogram(np.clip(other, 0, 1), BINS)
    h_pair, _ = np.histogram(np.clip(r[is_pair], 0, 1), BINS)
    for k in range(len(BINS) - 1):
        if h_other[k] or h_pair[k]:
            hist.append(dict(release=rel, lo=BINS[k], n_other=int(h_other[k]), n_flagged=int(h_pair[k])))
    for i in np.where(np.isin(donor, LATE))[0]:
        rr = R[i].copy()
        rr[donor == donor[i]] = -9
        j = int(np.argmax(rr))
        best.append(dict(release=rel, column=key[i], age=cm.age[i], best_cross_donor=key[j], best_age=cm.age[j], r=float(rr[j])))
    if rel != "array_genes":
        for a, b in PAIRS:
            if a in key and b in key:
                x, y = X[:, key.index(a)], X[:, key.index(b)]
                expr = (x + y) / 2 >= 1
                with np.errstate(divide="ignore", invalid="ignore"):   # y = 0 gives inf, counted as not within 1%
                    ratio = x[expr] / y[expr]
                ident.append(dict(release=rel, late=a, partner=b, n_expressed=int(expr.sum()),
                                  frac_exactly_equal=float((x[expr] == y[expr]).mean()),
                                  frac_within_1pct=float((np.abs(ratio - 1) <= 0.01).mean()),
                                  median_ratio=float(np.median(ratio)),
                                  max_abs_log2_diff=float(np.abs(np.log2((x[expr] + 1) / (y[expr] + 1))).max())))
    if rel == "v10_genes":
        cm.groupby("age", sort=False).size().rename("n").reset_index().to_csv(RES / "label_counts.tsv", sep="\t", index=False)
    del X, L, R

pd.DataFrame(summ).to_csv(RES / "release_summary.tsv", sep="\t", index=False, float_format="%.7f")
pd.DataFrame(prs).to_csv(RES / "pair_r.tsv", sep="\t", index=False, float_format="%.7f")
pd.DataFrame(hist).to_csv(RES / "cross_hist.tsv", sep="\t", index=False)
pd.DataFrame(best).to_csv(RES / "late_best_partner.tsv", sep="\t", index=False, float_format="%.7f")
pd.DataFrame(ident).to_csv(RES / "pair_identity.tsv", sep="\t", index=False, float_format="%.7f")
print(pd.DataFrame(summ).to_string(), flush=True)
print(pd.DataFrame(prs).to_string(), flush=True)

# own-label agreement between releases (v10 column vs the v3c column with the same donor and structure)
cm10, rm10, X10 = load("v10_genes")
cm3, rm3, X3 = load("v3c_genes")
g = sorted(set(rm10.ensembl_gene_id) & set(rm3.ensembl_gene_id))
i10 = pd.Series(range(len(rm10)), index=rm10.ensembl_gene_id).groupby(level=0).first()[g].values
i3 = pd.Series(range(len(rm3)), index=rm3.ensembl_gene_id).groupby(level=0).first()[g].values
keep = X10[i10].mean(1) >= 1
A, B = np.log2(X10[i10][keep] + 1), np.log2(X3[i3][keep] + 1)
R = corr_cols(np.concatenate([A, B], 1))
n = A.shape[1]
k10, k3 = cm10.key.tolist(), cm3.key.tolist()
xr = []
for i, k in enumerate(k10):
    if k not in k3:
        continue
    j = k3.index(k)
    rr = R[i, n:]
    b = int(np.argmax(rr))
    xr.append(dict(column=k, age=cm10.age[i], flagged=cm10.donor_name[i] in LATE, n_genes=int(keep.sum()),
                   r_own_v3c=float(rr[j]), best_v3c=k3[b], best_v3c_age=cm3.age[b], r_best_v3c=float(rr[b])))
xr = pd.DataFrame(xr)
xr["rank_low"] = xr.r_own_v3c.rank(method="first").astype(int)
xr.to_csv(RES / "xrelease.tsv", sep="\t", index=False, float_format="%.7f")
print(xr[xr.flagged].to_string(), flush=True)

# marker genes (log2(RPKM + 1); the exon array is log2 intensity); duplicated symbols resolved by highest mean
MARK = ["DCX", "SOX11", "MBP", "PLP1", "MOBP"]
cme, rme, Xe = load("array_genes")
out = []
for rel, (cm, rm, X, lg) in {"v10_genes": (cm10, rm10, X10, True), "v3c_genes": (cm3, rm3, X3, True),
                             "array_genes": (cme, rme, Xe, False)}.items():
    sym = rm.gene_symbol.astype(str).values
    for s in MARK:
        w = np.where(sym == s)[0]
        if len(w) == 0:
            continue
        gi = w[np.argmax(X[w].mean(1))]
        v = X[gi]
        for c in range(len(cm)):
            out.append(dict(release=rel, gene=s, column=cm.key[c], donor=cm.donor_name[c], age=cm.age[c],
                            structure=cm.structure_acronym[c], late=cm.donor_name[c] in LATE,
                            rpkm=float(v[c]) if lg else np.nan, log2=float(np.log2(v[c] + 1) if lg else v[c])))
pd.DataFrame(out).to_csv(RES / "markers.tsv", sep="\t", index=False, float_format="%.6f")
print("done", flush=True)
