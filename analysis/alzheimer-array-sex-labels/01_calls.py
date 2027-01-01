"""Label-free sex calls for the 253 arrays of GSE48350, donor-level structure of the mismatches, an autosomal
expression fingerprint, and re-runs of two published sex-stratified analyses with deposited and corrected labels.
Inputs: DATA/geo/GSE48350_series_matrix.txt.gz, GPL570.annot.gz, GSE48350_series.txt.
Outputs (results/): input_sha256.tsv, geo_record.tsv, probes.tsv, array_calls.tsv, donors.tsv, summary.json,
fingerprint_pairs.tsv, fingerprint_flagged.tsv, fingerprint_cross_donor.tsv, cao_rerun.tsv, cao_null.tsv,
interaction.tsv, hc_limma.tsv, hc_loo.tsv."""
import gzip
import hashlib
import io
import json
import re

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma

from common import D, RES

G = D / "geo"
SM, ANNOT = G / "GSE48350_series_matrix.txt.gz", G / "GPL570.annot.gz"
pd.DataFrame([(p.name, hashlib.sha256(p.read_bytes()).hexdigest()) for p in [SM, ANNOT]],
             columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
rec = {}
for line in open(G / "GSE48350_series.txt"):
    for k in ["Series_submission_date", "Series_last_update_date"]:
        if line.startswith(f"!{k}"):
            rec[k] = line.split("=", 1)[1].strip()
pd.DataFrame([rec]).to_csv(RES / "geo_record.tsv", sep="\t", index=False)
S_ = {}

# ---------- series matrix ----------
meta, char, tab, intab = {}, [], [], False
with gzip.open(SM, "rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            intab = True
            continue
        if line.startswith("!series_matrix_table_end"):
            break
        if intab:
            tab.append(line)
            continue
        if line.startswith("!Sample_"):
            p = line.rstrip("\n").split("\t")
            v = [x.strip('"') for x in p[1:]]
            if p[0] == "!Sample_characteristics_ch1":
                char.append(v)
            else:
                meta.setdefault(p[0], v)
X = pd.read_csv(io.StringIO("".join(tab)), sep="\t", index_col=0)
gsm, title = meta["!Sample_geo_accession"], meta["!Sample_title"]
assert list(X.columns) == gsm
n = len(gsm)
cd = [dict() for _ in range(n)]
for row in char:
    for j, v in enumerate(row):
        if ":" in v:
            k, val = v.split(":", 1)
            cd[j][k.strip().lower()] = val.strip()
S = pd.DataFrame(cd)
S["gsm"], S["title"] = gsm, title
S["is_ad"] = S.title.str.contains("_AD_")
# control donor IDs keep their full form (indiv40 and indiv40-04 are different individuals in the sample records)
S["donor"] = ["AD" + t.split("_AD_")[1] if "_AD_" in t else "C" + re.search(r"indiv(\d+(?:-\d+)?)", t).group(1)
              for t in S.title]
S["sex_dep"] = S["gender"].str.lower().map({"female": "F", "male": "M"})
S["age"] = S["age (yrs)"].astype(float)
REG = [("hippocampus", "HC"), ("entorhinal", "EC"), ("postcentral", "PCG"), ("superiorfrontal", "SFG")]
S["region"] = [next(v for k, v in REG if t.lower().replace(" ", "").replace("-", "").startswith(k)) for t in S.title]
S_.update(n_arrays=n, n_probes=int(X.shape[0]), n_ad_arrays=int(S.is_ad.sum()), n_ctrl_arrays=int((~S.is_ad).sum()),
          n_ad_donors=int(S[S.is_ad].donor.nunique()), n_ctrl_donors=int(S[~S.is_ad].donor.nunique()),
          n_ad_arrays_dep_F=int((S.is_ad & (S.sex_dep == "F")).sum()), n_ad_arrays_dep_M=int((S.is_ad & (S.sex_dep == "M")).sum()))
V = X.to_numpy(dtype=np.float64)
L = np.log2(np.maximum(V, 0.01))

# ---------- annotation ----------
with gzip.open(ANNOT, "rt") as f:
    lines = [l for l in f if not l.startswith(("#", "!", "^"))]
A = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str).set_index("ID").reindex(X.index)
sym = A["Gene symbol"].fillna("").to_numpy()
chrom = A["Chromosome annotation"].fillna("").to_numpy()
xist = np.where(sym == "XIST")[0]
YG = ["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "USP9Y", "UTY", "ZFY", "NLGN4Y", "TXLNGY", "PRKY"]
ypr = np.where(np.isin(sym, YG))[0]


def twomeans(v):
    """Two-means split of a 1-D vector: threshold and separation (difference of means over pooled within-mode SD)."""
    v = np.asarray(v)
    thr = np.median(v)
    for _ in range(100):
        lo, hi = v[v <= thr], v[v > thr]
        if len(lo) == 0 or len(hi) == 0:
            break
        nt = (lo.mean() + hi.mean()) / 2
        if abs(nt - thr) < 1e-9:
            break
        thr = nt
    lo, hi = v[v <= thr], v[v > thr]
    return thr, (hi.mean() - lo.mean()) / np.sqrt((lo.var() + hi.var()) / 2 + 1e-12)


ysep = np.array([twomeans(L[i])[1] for i in ypr])
xsep = np.array([twomeans(L[i])[1] for i in xist])
ykeep, xkeep = ypr[ysep > 4], xist[xsep > 4]
pd.DataFrame([dict(probe=X.index[i], gene=sym[i], separation=s, kept=s > 4) for i, s in
              list(zip(ypr, ysep)) + list(zip(xist, xsep))]).to_csv(RES / "probes.tsv", sep="\t", index=False, float_format="%.4f")
z = lambda M: (M - M.mean(1, keepdims=True)) / M.std(1, keepdims=True)
Ys, Xs = z(L[ykeep]).mean(0), z(L[xkeep]).mean(0)
ty, sy = twomeans(Ys)
tx, sx = twomeans(Xs)
msd = lambda v, t: np.sqrt((v[v <= t].var() + v[v > t].var()) / 2)
my, mx = msd(Ys, ty), msd(Xs, tx)
Yh, Xh = Ys > ty, Xs > tx
call = np.where(Yh & ~Xh, "M", np.where(~Yh & Xh, "F", np.where(Yh & Xh, "XY+", "XY-")))
S["Ys"], S["Xs"], S["call"] = Ys, Xs, call
S["conf"] = (np.abs(Ys - ty) > 1.5 * my) & (np.abs(Xs - tx) > 1.5 * mx)
S["called"] = np.isin(call, ["M", "F"])
S["mismatch"] = S.called & (S.call != S.sex_dep)
S_.update(n_Y_probes=int(len(ykeep)), n_XIST_probes=int(len(xkeep)), Y_threshold=float(ty), X_threshold=float(tx),
          Y_separation=float(sy), X_separation=float(sx), n_called=int(S.called.sum()),
          n_called_confident=int((S.called & S.conf).sum()), n_xy_pos=int((S.call == "XY+").sum()),
          n_xy_neg=int((S.call == "XY-").sum()), n_mismatch=int(S.mismatch.sum()),
          n_mismatch_confident=int((S.mismatch & S.conf).sum()), n_mismatch_ad=int((S.mismatch & S.is_ad).sum()),
          n_mismatch_ctrl=int((S.mismatch & ~S.is_ad).sum()),
          n_mismatch_ad_depF=int((S.mismatch & S.is_ad & (S.sex_dep == "F")).sum()),
          n_mismatch_ad_depM=int((S.mismatch & S.is_ad & (S.sex_dep == "M")).sum()))
aff = sorted(d for d, g in S[S.is_ad].groupby("donor") if g.mismatch.any())
S_["n_ad_donors_affected"] = len(aff)
# donor-level errors: every called array of the donor opposite to its deposited sex (>= 2 called arrays)
dl, dl_strict = [], []
for d, g in S.groupby("donor"):
    cc = g[g.called]
    if len(cc) >= 2 and cc.mismatch.all():
        dl.append(d)
        if len(cc) == len(g):
            dl_strict.append(d)
S_.update(n_donor_level=len(dl), n_donor_level_all_arrays=len(dl_strict),
          donor_level_n_arrays=[int((S.donor == d).sum()) for d in dl],
          donor_level_n_called=[int((S.called & (S.donor == d)).sum()) for d in dl],
          donor_level_dep_sex=[S.loc[S.donor == d, "sex_dep"].iloc[0] for d in dl])
dla = S.donor.isin(dl) & S.called
typm = (S.call == "M") & ~S.mismatch
S_["Ys_median_donor_level_all_arrays"] = float(S[S.donor.isin(dl_strict)].Ys.median())
S_.update(Ys_median_donor_level=float(S[dla].Ys.median()), Ys_median_typical_male=float(S[typm].Ys.median()),
          Xs_median_donor_level=float(S[dla].Xs.median()), Xs_median_typical_male=float(S[typm].Xs.median()),
          Xs_median_typical_female=float(S[(S.call == "F") & ~S.mismatch].Xs.median()))
xyp = S[S.call == "XY+"]
S_["xy_pos_in_donor_level"] = int(xyp.donor.isin(dl).sum())
S_["xy_pos_Ys"] = [float(v) for v in xyp.Ys]

# ---------- autosomal fingerprint ----------
auto = np.array([(c != "") and ("Chromosome X" not in c) and ("Chromosome Y" not in c) for c in chrom])
expr = L.mean(1) > np.percentile(L.mean(1), 40)
cand = np.where(auto & expr)[0]
Lc = L.copy()
for r in S.region.unique():
    w = (S.region == r).to_numpy()
    Lc[:, w] -= Lc[:, w].mean(1, keepdims=True)
internal = [d for d, g in S.groupby("donor") if g[g.called].call.nunique() > 1]
clean = ~S.donor.isin(set(aff) | set(internal) | set(S[S.mismatch].donor)).to_numpy()
cnt = S[clean].groupby("donor").size()
w = clean & S.donor.isin(cnt[cnt >= 3].index).to_numpy()
Dm = pd.get_dummies(S.donor[w]).to_numpy(dtype=float)
Yv = Lc[cand][:, w]
means = Yv @ Dm / Dm.sum(0)
within = ((Yv - means @ Dm.T) ** 2).sum(1) / (w.sum() - Dm.shape[1])
icc = means.var(1, ddof=1) / (means.var(1, ddof=1) + within)
top = cand[np.argsort(-icc)[:100]]
F = Lc[top]
F = (F - F.mean(0)) / F.std(0)
R = F.T @ F / F.shape[0]
don = S.donor.to_numpy()
iu = np.triu_indices(n, 1)
sd = (don[:, None] == don[None, :])[iu]
cp = (clean[:, None] & clean[None, :])[iu]
fp = pd.DataFrame(dict(r=R[iu], same_donor=sd, clean_pair=cp))
fp = fp[fp.clean_pair].drop(columns="clean_pair")
fp.to_csv(RES / "fingerprint_pairs.tsv", sep="\t", index=False, float_format="%.5f")
S_.update(fp_n_clean_donors=int(Dm.shape[1]), fp_n_probes=int(len(top)),
          fp_same_median=float(fp[fp.same_donor].r.median()), fp_same_p025=float(fp[fp.same_donor].r.quantile(0.025)),
          fp_diff_median=float(fp[~fp.same_donor].r.median()), fp_diff_p999=float(fp[~fp.same_donor].r.quantile(0.999)),
          fp_diff_p975=float(fp[~fp.same_donor].r.quantile(0.975)))
fl = []
for d in dl:
    ii = np.where(don == d)[0]
    rr = [R[i, j] for a, i in enumerate(ii) for j in ii[a + 1:]]
    fl.append(dict(kind="donor_level", donor=d, is_ad=d.startswith("AD"), n_arrays=len(ii), r_median=float(np.median(rr)),
                   r_min=float(min(rr)), r_max=float(max(rr))))
for i in np.where(S.mismatch & ~S.donor.isin(dl))[0]:
    own = np.where((don == don[i]) & (np.arange(n) != i))[0]
    oth = np.where(don != don[i])[0]
    j = oth[np.argmax(R[i, oth])]
    fl.append(dict(kind="single_array", donor=don[i], is_ad=bool(S.is_ad[i]), gsm=S.gsm[i], region=S.region[i],
                   own_donor_max_r=float(R[i, own].max()) if len(own) else np.nan, best_other_donor=don[j],
                   best_other_r=float(R[i, j])))
fl = pd.DataFrame(fl)
# reciprocal best matches among mismatched control entorhinal arrays
ecm = np.where(S.mismatch & ~S.is_ad & (S.region == "EC"))[0]
best = {i: don[np.where(don != don[i])[0][np.argmax(R[i, don != don[i]])]] for i in ecm}
recip = [(i, k) for i in ecm for k in ecm if i < k and best[i] == don[k] and best[k] == don[i]]
S_["ctrl_ec_reciprocal_pairs"] = len(recip)
S_["ctrl_ec_reciprocal_gsm"] = sorted(S.gsm[i] for pr in recip for i in pr)
S_["ctrl_ec_reciprocal_r"] = [[float(R[i, don == don[k]].max()), float(R[k, don == don[i]].max())] for i, k in recip]
fl.to_csv(RES / "fingerprint_flagged.tsv", sep="\t", index=False, float_format="%.4f")
sa = fl[(fl.kind == "single_array")]
S_.update(n_single_ad=int(sa.is_ad.sum()), n_single_ctrl=int((~sa.is_ad).sum()),
          single_ad_own_r_max=float(sa[sa.is_ad].own_donor_max_r.max()),
          single_ctrl_own_r_max=float(sa[~sa.is_ad].own_donor_max_r.max()))

# every array: its best fingerprint match among its own donor's other arrays and among other donors' arrays
xd = []
for i in range(n):
    own = np.where((don == don[i]) & (np.arange(n) != i))[0]
    oth = np.where(don != don[i])[0]
    j = oth[np.argmax(R[i, oth])]
    xd.append(dict(gsm=S.gsm[i], donor=don[i], region=S.region[i], sex_dep=S.sex_dep[i], call=S.call[i],
                   own_r_min=float(R[i, own].min()) if len(own) else np.nan,
                   own_r_max=float(R[i, own].max()) if len(own) else np.nan, best_other_donor=don[j],
                   best_other_gsm=S.gsm[j], best_other_r=float(R[i, j])))
xd = pd.DataFrame(xd)
xd["other_beats_own"] = (xd.best_other_r > S_["fp_diff_p999"]) & ~(xd.best_other_r <= xd.own_r_max)
xd.to_csv(RES / "fingerprint_cross_donor.tsv", sep="\t", index=False, float_format="%.4f")
xg = xd.set_index("gsm")
# two exchanges beyond the sex calls. (1) The hippocampus arrays of AD23 and AD36, two Alzheimer's donors recorded with
# the same sex, age, and APOE genotype, each match the other donor's arrays and not their own.
SW_AD = {"GSM1176217": "AD36", "GSM1176218": "AD23"}
for g, other in SW_AD.items():
    assert xg.loc[g, "best_other_donor"] == other and xg.loc[g, "other_beats_own"], g
sw_don = sorted({xg.loc[g, "donor"] for g in SW_AD})
meta_sw = S[S.donor.isin(sw_don)].groupby("donor").first()
S_.update(swap_ad_donors=sw_don, swap_ad_regions=sorted({xg.loc[g, "region"] for g in SW_AD}),
          swap_ad_other_r=[float(xg.loc[g, "best_other_r"]) for g in SW_AD],
          swap_ad_own_r_min=float(min(xg.loc[g, "own_r_min"] for g in SW_AD)),
          swap_ad_own_r_max=float(max(xg.loc[g, "own_r_max"] for g in SW_AD)),
          swap_ad_sex=sorted(set(meta_sw.sex_dep)), swap_ad_age=sorted({int(v) for v in meta_sw.age}),
          swap_ad_apoe=sorted(set(meta_sw["apoe genotype"])), swap_ad_braak=[str(v) for v in meta_sw["braak stage"]],
          swap_ad_mmse=[int(v) for v in meta_sw["mmse"]])
# (2) GSM318840, the only array of control C63 (recorded male, reads female), matches the arrays of control C54
# (recorded female), whose own superior frontal gyrus array GSM300250 reads male and does not match C54's other arrays.
c63, c54 = "GSM318840", "GSM300250"
assert xg.loc[c63, "best_other_donor"] == "C54" and xg.loc[c63, "other_beats_own"]
assert S.set_index("gsm").loc[[c63, c54], "mismatch"].all()
i63 = int(np.where(S.gsm == c63)[0][0])
c54_other = np.where((don == "C54") & (S.gsm != c54).to_numpy())[0]
S_.update(swap_ctrl_c63_r_c54=[float(R[i63, k]) for k in c54_other], swap_ctrl_c54_own_r_max=float(xg.loc[c54, "own_r_max"]),
          swap_ctrl_regions=[xg.loc[c63, "region"], xg.loc[c54, "region"]],
          swap_ctrl_sex_dep=[xg.loc[c63, "sex_dep"], xg.loc[c54, "sex_dep"]],
          swap_ctrl_call=[xg.loc[c63, "call"], xg.loc[c54, "call"]])

# ---------- overlap with an earlier check of the control arrays ----------
# Yuan et al. 2012 (Aging Cell 11:894-901, doi:10.1111/j.1474-9726.2012.00859.x), Methods, "Dataset preprocessing":
# the ten GSE11882 control arrays excluded for atypical XIST and Y-chromosome-linked gene expression.
YUAN_XIST_Y = ["GSM300213", "GSM300250", "GSM318840", "GSM300288", "GSM300287", "GSM300326", "GSM300212", "GSM300255",
               "GSM300192", "GSM300300"]
assert len(set(YUAN_XIST_Y)) == 10 and set(YUAN_XIST_Y) <= set(S.gsm)
ctrl_mm = S[S.mismatch & ~S.is_ad].gsm
S_.update(yuan_n_excluded_xist_y=len(YUAN_XIST_Y), yuan_n_ctrl_mismatch_in_list=int(ctrl_mm.isin(YUAN_XIST_Y).sum()),
          yuan_n_ec_pair_in_list=int(sum(g in YUAN_XIST_Y for g in S_["ctrl_ec_reciprocal_gsm"])),
          yuan_n_c63_c54_in_list=int(sum(g in YUAN_XIST_Y for g in (c63, c54))))

# ---------- corrected labels ----------
S["sex_cor"] = S.sex_dep
S.loc[S.donor.isin(dl), "sex_cor"] = S.loc[S.donor.isin(dl), "call"].where(S.loc[S.donor.isin(dl), "called"],
                                                                           S.loc[S.donor.isin(dl), "sex_dep"])
# donor-level donors take the called sex; uncalled arrays and other mismatched arrays are dropped
S["drop"] = (S.mismatch & ~S.donor.isin(dl)) | ~S.called
S_.update(n_relabeled=int((S.donor.isin(dl) & S.called).sum()), n_dropped=int(S["drop"].sum()))


# ---------- Cao et al. 2019 design: superior frontal gyrus, ages 70-99, female vs male AD ----------
def count(f, m):
    lfc = L[:, f].mean(1) - L[:, m].mean(1)
    p = stats.ttest_ind(L[:, f], L[:, m], axis=1, equal_var=True).pvalue
    return int(((np.abs(lfc) > 0.5) & (p < 0.05)).sum())


sfg = ((S.region == "SFG") & S.age.between(70, 99)).to_numpy()
ad = S.is_ad.to_numpy()
cao = []
for lab in ["deposited", "corrected"]:
    wv = sfg & ad & (~S["drop"].to_numpy() if lab == "corrected" else True)
    sx = (S.sex_dep if lab == "deposited" else S.sex_cor).to_numpy()
    f, m = wv & (sx == "F"), wv & (sx == "M")
    cao.append(dict(labels=lab, n_F=int(f.sum()), n_M=int(m.sum()), n_probesets=count(f, m)))
cao = pd.DataFrame(cao)
cao.to_csv(RES / "cao_rerun.tsv", sep="\t", index=False)
design = sfg
S_["cao_design_n_arrays"] = int(design.sum())
S_["cao_design_n_affected"] = int((design & (S.mismatch | ~S.called)).sum())
S_["cao_design_n_affected_ad"] = int((design & ad & (S.mismatch | ~S.called)).sum())
S_["cao_design_n_affected_ctrl"] = int((design & ~ad & (S.mismatch | ~S.called)).sum())
# random-relabeling null with the same structure (k female arrays moved to male, k dropped, random arrays)
rng = np.random.default_rng(318)
fd = np.where(sfg & ad & (S.sex_dep == "F").to_numpy())[0]
md = np.where(sfg & ad & (S.sex_dep == "M").to_numpy())[0]
fcor = set(np.where(sfg & ad & ~S["drop"].to_numpy() & (S.sex_cor == "F").to_numpy())[0])
mcor = set(np.where(sfg & ad & ~S["drop"].to_numpy() & (S.sex_cor == "M").to_numpy())[0])
k_move = len(set(fd) & mcor)
k_drop = len(set(fd) - fcor - mcor)
k_dropM = len(set(md) - mcor)
null = []
for _ in range(1000):
    f = rng.permutation(fd)
    mv, rest = f[:k_move], f[k_move + k_drop:]
    mm = rng.permutation(md)[k_dropM:]
    fm, mm_ = np.zeros(n, bool), np.zeros(n, bool)
    fm[rest] = True
    mm_[np.concatenate([mm, mv])] = True
    null.append(count(fm, mm_))
pd.DataFrame(dict(draw=range(len(null)), n_probesets=null)).to_csv(RES / "cao_null.tsv", sep="\t", index=False)
S_.update(cao_null_k_move=k_move, cao_null_k_drop=k_drop, cao_null_k_dropM=k_dropM)


# SLC25A25-AS1 sex-by-disease interaction (two-way OLS, drop-one F test), SFG ages 70-99, AD and controls
def interaction_p(y, sexf, adf):
    Xf = np.column_stack([np.ones(len(y)), sexf, adf, sexf * adf])
    rss = lambda Xm: float(((y - Xm @ np.linalg.lstsq(Xm, y, rcond=None)[0]) ** 2).sum())
    rf, rr = rss(Xf), rss(Xf[:, :3])
    dff = len(y) - 4
    return float(stats.f.sf((rr - rf) / (rf / dff), 1, dff))


slc = np.where(sym == "SLC25A25-AS1")[0]
inter = []
for lab in ["deposited", "corrected"]:
    wv = sfg & (~S["drop"].to_numpy() if lab == "corrected" else True)
    sx = (S.sex_dep if lab == "deposited" else S.sex_cor).to_numpy()
    for i in slc:
        inter.append(dict(labels=lab, probe=X.index[i], n=int(wv.sum()),
                          p=interaction_p(L[i, wv], (sx[wv] == "F").astype(float), ad[wv].astype(float))))
pd.DataFrame(inter).to_csv(RES / "interaction.tsv", sep="\t", index=False, float_format="%.6g")


# ---------- 2024 hippocampus design: AD vs controls aged 60-99, by sex; limma-style moderated t ----------
def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if -dif / y < 1e-8:
            break
    return y


def fit_fdist(s2, df):
    e = np.log(s2) - digamma(df / 2) + np.log(df / 2)
    em = e.mean()
    ev = ((e - em) ** 2).sum() / (len(e) - 1) - polygamma(1, df / 2)
    if ev > 0:
        d0 = 2 * trigamma_inverse(ev)
        return d0, np.exp(em + digamma(d0 / 2) - np.log(d0 / 2))
    return np.inf, np.exp(em)


def limma_counts(groups, Y):
    labs = sorted(set(groups))
    Gm = np.array([[g == l for l in labs] for g in groups], float)
    coef = np.linalg.lstsq(Gm, Y.T, rcond=None)[0]
    dfr = len(groups) - len(labs)
    s2 = ((Y.T - Gm @ coef) ** 2).sum(0) / dfr
    d0, s02 = fit_fdist(s2, dfr)
    post = (d0 * s02 + dfr * s2) / (d0 + dfr) if np.isfinite(d0) else np.full_like(s2, s02)
    dft = dfr + d0 if np.isfinite(d0) else np.inf
    nn = Gm.sum(0)
    ix = {l: i for i, l in enumerate(labs)}
    def contrast(a, b):
        t = (coef[ix[a]] - coef[ix[b]]) / np.sqrt(post * (1 / nn[ix[a]] + 1 / nn[ix[b]]))
        return 2 * stats.t.sf(np.abs(t), dft)
    return contrast, {l: int(nn[ix[l]]) for l in labs}


hc = []
hcw = ((S.region == "HC") & (S.is_ad | S.age.between(60, 99))).to_numpy()
for lab in ["deposited", "corrected"]:
    wv = hcw & (~S["drop"].to_numpy() if lab == "corrected" else True)
    sx = (S.sex_dep if lab == "deposited" else S.sex_cor).to_numpy()[wv]
    grp = np.array([("AD" if a else "CT") + "-" + s for a, s in zip(ad[wv], sx)])
    contrast, nn = limma_counts(grp, L[:, wv])
    row = dict(labels=lab, n_AD_F=nn["AD-F"], n_AD_M=nn["AD-M"], n_CT_F=nn["CT-F"], n_CT_M=nn["CT-M"])
    for name, (a, b) in {"F_AD_vs_F_CT": ("AD-F", "CT-F"), "M_AD_vs_M_CT": ("AD-M", "CT-M")}.items():
        row[name] = int((contrast(a, b) < 0.05).sum())
    row["ratio_F_over_M"] = row["F_AD_vs_F_CT"] / row["M_AD_vs_M_CT"]
    hc.append(row)
pd.DataFrame(hc).to_csv(RES / "hc_limma.tsv", sep="\t", index=False, float_format="%.4f")
# leave-one-array-out: the same counts with each array of the design left out in turn
loo = []
for lab in ["deposited", "corrected"]:
    wv = hcw & (~S["drop"].to_numpy() if lab == "corrected" else True)
    sx_all = (S.sex_dep if lab == "deposited" else S.sex_cor).to_numpy()
    for k in np.where(wv)[0]:
        w2 = wv.copy()
        w2[k] = False
        grp = np.array([("AD" if a else "CT") + "-" + s for a, s in zip(ad[w2], sx_all[w2])])
        contrast, _ = limma_counts(grp, L[:, w2])
        nf, nm = int((contrast("AD-F", "CT-F") < 0.05).sum()), int((contrast("AD-M", "CT-M") < 0.05).sum())
        loo.append(dict(labels=lab, left_out=S.gsm[k], F_AD_vs_F_CT=nf, M_AD_vs_M_CT=nm, ratio_F_over_M=nf / nm))
loo = pd.DataFrame(loo)
loo.to_csv(RES / "hc_loo.tsv", sep="\t", index=False, float_format="%.4f")
for lab, g in loo.groupby("labels"):
    S_[f"hc_loo_{lab}_ratio_min"], S_[f"hc_loo_{lab}_ratio_max"] = float(g.ratio_F_over_M.min()), float(g.ratio_F_over_M.max())
fad = hcw & ad & (S.sex_dep == "F").to_numpy()
mad = hcw & ad & (S.sex_dep == "M").to_numpy()
S_.update(hc_dep_FAD=int(fad.sum()), hc_dep_FAD_called_M=int((fad & (S.call == "M").to_numpy()).sum()),
          hc_dep_MAD=int(mad.sum()), hc_dep_MAD_called_F=int((mad & (S.call == "F").to_numpy()).sum()))

# ---------- outputs ----------
S[["gsm", "title", "donor", "region", "is_ad", "age", "sex_dep", "Ys", "Xs", "call", "conf", "called", "mismatch",
   "sex_cor", "drop"]].sort_values("gsm").to_csv(RES / "array_calls.tsv", sep="\t", index=False, float_format="%.4f")
dons = []
for d, g in S.groupby("donor"):
    dons.append(dict(donor=d, is_ad=bool(g.is_ad.iloc[0]), sex_dep=g.sex_dep.iloc[0], n_arrays=len(g),
                     n_called=int(g.called.sum()), n_mismatch=int(g.mismatch.sum()), donor_level=d in dl,
                     regions=",".join(sorted(g.region)), mismatched_regions=",".join(sorted(g[g.mismatch].region))))
pd.DataFrame(dons).to_csv(RES / "donors.tsv", sep="\t", index=False)
for k, v in S_.items():
    if isinstance(v, (np.integer, np.floating)):
        S_[k] = v.item()
json.dump(S_, open(RES / "summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(S_, indent=1, sort_keys=True))
print(cao.to_string(), pd.DataFrame(inter).to_string(), pd.DataFrame(hc).to_string(), sep="\n")
print("null median", np.median(null), "p95", np.percentile(null, 95), "pct of corrected", (np.array(null) < cao.n_probesets[1]).mean())
