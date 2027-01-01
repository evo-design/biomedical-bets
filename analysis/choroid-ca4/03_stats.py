"""Ratios, bootstrap intervals and study-level comparisons from the pseudo-bulk tables of steps 01 and 02.

Each donor counts once in every comparison. Choriocapillaris = Census label "fenestrated endothelial cell" in the
chorioretinal region (one pseudo-bulk per donor); neighboring vessels = artery, arteriole and venule endothelium of the
same tissue summed per donor; the pooled brain reference has one pseudo-bulk per donor (01_census_pb.py). Ratios are
ratios of medians over donor pseudo-bulks with 0.01 CP10K added to both medians; 95% intervals come from 2,000
bootstrap resamples of donors on each side (seed 0 for every comparison), or of brain study groups (collections linked
by a shared donor) and then donors within them (two-stage). CDH5-normalized values are per-pseudo-bulk
(CA4 + 0.01) / (CDH5 + 0.01). The pan-endothelial factor of a pseudo-bulk is the median over 16 endothelial genes of
its CP10K divided by the pooled brain-reference median of that gene (genes with a reference median below 0.1 CP10K
dropped); CA4 is divided by that factor.

GEO data: samples are summed per donor (the two punches of a 2019 donor; the two libraries of Walchli patients 9 and
10), and the four 2022 donors whose libraries recur in the 2019 data are left out of the 2022 comparisons, so the two
choroid datasets have no donor in common.

Outputs (results/): census_ratios.tsv, census_by_collection.tsv, census_by_dataset.tsv, capillary_beds.tsv,
cowan_replication.tsv, independent_donors.tsv, independent_ratios.tsv, independent_classes.tsv.
"""
import numpy as np
import pandas as pd

from common import COWAN, MIN_CELLS, MONAVAR, NBOOT, PANEC, PC, RES

SUSP = ["nucleus", "cell"]


def boot(a, b, pc=PC, seed=0):
    a, b = np.asarray(a, float), np.asarray(b, float)
    rng = np.random.default_rng(seed)
    r = [(np.median(rng.choice(a, len(a))) + pc) / (np.median(rng.choice(b, len(b))) + pc) for _ in range(NBOOT)]
    return (np.median(a) + pc) / (np.median(b) + pc), np.percentile(r, 2.5), np.percentile(r, 97.5)


def med_ci(v, seed=0):
    v = np.asarray(v, float)
    rng = np.random.default_rng(seed)
    b = [np.median(rng.choice(v, len(v))) for _ in range(NBOOT)]
    return np.median(v), np.percentile(b, 2.5), np.percentile(b, 97.5)


eye = pd.read_csv(RES / "eye_pb.tsv", sep="\t")
eye_ad = pd.read_csv(RES / "eye_pb_adult.tsv", sep="\t")
eye_nb = pd.read_csv(RES / "eye_neighbours_pb.tsv", sep="\t")
brain = pd.read_csv(RES / "brain_pb_donor.tsv", sep="\t")          # pooled reference, one pseudo-bulk per donor
brain_cl = pd.read_csv(RES / "brain_pb_coll.tsv", sep="\t")        # collection x donor
brain_ds = pd.read_csv(RES / "brain_pb.tsv", sep="\t")             # dataset x donor
ct = pd.read_csv(RES / "class_pb.tsv", sep="\t")


def chorio(e, s):
    return e[(e.tissue == "chorioretinal region") & (e.cell_type == "fenestrated endothelial cell") & (e.suspension_type == s)]


def neighbours(s):
    return eye_nb[(eye_nb.tissue == "chorioretinal region") & (eye_nb.suspension_type == s)]


def panec(ref):
    rm = ref[PANEC].median()
    keep = [x for x in PANEC if rm[x] >= 0.1]
    return rm[keep], keep


def ca4_pan(d, rm, keep):
    sf = (d[keep] / rm[keep]).median(axis=1)
    if (sf <= 0).any():
        print(f"WARNING: {int((sf <= 0).sum())} pseudo-bulks with a pan-endothelial factor of 0 left out")
    return (d.CA4 / sf.where(sf > 0)).dropna()


def cdh5n(d):
    return (d.CA4 + PC) / (d.CDH5 + PC)


rows = []


def add(comp, s, scale, num, den, gene="CA4", pc=PC):
    r, lo, hi = boot(num, den, pc=pc)
    rows.append(dict(comparison=comp, suspension=s, gene=gene, scale=scale, n_num=len(num), n_den=len(den),
                     num_median=np.median(num), den_median=np.median(den), ratio=r, lo=lo, hi=hi))


for s in SUSP:
    cc, nb, br = chorio(eye, s), neighbours(s), brain[brain.suspension_type == s]
    for gname in ["CA4", "PLVAP", "CDH5", "PECAM1"]:
        add("choriocapillaris / neighbouring chorioretinal EC", s, "raw", cc[gname], nb[gname], gene=gname)
    add("choriocapillaris / pooled adult brain EC", s, "raw", cc.CA4, br.CA4)
    add("choriocapillaris / pooled adult brain EC", s, "CDH5", cdh5n(cc), cdh5n(br), pc=0)
    rm, keep = panec(br)
    add("choriocapillaris / pooled adult brain EC", s, "pan-EC", ca4_pan(cc, rm, keep), ca4_pan(br, rm, keep), pc=0)
    rows[-1]["n_panec_genes"] = len(keep)
    for gname in ["CDH5", "PECAM1"]:
        add("choriocapillaris / pooled adult brain EC", s, "raw", cc[gname], br[gname], gene=gname)
    cca = chorio(eye_ad, s)
    add("adult choriocapillaris / pooled adult brain EC", s, "raw", cca.CA4, br.CA4)

# two-stage bootstrap over brain study groups (nuclei), then donors within them; choriocapillaris donors resampled too
s = "nucleus"
cc, br = chorio(eye, s), brain[brain.suspension_type == s]
rm, keep = panec(br)
br = br.assign(pan=ca4_pan(br, rm, keep))
cc = cc.assign(pan=ca4_pan(cc, rm, keep))
ccp = cc.pan.dropna().to_numpy()
groups = [(g.CA4.to_numpy(), g.pan.to_numpy()) for _, g in br.groupby("study_group")]
rng = np.random.default_rng(0)
braw, bpan = [], []
for _ in range(NBOOT):
    pick = rng.integers(0, len(groups), len(groups))
    idx = [rng.integers(0, len(groups[i][0]), len(groups[i][0])) for i in pick]
    raw = np.concatenate([groups[i][0][j] for i, j in zip(pick, idx)])
    pan = np.concatenate([groups[i][1][j] for i, j in zip(pick, idx)])
    k = rng.integers(0, len(cc), len(cc))
    braw.append((np.median(cc.CA4.to_numpy()[k]) + PC) / (np.median(raw) + PC))
    bpan.append(np.nanmedian(cc.pan.to_numpy()[k]) / np.nanmedian(pan))
for scale, v, pt in (("raw", braw, (cc.CA4.median() + PC) / (br.CA4.median() + PC)),
                     ("pan-EC", bpan, np.median(ccp) / br.pan.median())):
    rows.append(dict(comparison="choriocapillaris / pooled adult brain EC, two-stage study-group bootstrap",
                     suspension=s, gene="CA4", scale=scale, n_num=len(cc), n_den=len(br), num_median=np.nan,
                     den_median=np.nan, ratio=pt, lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5),
                     n_groups=len(groups)))

def n_datasets(d):
    if "dataset_ids" in d:
        return len({x for v in d.dataset_ids for x in v.split(" ; ")})
    return d.dataset_id.nunique()


# by brain collection (collection x donor pseudo-bulks) and by brain dataset (dataset x donor), nuclei and cells; the
# pan-endothelial factor uses the pooled donor reference of the same suspension type
coll_rows, ds_rows = [], []
for s in SUSP:
    cc = chorio(eye, s)
    rm, keep = panec(brain[brain.suspension_type == s])
    npool = int((brain.suspension_type == s).sum())
    bcl, bds = brain_cl[brain_cl.suspension_type == s].copy(), brain_ds[brain_ds.suspension_type == s].copy()
    for t in (bcl, bds):
        t["pan"] = ca4_pan(t, rm, keep)
        t["cdh5n"] = cdh5n(t)
    ccp, ccn = ca4_pan(cc, rm, keep), cdh5n(cc)
    for coll, b in bcl.groupby("collection"):
        r = dict(suspension=s, collection=coll, n_pb=len(b), n_datasets=n_datasets(b),
                 share=len(b) / npool, brain_ca4=b.CA4.median(), brain_pan=b.pan.median())
        if len(b) >= 3:
            r["raw"], r["raw_lo"], r["raw_hi"] = boot(cc.CA4, b.CA4)
            r["pan"], r["pan_lo"], r["pan_hi"] = boot(ccp, b.pan.dropna(), pc=0)
            r["cdh5"], r["cdh5_lo"], r["cdh5_hi"] = boot(ccn, b.cdh5n, pc=0)
        coll_rows.append(r)
    for d, b in bds.groupby("dataset_id"):
        ds_rows.append(dict(suspension=s, dataset_id=d, collection=b.collection.iloc[0], n_pb=len(b), ca4=b.CA4.median(),
                            pan=b.pan.median(), cdh5=b.cdh5n.median(), cc_ca4=cc.CA4.median(),
                            cc_pan=ccp.median(), cc_cdh5=ccn.median()))
pd.DataFrame(coll_rows).sort_values(["suspension", "brain_ca4"], ascending=[False, False]).to_csv(
    RES / "census_by_collection.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(ds_rows).sort_values(["suspension", "ca4"], ascending=[False, False]).to_csv(
    RES / "census_by_dataset.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(rows).to_csv(RES / "census_ratios.tsv", sep="\t", index=False, float_format="%.6g")

# capillary beds (context): CA4 by endothelial class, adult donors, one pseudo-bulk per donor and class
def by_class(name):
    return lambda s: ct[(ct.ec_class == name) & (ct.suspension_type == s)]


CLASSES = [("Brain EC, all labels", lambda s: brain[brain.suspension_type == s])] + \
    [(k, by_class(k)) for k in ("Brain capillary EC", "Skeletal muscle capillary EC", "Heart capillary EC",
                                "Lung capillary EC", "Arterial EC, all organs", "Venous EC, all organs")] + \
    [("Choriocapillaris", lambda s: chorio(eye, s))]
bed = []
for s in SUSP:
    ref = brain[brain.suspension_type == s]
    rm, keep = panec(ref)
    bp, bn = ca4_pan(ref, rm, keep), cdh5n(ref)
    for lab, sel in CLASSES:
        d = sel(s)
        r = dict(suspension=s, ec_class=lab, n_pb=len(d), n_datasets=n_datasets(d))
        if len(d) >= 3:
            r["median"], r["lo"], r["hi"] = med_ci(d.CA4)
            r["ratio_raw"] = (np.median(d.CA4) + PC) / (np.median(ref.CA4) + PC)
            r["ratio_cdh5"] = cdh5n(d).median() / bn.median()
            r["ratio_pan"] = ca4_pan(d, rm, keep).median() / bp.median()
        bed.append(r)
pd.DataFrame(bed).to_csv(RES / "capillary_beds.tsv", sep="\t", index=False, float_format="%.6g")

# replication test in Cowan et al. 2020 (Census; threshold COWAN_MIN_RATIO, applied in 04_numbers.py), and the
# Monavarfeshani et al. 2023 posterior segment
cw = eye[eye.dataset_id == COWAN]
rpe, ret = cw[cw.tissue == "pigment epithelium of eye"], cw[cw.tissue == "retina"]
brc = brain[brain.suspension_type == "cell"]
crow = []
for comp, den in (("RPE-choroid EC / retinal EC", ret), ("RPE-choroid EC / adult brain EC (cells)", brc)):
    crow.append(dict(comparison=comp, n_num=len(rpe), n_den=len(den), num_ca4=rpe.CA4.median(), den_ca4=den.CA4.median(),
                     raw=(rpe.CA4.median() + PC) / (den.CA4.median() + PC), cdh5=cdh5n(rpe).median() / cdh5n(den).median()))
for _, r in rpe.merge(ret, on="donor_id", suffixes=("_rpe", "_ret")).iterrows():
    crow.append(dict(comparison=f"per donor {r.donor_id}: RPE-choroid EC / retinal EC", n_num=r.n_cells_rpe,
                     n_den=r.n_cells_ret, num_ca4=r.CA4_rpe, den_ca4=r.CA4_ret, raw=(r.CA4_rpe + PC) / (r.CA4_ret + PC)))
mv = eye[(eye.dataset_id == MONAVAR) & (eye.tissue == "pigmented layer of retina")]
crow.append(dict(comparison="Monavarfeshani 2023 pigmented-layer EC (nuclei)", n_num=len(mv), num_ca4=mv.CA4.median(),
                 num_min=mv.CA4.min(), num_max=mv.CA4.max()))
pd.DataFrame(crow).to_csv(RES / "cowan_replication.tsv", sep="\t", index=False, float_format="%.6g")

# GEO choroid data vs Walchli adult brain EC, per donor
ind = pd.read_csv(RES / "independent_samples.tsv", sep="\t", dtype={"donor": str})
lib = pd.read_csv(RES / "voigt_shared_libraries.tsv", sep="\t")
dup22 = set(lib[lib.same_library].best_2022)
print("2022 donors whose libraries recur in the 2019 data (left out of the 2022 comparisons):", sorted(dup22))
ind = ind[~((ind.dataset == "Voigt2022") & ind["sample"].isin(dup22))]
CNT = ["n_cells", "total_counts", "CA4_counts", "CDH5_counts", "PLVAP_counts"]
D = ind.groupby(["dataset", "donor", "call", "cls"], as_index=False).agg(
    n_samples=("sample", "nunique"), samples=("sample", lambda v: " ; ".join(sorted(v))),
    status=("status", lambda v: next((x for x in v if x != "not given"), "not given")), **{c: (c, "sum") for c in CNT})
for gname in ("CA4", "CDH5", "PLVAP"):
    D[gname] = D[gname + "_counts"] / D.total_counts * 1e4
D["CA4_CDH5"] = D.CA4_counts / D.CDH5_counts.replace(0, np.nan)
D.to_csv(RES / "independent_donors.tsv", sep="\t", index=False, float_format="%.6g")
P = D[D.n_cells >= MIN_CELLS]
cls_rows = []
for (dset, call, cls), g in P.groupby(["dataset", "call", "cls"]):
    cls_rows.append(dict(dataset=dset, call=call, cls=cls, n_pb=len(g), n_cells=int(g.n_cells.sum()), CA4=g.CA4.median(),
                         CDH5=g.CDH5.median(), PLVAP=g.PLVAP.median(), CA4_CDH5=g.CA4_CDH5.median()))
pd.DataFrame(cls_rows).to_csv(RES / "independent_classes.tsv", sep="\t", index=False, float_format="%.6g")
irows = []
for call in ["A", "B"]:
    for bref in ["EC_all", "EC_capillary_type"]:
        b = P[(P.dataset == "Walchli2024_adult_brain") & (P.call == call) & (P.cls == bref)]
        for dset, sub in (("Voigt2019", None), ("Voigt2022", None), ("Voigt2022 controls", "control")):
            base = P[(P.dataset == dset.split()[0]) & (P.call == call)]
            if sub:
                base = base[base.status == sub]
            for cls in ["EC_all", "EC_capillary_type", "EC_artery_or_vein"]:
                c = base[base.cls == cls]
                if len(c) < 3:
                    continue
                r, lo, hi = boot(c.CA4, b.CA4)
                r2, lo2, hi2 = boot(c.CA4_CDH5.dropna(), b.CA4_CDH5.dropna(), pc=0)
                irows.append(dict(eye=dset, call=call, eye_class=cls, brain_ref=bref, n_eye=len(c), n_brain=len(b),
                                  eye_ca4=c.CA4.median(), brain_ca4=b.CA4.median(), raw=r, raw_lo=lo, raw_hi=hi,
                                  cdh5=r2, cdh5_lo=lo2, cdh5_hi=hi2))
# within-eye capillary-type / artery-or-vein, per donor
for call in ["A", "B"]:
    for dset in ["Voigt2019", "Voigt2022"]:
        base = P[(P.dataset == dset) & (P.call == call)]
        cap = base[base.cls == "EC_capillary_type"].set_index("donor").CA4
        av = base[base.cls == "EC_artery_or_vein"].set_index("donor").CA4
        j = cap.index.intersection(av.index)
        per = (cap[j] + PC) / (av[j] + PC)
        irows.append(dict(eye=dset, call=call, eye_class="EC_capillary_type / EC_artery_or_vein (per donor)",
                          n_eye=len(j), raw=float(np.median(per)), raw_lo=float(per.min()), raw_hi=float(per.max())))
# author clusters (exploratory): call-B endothelium by Voigt 2019 cluster; Voigt 2022 author labels; vs brain EC (call B)
b = P[(P.dataset == "Walchli2024_adult_brain") & (P.call == "B") & (P.cls == "EC_all")]
for (dset, cls), c in P[P.cls.str.startswith("author_")].groupby(["dataset", "cls"]):
    if len(c) < 3:
        continue
    r, lo, hi = boot(c.CA4, b.CA4)
    r2, lo2, hi2 = boot(c.CA4_CDH5.dropna(), b.CA4_CDH5.dropna(), pc=0)
    irows.append(dict(eye=dset, call=c.call.iloc[0], eye_class=cls, brain_ref="EC_all (call B)", n_eye=len(c),
                      n_brain=len(b), eye_ca4=c.CA4.median(), brain_ca4=b.CA4.median(), eye_plvap=c.PLVAP.median(),
                      raw=r, raw_lo=lo, raw_hi=hi, cdh5=r2, cdh5_lo=lo2, cdh5_hi=hi2))
pd.DataFrame(irows).to_csv(RES / "independent_ratios.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(pd.DataFrame(rows).round(3).to_string())
print(pd.DataFrame(coll_rows).round(3).to_string())
print(pd.DataFrame(bed).round(3).to_string())
print(pd.DataFrame(crow).round(3).to_string())
print(pd.DataFrame(irows).round(3).to_string())
