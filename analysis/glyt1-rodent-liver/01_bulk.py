"""Bulk liver (and, as a positive control, brain) RNA-seq across species: SLC6A9 (GlyT1) and blood markers.

1. Cardoso-Moreira et al. 2019 (six mammals): adult liver and brain SLC6A9, raw median RPKM and RPKM rescaled across
   species (one-to-one orthologs expressed in every adult sample of the organ set to the same median); liver stages.
2. Rat BodyMap (GEO GSE53960): Slc6a9 in 11 organs of rats aged 6 weeks or more, liver by age, and a blood check
   (liver Slc6a9 against the level predicted from liver Alas2 and the Slc6a9/Alas2 ratio of spleen).
3. GTEx v8 (liver, brain cortex, whole blood, spleen) against Tabula Muris Senis bulk liver (mice aged 3 months or
   more, libraries with at least 1 million counts) and rat BodyMap liver: raw medians and medians after rescaling every
   sample over a common one-to-one gene universe; in TMS liver, a per-sample regression of Slc6a9 on the hemoglobin
   gene Hbb-bs, without and with sex as a covariate, and a blood check (liver Slc6a9 against the level predicted from
   liver Hbb-bs, or Hba-a1, and the Slc6a9/hemoglobin ratio of spleen or marrow). Alas2 marks blood in rat liver (it
   tracks Hbb across rat livers) but not in mouse liver, where male hepatocytes make it, so it is recorded for mouse
   livers but not used as a blood marker there.
4. Merkin et al. 2012 (GEO GSE41637, as processed by Bgee 16.0): liver and brain TPM per animal (rhesus macaque, cow,
   mouse, rat).
Writes results/*.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import (ADULT, CM_FILES, CORE, GENES, IN, RES, TARGET, e75_one2one, mgi_pairs, read_cm, read_gtex,
                    read_ratbodymap, read_tms_tpm, renorm, stage_of)

# ---------------------------------------------------------------- 1. Cardoso-Moreira
o2o, sym = e75_one2one()
cm = {sp: read_cm(sp) for sp in CM_FILES}
hs_core = set(o2o["mouse"].index) & set(o2o["rat"].index) & set(o2o["macaque"].index)
norm_rows, all_rows = [], []
for organ in ["Liver", "Brain"]:
    def adult_cols(sp):
        return [c for c in cm[sp].columns if stage_of(c)[0] == organ and stage_of(c)[1] in ADULT[sp]]
    mats = {}
    for sp in CM_FILES:
        ac = adult_cols(sp)
        if not ac:
            raise ValueError(f"no adult {organ} samples for {sp}")
        if sp == "human":
            m = cm["human"].loc[sorted(g for g in hs_core if g in cm["human"].index), ac]
        else:
            mp = o2o[sp]
            ids = [(h, mp[h]) for h in sorted(mp.index) if mp[h] in cm[sp].index]
            m = cm[sp].loc[[x[1] for x in ids], ac]
            m.index = [x[0] for x in ids]
        mats[sp] = m
    G = set(hs_core)
    for sp in CORE:
        G &= set(mats[sp].index[(mats[sp] > 1).all(axis=1)])
    G = sorted(G)
    samp_med = {sp: mats[sp].loc[[g for g in G if g in mats[sp].index]].median(axis=0) for sp in CM_FILES}
    target = float(np.mean([np.median(samp_med[sp]) for sp in CORE]))
    for gsym in GENES:
        for h in sorted(h for h in sym.index if sym[h] == gsym):
            for sp in CM_FILES:
                if h not in mats[sp].index:
                    print(f"WARNING: {gsym} ({h}) has no one-to-one Ensembl 75 ortholog in {sp}")
                    all_rows.append(dict(organ=organ, gene=gsym, ensg=h, species=sp, n=0))
                    continue
                v = mats[sp].loc[h].values
                nv = v * target / samp_med[sp].values
                all_rows.append(dict(organ=organ, gene=gsym, ensg=h, species=sp, n=len(v), raw_median=float(np.median(v)),
                                     norm_median=float(np.median(nv)), values=";".join(f"{x:.3f}" for x in v),
                                     norm_values=";".join(f"{x:.3f}" for x in nv),
                                     samples=";".join(mats[sp].columns)))
    norm_rows.append(dict(organ=organ, n_norm_genes=len(G), target_median=target,
                          **{f"n_adult_{sp}": len(adult_cols(sp)) for sp in CM_FILES}))
cmA = pd.DataFrame(all_rows)
cmA.to_csv(RES / "cm_adult.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(norm_rows).to_csv(RES / "cm_normalization.tsv", sep="\t", index=False, float_format="%.6g")
print(cmA[cmA.gene.isin([TARGET, "ALAS2"])].drop(columns=["values", "norm_values", "samples"]).to_string())

h = [x for x in sym.index if sym[x] == TARGET]
if len(h) != 1:
    raise ValueError(f"{TARGET}: {len(h)} human IDs")
h = h[0]
traj = []
for sp in CM_FILES:
    gid = h if sp == "human" else o2o[sp].get(h)
    if gid is None or gid not in cm[sp].index:
        print(f"WARNING: {TARGET} has no one-to-one Ensembl 75 ortholog in {sp}; stage profile skipped")
        continue
    cols = [c for c in cm[sp].columns if stage_of(c)[0] == "Liver"]
    st = pd.Series({c: stage_of(c)[1] for c in cols})
    for i, s in enumerate(dict.fromkeys(st.values)):
        cc = st.index[st == s]
        traj.append(dict(species=sp, order=i, stage=s, n=len(cc), median_rpkm=float(np.median(cm[sp].loc[gid, cc])),
                         adult=s in ADULT[sp]))
pd.DataFrame(traj).to_csv(RES / "cm_stage_liver.tsv", sep="\t", index=False, float_format="%.6g")
del cm

# ---------------------------------------------------------------- 2. rat BodyMap, all organs
RB_GENES = ["Slc6a9", "Alas2", "Hbb", "Alb"]
ORG = ["Adr", "Brn", "Hrt", "Kdn", "Lng", "Lvr", "Msc", "Spl", "Thm", "Tst", "Utr"]
rb_rows, rb_tab = [], {}
for o in ORG:
    t = read_ratbodymap(o, min_age_weeks=0)
    rb_tab[o] = t
    for col in t.columns:
        age = int(col.split("_")[4])
        rec = dict(organ=o, sample=col, age_weeks=age)
        for gname in RB_GENES:
            if gname not in t.index:
                raise ValueError(f"rat BodyMap {o}: {gname} missing")
            rec[gname] = float(t.loc[gname, col])
        rb_rows.append(rec)
rb = pd.DataFrame(rb_rows)
rb.to_csv(RES / "ratbodymap_samples.tsv", sep="\t", index=False, float_format="%.6g")
ad = rb[rb.age_weeks >= 6]
org_med = ad.groupby("organ")[RB_GENES].median().sort_values("Slc6a9", ascending=False)
org_med["n"] = ad.groupby("organ").size()
org_med.to_csv(RES / "ratbodymap_organs.tsv", sep="\t", float_format="%.6g")
print(org_med.to_string())
lv = rb[rb.organ == "Lvr"].groupby("age_weeks")[RB_GENES].median()
lv["n"] = rb[rb.organ == "Lvr"].groupby("age_weeks").size()
lv.to_csv(RES / "ratbodymap_liver_by_age.tsv", sep="\t", float_format="%.6g")
print(lv.to_string())
# blood check: Slc6a9 expected in liver if all of it came from blood = liver Alas2 x spleen median(Slc6a9 / Alas2)
spl = ad[ad.organ == "Spl"]
liv = ad[ad.organ == "Lvr"]
ref = float((spl.Slc6a9 / spl.Alas2).median())
blood = [dict(dataset="rat_bodymap", reference="spleen", marker="Alas2", n_liver=len(liv), n_ref=len(spl),
              liver_slc6a9=float(liv.Slc6a9.median()), liver_marker=float(liv.Alas2.median()), ref_ratio=ref,
              predicted=float(liv.Alas2.median() * ref), obs_over_pred=float(liv.Slc6a9.median() / (liv.Alas2.median() * ref)))]

# ---------------------------------------------------------------- 3. GTEx vs TMS vs rat BodyMap
TISS = ["Liver", "Brain - Cortex", "Whole Blood", "Spleen"]
g, s2t = read_gtex(TISS)
gsym = g.drop(columns="Name").groupby("Description").sum()
gt_rows = []
for t in TISS:
    cols = list(s2t.index[s2t == t])
    for gname in [TARGET, "ALAS2", "HBB", "ALB"]:
        gt_rows.append(dict(tissue=t, gene=gname, n=len(cols), median_tpm=float(gsym.loc[gname, cols].median())))
pd.DataFrame(gt_rows).to_csv(RES / "gtex_tissues.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(gt_rows).to_string())
gl = gsym[list(s2t.index[s2t == "Liver"])]
tpm, cpm, tmeta = read_tms_tpm("Liver")
rat = rb_tab["Lvr"][[c for c in rb_tab["Lvr"].columns if int(c.split("_")[4]) >= 6]]
pair = mgi_pairs()
rat_upper = {s.upper(): s for s in rat.index}
pair["Symbol_rat"] = pair["Symbol_mm"].str.upper().map(rat_upper)
univ = pair.dropna(subset=["Symbol_rat"])
univ = univ[univ["Symbol_hs"].isin(gl.index) & univ["Symbol_mm"].isin(tpm.index)]
U_hs, U_mm, U_rat = univ["Symbol_hs"].tolist(), univ["Symbol_mm"].tolist(), univ["Symbol_rat"].tolist()
gr = renorm(gl.loc[U_hs]); gr.index = U_hs
tr = renorm(tpm.loc[U_mm]); tr.index = U_hs
rr = renorm(rat.loc[U_rat]); rr.index = U_hs
mm_of = pair.set_index("Symbol_hs")["Symbol_mm"]
bulk = []
for s in [TARGET, "ALAS2", "ALB"]:
    m = mm_of[s]
    bulk.append(dict(gene=s, n_gtex=gl.shape[1], n_tms=tpm.shape[1], n_rat=rat.shape[1], n_universe=len(U_hs),
                     gtex_raw=float(gl.loc[s].median()), tms_tpm=float(tpm.loc[m].median()),
                     tms_cpm=float(cpm.loc[m].median()), rat_fpkm=float(rat.loc[rat_upper[s]].median()),
                     gtex_renorm=float(gr.loc[s].median()), tms_renorm=float(tr.loc[s].median()),
                     rat_renorm=float(rr.loc[s].median())))
bulk = pd.DataFrame(bulk)
bulk.to_csv(RES / "gtex_tms_rat_liver.tsv", sep="\t", index=False, float_format="%.6g")
print(bulk.to_string())
# TMS liver per sample: Slc6a9 against the hemoglobin gene Hbb-bs (counts per million); intercept = Slc6a9 expected
# with no hemoglobin RNA. Alas2 is kept for reference only: in mouse liver it is about ninefold higher in male than in
# female livers while Hbb-bs is not, because male hepatocytes make it.
tl = pd.DataFrame({"Slc6a9_cpm": cpm.loc["Slc6a9"], "Alas2_cpm": cpm.loc["Alas2"], "Hbb_bs_cpm": cpm.loc["Hbb-bs"],
                   "Hba_a1_cpm": cpm.loc["Hba-a1"], "Slc6a9_tpm": tpm.loc["Slc6a9"], "age": tmeta["age"].values,
                   "sex": tmeta["characteristics: sex"].values})
if set(tl.sex) != {"m", "f"}:
    raise ValueError(f"unexpected sex labels in TMS livers: {set(tl.sex)}")
tl.to_csv(RES / "tms_liver_samples.tsv", sep="\t", float_format="%.6g")
X = np.column_stack([np.ones(len(tl)), tl.Hbb_bs_cpm.values])
y = tl.Slc6a9_cpm.values
beta, res_, _, _ = np.linalg.lstsq(X, y, rcond=None)
resid = y - X @ beta
df1 = len(y) - 2
se = np.sqrt(np.diag(resid @ resid / df1 * np.linalg.inv(X.T @ X)))
reg = dict(marker="Hbb-bs", n=len(y), intercept=beta[0], intercept_se=se[0], slope=beta[1], slope_se=se[1],
           slope_p=float(2 * stats.t.sf(abs(beta[1] / se[1]), df1)),
           median_slc6a9_cpm=float(np.median(y)), median_hbb_bs_cpm=float(tl.Hbb_bs_cpm.median()))
# Slc6a9 is higher in male livers, so the same fit with sex as a covariate gives the level with no hemoglobin RNA
# for female livers (intercept) and for male livers (intercept + male term)
male = (tl.sex.values == "m").astype(float)
Xs = np.column_stack([np.ones(len(tl)), tl.Hbb_bs_cpm.values, male])
bs, _, _, _ = np.linalg.lstsq(Xs, y, rcond=None)
rs = y - Xs @ bs
dfs = len(y) - Xs.shape[1]
cov = rs @ rs / dfs * np.linalg.inv(Xs.T @ Xs)
ses = np.sqrt(np.diag(cov))
reg.update(sexadj_intercept=bs[0], sexadj_intercept_se=ses[0], sexadj_slope=bs[1], sexadj_slope_se=ses[1],
           sexadj_slope_p=float(2 * stats.t.sf(abs(bs[1] / ses[1]), dfs)), sexadj_male=bs[2], sexadj_male_se=ses[2],
           sexadj_male_p=float(2 * stats.t.sf(abs(bs[2] / ses[2]), dfs)),
           sexadj_male_intercept=bs[0] + bs[2], sexadj_male_intercept_se=float(np.sqrt(cov[0, 0] + cov[2, 2] + 2 * cov[0, 2])))
pd.DataFrame([reg]).to_csv(RES / "tms_liver_regression.tsv", sep="\t", index=False, float_format="%.6g")
print(reg)
for organ in ["Spleen", "Marrow"]:
    _, c2, _ = read_tms_tpm(organ)
    for mk in ["Hbb-bs", "Hba-a1"]:
        ref = float((c2.loc["Slc6a9"] / c2.loc[mk]).median())
        blood.append(dict(dataset="tms", reference=organ.lower(), marker=mk, n_liver=cpm.shape[1], n_ref=c2.shape[1],
                          liver_slc6a9=float(cpm.loc["Slc6a9"].median()), liver_marker=float(cpm.loc[mk].median()),
                          ref_ratio=ref, predicted=float(cpm.loc[mk].median() * ref),
                          obs_over_pred=float(cpm.loc["Slc6a9"].median() / (cpm.loc[mk].median() * ref))))
pd.DataFrame(blood).to_csv(RES / "blood_check.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(blood).to_string())

# ---------------------------------------------------------------- 4. Merkin 2012 (GSE41637) via Bgee 16.0
hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t", dtype=str)
hm = hm[hm["Mouse homology type"] == "ortholog_one2one"]
comp116 = pd.read_csv(IN / "ensembl" / "Compara.116.protein_default.homologies.tsv.gz", sep="\t",
                      usecols=["gene_stable_id", "homology_type", "homology_gene_stable_id", "homology_species"],
                      dtype=str)
comp116 = comp116[comp116.homology_type == "ortholog_one2one"]
HUMAN_ID = {"SLC6A9": "ENSG00000196517", "ALAS2": "ENSG00000158578"}
BGEE = {"Mus_musculus": ("mus_musculus", "mouse"), "Rattus_norvegicus": ("rattus_norvegicus", "rat"),
        "Macaca_mulatta": ("macaca_mulatta", "macaque"), "Bos_taurus": ("bos_taurus", None)}
mrows = []
for sp, (cname, e75sp) in BGEE.items():
    t = pd.read_csv(IN / "bgee" / f"{sp}_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz", sep="\t",
                    usecols=["Library ID", "Gene ID", "Anatomical entity name", "TPM"])
    t = t[t["Anatomical entity name"].isin(["liver", "brain"])]
    if set(t["Anatomical entity name"]) != {"liver", "brain"}:
        raise ValueError(f"{sp}: liver or brain libraries missing in Bgee table")
    present = set(t["Gene ID"])
    for s, hid in HUMAN_ID.items():
        if sp == "Mus_musculus":
            ids = hm[hm["Gene stable ID"] == hid]["Mouse gene stable ID"].tolist()
        else:
            ids = comp116[(comp116.gene_stable_id == hid) & (comp116.homology_species == cname)]["homology_gene_stable_id"].tolist()
        if len(ids) == 0 and e75sp is None:
            print(f"WARNING: {s} has no one-to-one Ensembl 116 ortholog in {sp}; skipped")
            continue
        if len(ids) != 1:
            raise ValueError(f"{s} {sp}: {len(ids)} one-to-one orthologs in Ensembl 116")
        gid, src = ids[0], "Ensembl 116"
        if gid not in present:
            old = o2o[e75sp].get(hid) if e75sp else None
            if old is None or old not in present:
                raise ValueError(f"{s} {sp}: neither {gid} nor {old} in Bgee libraries")
            print(f"NOTE: {s} {sp}: Ensembl 116 ID {gid} absent from Bgee; using Ensembl 75 ID {old}")
            gid, src = old, "Ensembl 75"
        for _, r in t[t["Gene ID"] == gid].iterrows():
            mrows.append(dict(organ=r["Anatomical entity name"], gene=s, species=sp, gene_id=gid, id_source=src,
                              library=r["Library ID"], tpm=float(r["TPM"])))
mk = pd.DataFrame(mrows).sort_values(["organ", "gene", "species", "library"])
mk.to_csv(RES / "merkin_bgee.tsv", sep="\t", index=False, float_format="%.6g")
print(mk[mk.gene == TARGET].to_string())
print("done")
