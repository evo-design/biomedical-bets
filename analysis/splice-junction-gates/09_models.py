#!/usr/bin/env python3
"""Summarise the SpliceAI and Pangolin predictions (05_score.py) for the constructs of 04_constructs.py.

Scores. SpliceAI: acceptor channel at acceptors, donor channel at donors. Pangolin: the P(splice) head, maximum over
its heart, liver, brain and testis models (the most permissive normal tissue). A site scoring >= 0.5 is a confident
site call (the SpliceAI authors' recommended cutoff); < 0.2 is called weak.
Calibration (native gene windows of the five candidate genes): MANE donors and acceptors are positives, unannotated GT/AG
positions inside the gene (more than 3 nt from any annotated exon boundary or neojunction end) are negatives.
New sites: in every compact construct, positions inside the insert that are not a recorded site (+/- 2 nt) and
score >= 0.5 by SpliceAI (either channel) or Pangolin. For each, the signed distance to the nearest joint between the
two kept ends of a shortened intron is recorded (0 = the first base after the joint)."""
import json

import numpy as np
import pandas as pd
from sjg import OWN, RES, write_json

M = OWN / "model"
recs = json.load(open(M / "constructs.json"))
idx = json.load(open(M / "scores_index.json"))
assert idx == [r["id"] for r in recs]
S = np.load(M / "scores.npz")
calib = json.load(open(M / "calibration_sets.json"))


def tracks(i):
    return S[f"s{i:04d}_acc"], S[f"s{i:04d}_don"], np.nanmax(S[f"s{i:04d}_pang"], axis=1)


# ---------------------------------------------------------------- site convention check and calibration
cal_rows, neg_scores, hist_rows = [], {}, []
EDGES = np.round(np.linspace(0, 1, 101), 2)
EDGES[-1] = 1.0001
for i, r in enumerate(recs):
    if r["family"] != "native":
        continue
    acc, don, pan = tracks(i)
    c = calib[r["gene"]]
    # convention: annotated donors peak on the last exonic base (offset 0) rather than +/- 1
    off = {k: float(np.mean([don[p + k] for p in c["pos_d"]])) for k in (-1, 0, 1)}
    assert max(off, key=off.get) == 0, (r["gene"], off)
    for kind, pos, neg, sai in [("donor", c["pos_d"], c["neg_d"], don), ("acceptor", c["pos_a"], c["neg_a"], acc)]:
        for model, tr in [("SpliceAI", sai), ("Pangolin", pan)]:
            p, n = tr[pos], tr[neg]
            neg_scores[(r["gene"], kind, model)] = n
            for th in (0.2, 0.5, 0.8):
                cal_rows.append(dict(gene=r["gene"], kind=kind, model=model, threshold=th, n_pos=len(p), n_neg=len(n),
                                     tp=int((p >= th).sum()), fp=int((n >= th).sum())))
            for lab_, v in (("annotated", p), ("unannotated", n)):
                h, _ = np.histogram(np.clip(v, 0, 1), bins=EDGES)
                hist_rows += [dict(gene=r["gene"], kind=kind, model=model, set=lab_, bin_lo=EDGES[b], count=int(h[b]))
                              for b in range(len(h))]
cal = pd.DataFrame(cal_rows)
hist = pd.DataFrame(hist_rows).groupby(["model", "set", "bin_lo"])["count"].sum().reset_index()
hist.to_csv(RES / "model_calibration_hist.tsv", sep="\t", index=False, float_format="%.6g")
pool = cal.groupby(["model", "threshold"])[["n_pos", "n_neg", "tp", "fp"]].sum().reset_index()
pool["recall"] = pool.tp / pool.n_pos
pool["precision"] = pool.tp / (pool.tp + pool.fp)
cal.to_csv(RES / "model_calibration_by_gene.tsv", sep="\t", index=False)
pool.to_csv(RES / "model_calibration.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- per-site scores in every construct
rows, newsites = [], []
for i, r in enumerate(recs):
    acc, don, pan = tracks(i)
    for lab, (p, kind) in r["sites"].items():
        sai = don[p] if kind == "donor" else acc[p]
        pct = np.nan
        if r["family"] == "native":
            n = neg_scores[(r["gene"], kind, "SpliceAI")]
            pct = float((n < sai).mean() * 100)
        rows.append(dict(id=r["id"], gene=r["gene"], family=r["family"], backbone=r["backbone"], L=r.get("L"),
                         frac=r.get("frac"), site=lab, kind=kind, spliceai=float(sai), pangolin=float(pan[p]),
                         spliceai_pct_unannotated=pct))
    if r["family"] in ("nj", "cassette") and r.get("L") not in (None, 0) and "full" not in r["id"]:
        a0, a1 = r["insert"]
        rec = {p for p, _ in r["sites"].values()}
        mask = np.ones(len(acc), bool)
        mask[:a0] = mask[a1:] = False
        for p in rec:
            mask[max(p - 2, 0):p + 3] = False
        sai_all = np.maximum(acc, don)
        best_sai = float(np.max(sai_all[mask]))
        best_pan = float(np.nanmax(pan[mask]))
        pan_pos = int(np.nanargmax(np.where(mask, pan, -1.0)))
        joints = r.get("joints", [])

        def from_joint(p):
            return int(min((p - j for j in joints), key=abs)) if joints else np.nan
        hits = sorted(set(np.where(mask & (sai_all >= 0.5))[0]) | set(np.where(mask & (pan >= 0.5))[0]))
        newsites.append(dict(id=r["id"], gene=r["gene"], family=r["family"], backbone=r["backbone"], L=r["L"],
                             best_new_spliceai=best_sai, best_new_pangolin=best_pan,
                             best_new_pangolin_nt_before_insert_end=a1 - 1 - pan_pos,
                             n_new_ge05=int(((np.maximum(acc, don) >= 0.5) & mask).sum() +
                                            ((pan >= 0.5) & mask).sum()),
                             n_joints=len(joints),
                             new_ge05_nt_from_joint=",".join(str(from_joint(p)) for p in hits)))
site = pd.DataFrame(rows).sort_values(["gene", "family", "id", "site"]).reset_index(drop=True)
site.to_csv(RES / "model_sites.tsv", sep="\t", index=False, float_format="%.6g")
new = pd.DataFrame(newsites).sort_values("id").reset_index(drop=True)
new.to_csv(RES / "model_new_sites.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- RAC1 summary
num = {}
pp = pool.set_index(["model", "threshold"])
for model in ("SpliceAI", "Pangolin"):
    for th in (0.5,):
        num[f"cal_{model}_precision_{th}"] = float(pp.loc[(model, th), "precision"])
        num[f"cal_{model}_recall_{th}"] = float(pp.loc[(model, th), "recall"])
        num[f"cal_{model}_tp_{th}"] = int(pp.loc[(model, th), "tp"])
        num[f"cal_{model}_fp_{th}"] = int(pp.loc[(model, th), "fp"])
num["cal_n_pos"] = int(pp.loc[("SpliceAI", 0.5), "n_pos"])
num["cal_n_neg"] = int(pp.loc[("SpliceAI", 0.5), "n_neg"])
nat = site[(site.gene == "RAC1") & (site.family == "native")].set_index("site")
for s_ in nat.index:
    num[f"rac1_native_{s_}_spliceai"] = float(nat.loc[s_, "spliceai"])
    num[f"rac1_native_{s_}_pangolin"] = float(nat.loc[s_, "pangolin"])
    num[f"rac1_native_{s_}_pct"] = float(nat.loc[s_, "spliceai_pct_unannotated"])
CANON = ["e3_acceptor", "ex3_donor", "ex3b_acceptor", "ex3b_donor", "e3_donor", "e3b_acceptor", "e3b_donor", "e4_acceptor",
         "e4_donor", "e5_acceptor", "e5_donor", "e6_acceptor", "ex5_acceptor", "ex5_donor"]
comp = site[(site.gene == "RAC1") & site.family.isin(["nj", "cassette"]) & ~site.id.str.contains("full")]
num["rac1_compact_constructs"] = int(comp.id.nunique())
num["rac1_compact_nj_constructs"] = int(comp[comp.family == "nj"].id.nunique())
num["rac1_compact_cassette_constructs"] = int(comp[comp.family == "cassette"].id.nunique())
neo = comp[comp.site.isin(["neo_donor", "neo_acceptor"])]
can = comp[comp.site.isin(CANON)]
num["rac1_compact_neo_max_spliceai"] = float(neo.spliceai.max())
num["rac1_compact_neo_max_pangolin"] = float(neo.pangolin.max())
cas = comp[comp.family == "cassette"]
cas_can = cas[cas.site.isin(CANON) & ~cas.site.isin(["e3b_acceptor", "e3b_donor"])]
num["rac1_cassette_canon_min_spliceai"] = float(cas_can.spliceai.min())
num["rac1_cassette_canon_min_pangolin"] = float(cas_can.pangolin.min())
num["rac1_cassette_3b_acceptor_range_spliceai"] = [float(cas[cas.site == "e3b_acceptor"].spliceai.min()),
                                                   float(cas[cas.site == "e3b_acceptor"].spliceai.max())]
num["rac1_cassette_3b_donor_range_spliceai"] = [float(cas[cas.site == "e3b_donor"].spliceai.min()),
                                                float(cas[cas.site == "e3b_donor"].spliceai.max())]
num["rac1_cassette_neo_max_spliceai"] = float(cas[cas.site.isin(["neo_donor", "neo_acceptor"])].spliceai.max())
num["rac1_cassette_neo_max_pangolin"] = float(cas[cas.site.isin(["neo_donor", "neo_acceptor"])].pangolin.max())
nj = comp[comp.family == "nj"]
num["rac1_nj_neo_max_spliceai"] = float(nj[nj.site.isin(["neo_donor", "neo_acceptor"])].spliceai.max())
num["rac1_nj_neo_max_pangolin"] = float(nj[nj.site.isin(["neo_donor", "neo_acceptor"])].pangolin.max())
nr = new[new.gene == "RAC1"]
num["rac1_compact_constructs_with_new_site"] = int((nr.n_new_ge05 > 0).sum())
num["rac1_compact_best_new_spliceai"] = float(nr.best_new_spliceai.max())
num["rac1_compact_best_new_pangolin"] = float(nr.best_new_pangolin.max())
for tag, sel in (("L300", nr.L == 300), ("L500_800", nr.L.isin([500, 800]))):
    num[f"rac1_new_site_constructs_{tag}"] = int(sel.sum())
    num[f"rac1_new_site_constructs_{tag}_with_site"] = int((nr[sel].n_new_ge05 > 0).sum())
    num[f"rac1_new_site_best_spliceai_{tag}"] = float(nr[sel].best_new_spliceai.max())
    num[f"rac1_new_site_best_pangolin_{tag}"] = float(nr[sel].best_new_pangolin.max())
    num[f"rac1_new_site_pangolin_ge05_{tag}"] = sorted(float(v) for v in nr[sel].best_new_pangolin if v >= 0.5)
    hit = nr[sel & (nr.best_new_pangolin >= 0.5)].sort_values("best_new_pangolin")
    num[f"rac1_new_site_pangolin_ge05_{tag}_ids"] = hit.id.tolist()
    num[f"rac1_new_site_pangolin_ge05_{tag}_nt_before_insert_end"] = [
        int(v) for v in hit.best_new_pangolin_nt_before_insert_end]
    offs = [int(v) for s_ in nr[sel].new_ge05_nt_from_joint.fillna("") for v in str(s_).split(",") if v != ""]
    num[f"rac1_new_site_nt_from_joint_{tag}"] = [min(offs), max(offs)] if offs else []
mut = site[(site.gene == "RAC1") & (site.family == "mut") & site.site.isin(["neo_donor", "neo_acceptor"])]
num["rac1_mut_neo_max_spliceai"] = float(mut.spliceai.max())
num["rac1_mut_neo_max_pangolin"] = float(mut.pangolin.max())
# size of the scored set (every construct, native window, and control passed to SpliceAI and Pangolin)
num["scored_sequences_n"] = len(recs)
num["scored_sequences_total_nt"] = int(sum(len(r["seq"]) for r in recs))
num["scored_sequences_total_mb"] = num["scored_sequences_total_nt"] / 1e6
write_json(RES / "numbers_models.json", num)
print(pool.to_string())
for k, v in num.items():
    print(k, v)
summ = site[site.family != "native"].groupby(["gene", "family", "site"])[["spliceai", "pangolin"]] \
    .agg(["min", "median", "max"]).round(3)
print(summ.to_string())
