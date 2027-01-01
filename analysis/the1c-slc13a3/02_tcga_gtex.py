#!/usr/bin/env python3
"""TCGA and GTEx: prevalence of the THE1C -> SLC13A3 exon 11 junction, and the melanocyte-scaled test in GTEx skin.

Outputs (results/):
  tcga_samples.tsv        one row per TCGA sample with junction reads, share, calls and MLANA/PMEL reference reads
  tcga_groups.tsv         positives and detections by project and sample type (melanoma primary / metastatic split)
  gtex_by_tissue.tsv      per GTEx tissue (K562 leukaemia line and unlabelled samples excluded): samples, detected, positive, pooled share
                          of the reads entering exon 11
  tcga_mlana_quartiles.tsv  melanoma positivity by quartile of MLANA reference-junction reads (exploratory)
  gtex_samples.tsv        one row per labelled GTEx sample (junction, exon 11 acceptor and MLANA/PMEL reads)
  gtex_nonzero.tsv        GTEx samples with any junction read
  gtex_exclusions.tsv     GTEx samples in the compilation, K562 leukaemia-line samples and unlabelled samples
  skin_scaled_test.tsv    expected vs observed junction reads in GTEx skin if skin melanocytes used the THE1C exon
                          at the melanoma rate per reference-junction read (MLANA, primary test; PMEL, sensitivity)
"""
import numpy as np
import pandas as pd
from scipy.stats import poisson

from common import RES, MARKER_GENES, junction_table, call, marker_reads, marker_junction, tcga_meta, gtex_meta, wilson

RES.mkdir(parents=True, exist_ok=True)

# ---------------- TCGA
meta = tcga_meta()
T = call(meta.join(junction_table("tcgav2"), how="left"))
for g in MARKER_GENES:
    T[f"{g}_reads"] = marker_reads("tcgav2", g).reindex(T.index).fillna(0)
for c in ["acceptor_total", "donor_total"]:
    T[c] = T[c].fillna(0)


def mel_group(r):
    if r.project != "SKCM":
        return "other_tumour" if r.tumour else "normal"
    if r.normal:
        return "normal"
    return "SKCM_primary" if r.stype == "Primary Tumor" else "SKCM_metastatic"


T["group"] = [mel_group(r) for r in T.itertuples()]
T.reset_index().sort_values("rail_id").to_csv(RES / "tcga_samples.tsv", sep="\t", index=False)
print(T.loc[T.project == "SKCM", "stype"].value_counts().to_string(), flush=True)

rows = []
for grp, g in T.groupby("group"):
    pos = g[g.positive]
    rows.append(dict(level="group", name=grp, n=len(g), n_cases=g.case.nunique(), n_pos=int(g.positive.sum()),
                     n_det=int(g.detected.sum()), n_any=int((g.reads >= 1).sum()),
                     frac_pos=g.positive.mean(), frac_det=g.detected.mean(),
                     med_reads_pos=pos.reads.median() if len(pos) else np.nan,
                     med_share_pos=pos.share.median() if len(pos) else np.nan, max_reads=g.reads.max()))
tum = T[T.tumour]
for proj, g in tum.groupby("project"):
    rows.append(dict(level="tumour_project", name=proj, n=len(g), n_cases=g.case.nunique(),
                     n_pos=int(g.positive.sum()), n_det=int(g.detected.sum()), n_any=int((g.reads >= 1).sum()),
                     frac_pos=g.positive.mean(), frac_det=g.detected.mean(), max_reads=g.reads.max()))
for name, g in [("all_tumour", tum), ("all_normal", T[T.normal]), ("SKCM_tumour", tum[tum.project == "SKCM"])]:
    pos = g[g.positive]
    rows.append(dict(level="total", name=name, n=len(g), n_cases=g.case.nunique(), n_pos=int(g.positive.sum()),
                     n_det=int(g.detected.sum()), n_any=int((g.reads >= 1).sum()), frac_pos=g.positive.mean(),
                     frac_det=g.detected.mean(), med_reads_pos=pos.reads.median() if len(pos) else np.nan,
                     med_share_pos=pos.share.median() if len(pos) else np.nan, max_reads=g.reads.max()))
grp = pd.DataFrame(rows)
grp.to_csv(RES / "tcga_groups.tsv", sep="\t", index=False)
print(grp[grp.level != "tumour_project"].to_string(), flush=True)
print("positive tumours by project:", tum[tum.positive].project.value_counts().to_dict(), flush=True)

# exploratory: does positivity in melanoma scale with melanocyte-gene depth (MLANA reference junction reads)?
m = T[(T.project == "SKCM") & T.tumour].copy()
m["MLANA_quartile"] = pd.qcut(m["MLANA_reads"].rank(method="first"), 4, labels=[1, 2, 3, 4]).astype(int)
mq = m.groupby("MLANA_quartile").agg(n=("positive", "size"), n_pos=("positive", "sum"), frac_pos=("positive", "mean"),
                                     MLANA_median=("MLANA_reads", "median"), MLANA_min=("MLANA_reads", "min"),
                                     MLANA_max=("MLANA_reads", "max")).reset_index()
mq["lo"], mq["hi"] = zip(*[wilson(int(k), int(n)) for k, n in zip(mq.n_pos, mq.n)])
mq.to_csv(RES / "tcga_mlana_quartiles.tsv", sep="\t", index=False)
print(mq.to_string(), flush=True)

# ---------------- GTEx
gm = gtex_meta()
pd.DataFrame([dict(all_samples=len(gm), k562=int((gm.SMTSD == "Cells - Leukemia cell line (CML)").sum()),
                   unlabelled=int(gm.SMTSD.isna().sum()))]).to_csv(RES / "gtex_exclusions.tsv", sep="\t", index=False)
# K562, a cancer cell line, is not normal tissue; 133 samples carry no tissue label (study STUDY_NA)
gm = gm[gm.SMTSD.notna() & (gm.SMTSD != "Cells - Leukemia cell line (CML)")]
G = call(gm.join(junction_table("gtexv2"), how="left"))
for c in ["acceptor_total", "donor_total"]:
    G[c] = G[c].fillna(0)
for g in MARKER_GENES:
    G[f"{g}_reads"] = marker_reads("gtexv2", g).reindex(G.index).fillna(0)
bt = G.groupby("SMTSD").agg(n=("reads", "size"), n_any=("reads", lambda x: int((x >= 1).sum())),
                            n_det=("detected", "sum"), n_pos=("positive", "sum"), reads=("reads", "sum"),
                            max_reads=("reads", "max"), acceptor_reads=("acceptor_total", "sum"),
                            med_acceptor=("acceptor_total", "median"), MLANA_reads=("MLANA_reads", "sum"))
bt["frac_det"] = bt.n_det / bt.n
bt["pooled_share"] = bt.reads / bt.acceptor_reads.replace(0, np.nan)
bt = bt.reset_index().sort_values(["frac_det", "SMTSD"], ascending=[False, True])
bt.to_csv(RES / "gtex_by_tissue.tsv", sep="\t", index=False)
G.reset_index().sort_values("rail_id")[["rail_id", "SMTSD", "reads", "acceptor_total", "MLANA_reads", "PMEL_reads"]] \
    .to_csv(RES / "gtex_samples.tsv", sep="\t", index=False)
G[G.reads >= 1].reset_index().sort_values("rail_id")[["rail_id", "SAMPID", "SMTSD", "reads", "acceptor_total",
                                                      "share", "detected", "positive"]] \
    .to_csv(RES / "gtex_nonzero.tsv", sep="\t", index=False)
print(bt.head(8).to_string(), flush=True)
print(f"GTEx samples {len(G)}, tissues {G.SMTSD.nunique()}, any {int((G.reads >= 1).sum())}, "
      f"detected {int(G.detected.sum())}, positive {int(G.positive.sum())}", flush=True)

# ---------------- melanocyte-scaled test in GTEx skin
mel = T[(T.project == "SKCM") & T.tumour]
skin = G[G.SMTSD.str.startswith("Skin")]
rows = []
for g in MARKER_GENES:
    R = mel.reads.sum() / mel[f"{g}_reads"].sum()
    expected = R * skin[f"{g}_reads"].sum()
    observed = skin.reads.sum()
    c, s, e, strand = marker_junction(g)
    rows.append(dict(reference=g, junction=f"{c}:{s}-{e}({strand})", melanoma_samples=len(mel),
                     melanoma_junction_reads=mel.reads.sum(), melanoma_reference_reads=mel[f"{g}_reads"].sum(),
                     ratio=R, skin_samples=len(skin), skin_reference_reads=skin[f"{g}_reads"].sum(),
                     expected=expected, observed=observed, obs_over_exp=observed / expected,
                     poisson_p_le_obs=poisson.cdf(observed, expected),
                     primary_test=(g == "MLANA")))
t2 = pd.DataFrame(rows)
t2.to_csv(RES / "skin_scaled_test.tsv", sep="\t", index=False)
print(t2.to_string(), flush=True)
print("done", flush=True)
