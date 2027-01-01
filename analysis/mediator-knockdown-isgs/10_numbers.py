"""Collect every number shown on the page into numbers.json (rounded as displayed, plus the raw values)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def j(name):
    return json.loads((R / name).read_text())


H, K, O = j("hct116_summary.json"), j("k562_summary.json"), j("other_lines_summary.json")
r1, r2 = (lambda v: round(v, 1)), (lambda v: round(v, 2))
N = {}

# ---------------------------------------------------------------- HCT116 (X-Atlas/Orion)
m = H["mediator_named"]
N["hct116"] = dict(
    n_targets=H["n_targets"], n_isg_measured=H["n_isg_measured"], n_phenotypic=H["n_phenotypic"],
    n_isg_listed=H["n_isg_listed"], n_isg_symbols=H["n_isg_symbols"],  # 45 genes; RIGI also listed as DDX58
    n_rz_ge5=H["n_rz_ge5"], n_mediator_named=H["n_mediator_named"], n_mediator_named_gt_3_3=H["n_mediator_named_gt_3_3"],
    subunits={t: dict(rz=r1(v["isg_rz"]), rz2=r2(v["isg_rz"]), rank=v["rank"], n_de=v["n_de"], p53_rz=r1(v["p53_rz"]),
                      p53_rz2=r2(v["p53_rz"]), ncells=v["ncells"]) for t, v in m.items()},
    n_de_min_top4=H["n_de_range_top4"][0], n_de_max_top4=H["n_de_range_top4"][1],
    p53_rz_range_top3=[r1(min(m[t]["p53_rz"] for t in ["MED29", "MED9", "MED20"])),
                       r1(max(m[t]["p53_rz"] for t in ["MED29", "MED9", "MED20"]))],
    controls={t: r2(v["isg_rz"]) for t, v in H["positive_controls"].items()},
    n_controls=H["n_positive_controls"], n_controls_ge3=H["n_positive_controls_ge3"],
    best_control_rz1=r1(max(v["isg_rz"] for v in H["positive_controls"].values())),
    within_decile_median_pct=round(H["within_decile_median_pct"]), top_decile_n=H["top_decile_n"],
    top_decile_min_nde=H["top_decile_min_nde"],
    nde_ge400_n=H["nde_ge400_n"], nde_ge400_mediator_n=H["nde_ge400_mediator_n"],
    nde_ge400_pct={t: round(v) for t, v in H["nde_ge400_mediator_pct"].items()},
    mediator_phenotypic_n=H["mediator_phenotypic"]["n"], mediator_phenotypic_median=r2(H["mediator_phenotypic"]["median_rz"]),
    txn_phenotypic_n=H["txn_phenotypic"]["n"], txn_phenotypic_median=r2(H["txn_phenotypic"]["median_rz"]),
    txn_top={t: r1(v) for t, v in H["txn_phenotypic"]["top"].items()},
    breadth={t: dict(n=v["n"], n_pos=v["n_pos"], n_sig_up=v["n_sig_up"]) for t, v in H["breadth"].items()},
)
lfc = pd.read_csv(R / "hct116_isg_lfc.tsv.gz", sep="\t")
ifit1 = lfc[(lfc.feature == "IFIT1") & lfc.target.isin(["MED29", "MED9", "MED20", "MED24"])].lfc
N["hct116"]["ifit1_range"] = [r2(ifit1.min()), r2(ifit1.max())]
N["hct116"]["n_isg_heatmap"] = int(lfc.feature.nunique())
N["hct116"]["rigi_med29"] = r2(lfc[(lfc.feature == "RIGI") & (lfc.target == "MED29")].lfc.iloc[0])
N["hct116"]["n_mediator_all"] = int(pd.read_csv(R / "hct116_scores.tsv.gz", sep="\t").is_med.sum())
# the score over the ISGs measured for every knockdown (weakly expressed ISGs enter the table only when they rise)
_fx = H["fixed_set"]
N["hct116"]["fixed_set"] = dict(
    n_isg=_fx["n_isg"], n_low_isg_rows=_fx["n_low_isg_rows"], n_low_isg_rows_up=_fx["n_low_isg_rows_up"],
    subunits={t: dict(rz=r1(v["isg_rz"]), rank=v["rank"], n=v["n"], n_pos=v["n_pos"], pct_nde_ge400=round(v["pct_nde_ge400"]))
              for t, v in _fx["subunits"].items()})
# The top tenth (10 equal-count bins of n_de, ties split in the alphabetical order of the table) cuts through the
# knockdowns tied at the minimum n_de; as a check, the same percentiles among every knockdown with at least that many.
_hs = pd.read_csv(R / "hct116_scores.tsv.gz", sep="\t").set_index("target")
_cut = H["top_decile_min_nde"]
_ge = _hs[_hs.n_de >= _cut]
_mn = [t for t in _hs.index if t in m]
N["hct116"]["top_decile_n_tied_at_min"] = int((_hs.n_de == _cut).sum())
N["hct116"]["nde_ge_cut_n"] = int(len(_ge))
N["hct116"]["nde_ge_cut_median_pct"] = round(float(np.median([(_ge.isg < _hs.loc[t, "isg"]).mean() * 100 for t in _mn])))
N["hct116"]["nde_ge_cut_all_mediator"] = bool(all(_hs.loc[t, "n_de"] >= _cut for t in _mn))

# ---------------------------------------------------------------- K562 genome-wide (Replogle et al. 2022)
km = K["mediator"]
sm = K["strength_matched"]
N["k562"] = dict(
    n_perturbations=K["n_perturbations"], n_genes=K["n_genes"], n_phenotypic=K["n_phenotypic"],
    n_isg_measured=K["n_isg_measured"],
    subunits={t: dict(rz=r1(v["isg_rz"]), rank=v["rank"], phenotypic=v["phenotypic"], ncells=v["ncells"])
              for t, v in km.items()},
    controls={t: r2(v) for t, v in K["positive_controls"].items()},
    controls1={t: r1(v) for t, v in K["positive_controls"].items()},
    n_controls=K["n_positive_controls"], n_controls_ge3=K["n_positive_controls_ge3"],
    mediator_phenotypic_n=K["mediator_phenotypic"]["n"], mediator_phenotypic_median=r2(K["mediator_phenotypic"]["median_rz"]),
    mediator_mean_pct=round(K["mediator_phenotypic"]["mean_pct_among_phenotypic"]),
    txn_phenotypic_n=K["txn_phenotypic"]["n"], txn_phenotypic_median=r2(K["txn_phenotypic"]["median_rz"]),
    all_phenotypic_median=r2(K["all_phenotypic_median_rz"]),
    n_other_phenotypic=K["n_other_phenotypic"], n_phenotypic_gt30=K["n_phenotypic_gt30"],
    top_nonmediator={t: r1(v) for t, v in list(K["top_nonmediator"].items())[:2]},
    strength_matched=dict(n_top=sm["n_top"], med_ge5=sm["med_ge5"], med_n=sm["med_ge5"] + sm["med_lt5"],
                          other_ge5=sm["other_ge5"], other_n=sm["other_ge5"] + sm["other_lt5"],
                          odds_ratio=r1(sm["odds_ratio"]), p=float(f"{sm['p']:.1e}"), p_mantissa=4.9 if
                          f"{sm['p']:.1e}" == "4.9e-09" else None, p_exponent=-9,
                          n_med_perturbations=sm["n_med_perturbations"],
                          spearman=r2(sm["spearman_isg_strength"])),
    breadth={t: v for t, v in K["breadth"].items() if t in ("MED30", "MED9", "MED12", "MED21", "MED20", "MED29")},
)
if N["k562"]["strength_matched"]["p_mantissa"] is None:
    raise SystemExit(f"Fisher p changed: {sm['p']}")
# within the strongest tenth, MED perturbations are themselves stronger than the rest; compare each with the 50 other
# perturbations of the strongest tenth closest to it in strength
pp = pd.read_csv(R / "k562_perturbations.tsv.gz", sep="\t")
top = pp[pp.strength >= pp.strength.quantile(0.9)]
if len(top) != sm["n_top"]:
    raise SystemExit(f"strongest tenth has {len(top)} perturbations, expected {sm['n_top']}")
tm, to = top[top.is_med], top[~top.is_med]
near = [(to.iloc[np.argsort((to.strength - v).abs().values, kind="stable")[:50]].isg_rz >= 5).mean() for v in tm.strength]
N["k562"]["strength_matched"].update(
    med_strength_median=r2(tm.strength.median()), other_strength_median=r2(to.strength.median()),
    near50_other_ge5_pct=round(100 * float(np.mean(near))), med_ge5_pct=round(100 * float((tm.isg_rz >= 5).mean())))
# the same comparison with one guide pair per gene (the one with the most cells, as in the per-gene scores), the
# per-gene ISG robust z (z clipped at +/-10, the target's own gene excluded), and strength from the per-perturbation table
from scipy.stats import fisher_exact  # noqa: E402
_ks = pd.read_csv(R / "k562_scores.tsv.gz", sep="\t").set_index("target")
_g = pp.sort_values("ncells", ascending=False, kind="mergesort").drop_duplicates("target").set_index("target")
if set(_g.index) != set(_ks.index):
    raise SystemExit("per-gene rows differ between the per-perturbation and per-gene tables")
_ks["strength_pp"] = _g.strength.reindex(_ks.index)
_ks["medn"] = _ks.index.to_series().str.match(r"^MED\d+L?$")
_t = _ks[_ks.strength_pp >= _ks.strength_pp.quantile(0.9)]
_tab = [[int((_t.medn & (_t.isg_rz >= 5)).sum()), int((_t.medn & (_t.isg_rz < 5)).sum())],
        [int((~_t.medn & (_t.isg_rz >= 5)).sum()), int((~_t.medn & (_t.isg_rz < 5)).sum())]]
_f = fisher_exact(_tab, alternative="greater")
N["k562"]["strength_matched_per_gene"] = dict(
    n_top=int(len(_t)), med_ge5=_tab[0][0], med_n=_tab[0][0] + _tab[0][1], other_ge5=_tab[1][0],
    other_n=_tab[1][0] + _tab[1][1], odds_ratio=r1(_f.statistic), p=float(f"{_f.pvalue:.1e}"),
    n_duplicate_perturbations=int(pp.target.duplicated().sum()))
br = [K["breadth"][t]["n_pos"] for t in ("MED30", "MED9", "MED12", "MED21")]
N["k562"]["breadth_top4_range"] = [min(br), max(br)]

# ---------------------------------------------------------------- both screens
hs = pd.read_csv(R / "hct116_scores.tsv.gz", sep="\t").set_index("target")
ks = pd.read_csv(R / "k562_scores.tsv.gz", sep="\t").set_index("target")
both = sorted(set(hs.index[hs.is_med]) & set(ks.index[ks.is_med]))
N["both"] = dict(n=len(both), subunits=both,
                 ge3_both=[t for t in both if hs.loc[t, "isg_rz"] >= 3 and ks.loc[t, "isg_rz"] >= 3])

# ---------------------------------------------------------------- other screens (calibration)
N["other"] = {k: dict(n_targets=v["n_targets"], n_isg_measured=v["n_isg_measured"], best_control=v["best_control"],
                      best_control_rz=r2(v["best_control_rz"]), calibrated=v["calibrated"],
                      mediator={t: r2(x) for t, x in v["mediator"].items()}) for k, v in O.items()}
N["other_n_isg_essential"] = sorted({v["n_isg_measured"] for k, v in O.items() if k != "HEK293T"})

# fixed parameters quoted in the text
N["params"] = dict(clip_lfc=5, clip_z=10, p_adj=0.05, lfc_min=0.25, phenotypic_nde=20, nde_strong=400, rz_high=5,
                   rz_threshold=3.3, rz_control=3, top_fraction_pct=10, q=0.05, mad_k=1.4826)
(A / "numbers.json").write_text(json.dumps(N, indent=1, ensure_ascii=False) + "\n")
print(json.dumps({k: N[k] for k in ("both", "other_n_isg_essential")}, indent=1))
print("numbers.json written")
