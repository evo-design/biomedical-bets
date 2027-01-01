"""Collect every number shown on the page into numbers.json (rounding done here, from results/ only)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def r(x, d=2):
    return round(float(x), d)


N = {}
# ---------------------------------------------------------------- published tables (02_pie.py)
hm = pd.read_csv(R / "pie_hmgcr_all.tsv", sep="\t")
pf = pd.read_csv(R / "pie_focus.tsv", sep="\t")
sm = pd.read_csv(R / "pie_sterol_median.tsv", sep="\t")
pie = {}
for ds in ["H1", "K562 essential", "RPE1", "HepG2"]:
    h = hm[hm.dataset == ds].set_index("target")
    f = pf[(pf.dataset == ds)].set_index(["target", "feature"])
    s = sm[sm.dataset == ds].set_index("target").sterol_median
    d = dict(hmgcr_tmsb10=r(h.loc["TMSB10", "log2_fold_change"]), hmgcr_tmsb10_4dp=r(h.loc["TMSB10", "log2_fold_change"], 4),
             rank=int(h.loc["TMSB10", "rank_most_negative"]), n_targets=int(h.loc["TMSB10", "n_targets"]),
             p_adj=float(f"{h.loc['TMSB10', 'p_adj']:.1e}"), cells_tmsb10=int(h.loc["TMSB10", "target_ncells"]),
             hmgcr_self=r(h.loc["HMGCR", "log2_fold_change"]) if "HMGCR" in h.index else None,
             sterol_median_tmsb10=r(s["TMSB10"]), sterol_median_self=r(s["HMGCR"]) if "HMGCR" in s.index else None)
    for g in ["HMGCS1", "INSIG1", "LDLR", "TMSB10", "CSDE1", "TLK1"]:
        if ("TMSB10", g) in f.index:
            d[f"{g.lower()}_under_tmsb10"] = r(f.loc[("TMSB10", g), "log2fc"])
            d[f"{g.lower()}_under_tmsb10_rank"] = int(f.loc[("TMSB10", g), "rank_most_negative"])
    pie[ds] = d
pie["H1"]["hmgcr_self_4dp"] = r(hm[(hm.dataset == "H1") & (hm.target == "HMGCR")].log2_fold_change.iloc[0], 4)
pie["H1"]["hmgcr_under_tmsb4x"] = r(hm[(hm.dataset == "H1") & (hm.target == "TMSB4X")].log2_fold_change.iloc[0], 3)
for g in ["HMGCS1", "INSIG1", "LDLR"]:
    pie["H1"][f"{g.lower()}_under_self"] = r(pf[(pf.dataset == "H1") & (pf.target == "HMGCR") & (pf.feature == g)].log2fc.iloc[0])
pie["n_seed_pair_hmgcr_top2pct"] = int(sum(pie[d]["rank"] / pie[d]["n_targets"] <= 0.02 for d in ["H1", "K562 essential", "RPE1"]))
lab = pd.read_csv(R / "reagent_labels.tsv", sep="\t")
pair_lab = "TMSB10_-_85132984.23-P1P2|TMSB10_+_85133250.23-P1P2"
pie["n_datasets_pair_label"] = int(lab[lab.value == pair_lab].dataset.nunique())
assert set(lab[lab.value.str.startswith("TMSB10")].value) == {pair_lab}
# the Jurkat AAR2 perturbation uses the K562 genome-wide AAR2 pair (sgrna_replogle.csv, 9_AAR2_P1P2), whose guide B
# (GGACTCTGAGCCGAGAAGAG) seeds the HMGCR +107 site (seed_hmgcr_k562gw_pairs.tsv)
aar2_lab = "AAR2_-_34824434.23-P1P2|AAR2_+_34824488.23-P1P2"
ja = set(lab[(lab.dataset == "Jurkat") & lab.value.str.startswith("AAR2")].value)
assert ja == {aar2_lab}, ja
pie["jurkat_aar2_same_pair_as_k562_gw"] = True
N["pie"] = pie

# ---------------------------------------------------------------- seed scans (03_seed_hmgcr.py)
st = pd.read_csv(R / "seed_hmgcr_tmsb10.tsv", sep="\t")
ga = st[(st.library == "hCRISPRi-v2") & (st.spacer == "GGCCCTGGGACCGAGAAGAG")].iloc[0]
gb = st[(st.library == "hCRISPRi-v2") & (st.spacer == "GGCTGGGGCGCGGGAGACCG")].iloc[0]
free = st[st.library != "hCRISPRi-v2"]
site = pd.read_csv(R / "seed_hmgcr_site.tsv", sep="\t").set_index("label")
cal = pd.read_csv(R / "seed_hmgcr_calibration.tsv", sep="\t")
N["seed"] = dict(guideA_seed=int(ga.seed_len), guideA_mm=int(ga.mm_20), guideA_rel=int(ga.rel), guideA_pam=ga.PAM,
                 guideA_proto_start=int(site.loc["HMGCR site", "proto_start"]), guideA_proto_end=int(site.loc["HMGCR site", "proto_end"]) + 3, guideA_proto_end_nopam=int(site.loc["HMGCR site", "proto_end"]),
                 hmgcr_tss=int(site.loc["HMGCR site", "tss"]), guideB_best_seed=int(gb.seed_len),
                 seedfree_max_seed=int(free.seed_len.max()), seedfree_n_spacers=int(free.spacer.nunique()),
                 tlk1A_seed=int(site.loc["TLK1 guide A", "seed_len"]), tlk1A_mm=int(site.loc["TLK1 guide A", "mm_20"]),
                 aar2B_seed=int(site.loc["AAR2 guide B", "seed_len"]), aar2B_mm=int(site.loc["AAR2 guide B", "mm_20"]),
                 calib_n_guides=int(cal.spacer_id.nunique()), calib_n_library=int(cal.n_library_spacers.iloc[0]))
kp = pd.read_csv(R / "seed_hmgcr_k562gw_pairs.tsv", sep="\t")
N["seed"]["hmgcr_self_seed"] = int(kp[kp.gene == "HMGCR"].seed_len.min())
N["seed"]["seedfree_min_seed"] = int(free.seed_len.min())
sc = pd.read_csv(R / "seed_hmgcr_cd4.tsv", sep="\t").set_index("guide")
N["seed"]["focus"] = {g: dict(seed=int(sc.loc[g, "seed_len"]), mm=int(sc.loc[g, "mm_20"]), rel=int(sc.loc[g, "rel"]),
                              pam=sc.loc[g, "PAM"]) for g in sc.index}

# ---------------------------------------------------------------- K562 genome-wide, same site (04_gwps_site.py)
g = pd.read_csv(R / "gwps_site_summary.tsv", sep="\t").set_index("key").value
N["gwps"] = dict(n_perturbations=int(g["n_perturbations"]), n_nonself=int(g["n_nonself"]), n_ntc=int(g["n_ntc"]),
                 pct1=r(g["pct1_threshold"], 3), same_n=int(g["same site_n"]), same_below=int(g["same site_below_pct1"]),
                 else_n=int(g["elsewhere_n"]), else_below=int(g["elsewhere_below_pct1"]),
                 binom_p=float(f"{g['same_site_binom_p_vs_1pct']:.0e}"), fisher_p=float(f"{g['same_vs_elsewhere_fisher_p']:.0e}"),
                 none_below=int(g["none_below_pct1"]), none_n=int(g["none_n"]))
for t in ["TMSB10", "TLK1", "AAR2", "TMEM129", "KIAA2013"]:
    N["gwps"][t] = dict(hmgcr=r(g[f"{t}:HMGCR"]), rank=int(g[f"{t}:HMGCR_rank_nonself"]))
N["gwps"]["TMSB10"].update(self=r(g["TMSB10:TMSB10"]), hmgcs1=r(g["TMSB10:HMGCS1"]), csde1=r(g["TMSB10:CSDE1"]),
                           csde1_pct=r(100 * g["TMSB10:CSDE1_pct"], 2))
N["gwps"]["TLK1"].update(hmgcs1=r(g["TLK1:HMGCS1"]), insig1=r(g["TLK1:INSIG1"]))
N["gwps"]["AAR2"].update(hmgcs1=r(g["AAR2:HMGCS1"]), insig1=r(g["AAR2:INSIG1"]), sterol_median=r(g["AAR2:sterol_median"]))
N["gwps"]["hmgcr_self"] = r(g["HMGCR:HMGCR"])

# ---------------------------------------------------------------- seed-free TMSB10 guides
fe = pd.read_csv(R / "feng_focus.tsv", sep="\t")
fn = pd.read_csv(R / "feng_hmgcr_null.tsv", sep="\t").iloc[0]
ft = fe[fe.Target == "TMSB10"].sort_values("TMSB10")
fh = fe[fe.Target == "HMGCR"].sort_values("HMGCR")
N["hipsc"] = dict(tmsb10=[r(x) for x in ft.TMSB10], hmgcr=[r(x) for x in ft.HMGCR], null_sd=r(fn.sd, 3),
                  n_guides=int(fn.n_guides), self=[r(x) for x in fh.HMGCR], n_tmsb10_guides=int(len(ft)))
cd = pd.read_csv(R / "cd4_focus.tsv", sep="\t")
ct = cd[cd.target == "TMSB10"]
ch = cd[cd.target == "HMGCR"]
N["cd4"] = dict(hmgcr_min=r(ct.HMGCR.min()), hmgcr_max=r(ct.HMGCR.max()), tmsb10_min=r(ct.TMSB10.min()),
                tmsb10_max=r(ct.TMSB10.max()), z_min=r(ct.HMGCR_z.min()), z_max=r(ct.HMGCR_z.max()),
                n_contrasts=int(len(ct)), cells_min=int(ct.cells.min()), cells_max=int(ct.cells.max()),
                self_min=r(ch.HMGCR.min()), self_max=r(ch.HMGCR.max()), self_cells_max=int(ch.cells.max()),
                n_below_null5=int((ct.HMGCR_null_frac_le < 0.05).sum()),
                trabd2a_min=r(ct.TRABD2A.min()), trabd2a_max=r(ct.TRABD2A.max()))
ctr = cd[cd.target == "TRABD2A"]
N["cd4"].update(trabd2a_self_hmgcr_min=r(ctr.HMGCR.min()), trabd2a_self_hmgcr_max=r(ctr.HMGCR.max()))
for gname in ["AAR2-1", "AAR2-2", "CLIP1-2", "TLK1-2"]:
    x = cd[cd.guide == gname]
    N["cd4"][gname] = dict(hmgcr=[r(v) for v in x.HMGCR], cells=[int(v) for v in x.cells], condition=list(x.condition))
cag = cd[cd.guide.isin(["TLK1-2", "AAR2-1"])]   # guides seeding the +107 sequence beside the CAG PAM at +110
N["cd4"].update(cag110_hmgcr_min=r(cag.HMGCR.min()), cag110_hmgcr_max=r(cag.HMGCR.max()))
br = pd.read_csv(R / "bradu_focus.tsv", sep="\t").set_index("unit")
N["bradu"] = dict(pooled=r(br.loc["TMSB10 (all guides)", "HMGCR"]), pooled_cells=int(br.loc["TMSB10 (all guides)", "n_cells"]),
                  pooled_hmgcs1=r(br.loc["TMSB10 (all guides)", "HMGCS1"]),
                  pooled_tmsb10=r(br.loc["TMSB10 (all guides)", "TMSB10"]),
                  pooled_p=r(br.loc["TMSB10 (all guides)", "HMGCR_null_frac_le"], 3),
                  g0=r(br.loc["TMSB10g0", "HMGCR"]), g0_cells=int(br.loc["TMSB10g0", "n_cells"]), g0_tmsb10=r(br.loc["TMSB10g0", "TMSB10"]),
                  g1=r(br.loc["TMSB10g1", "HMGCR"]), g1_cells=int(br.loc["TMSB10g1", "n_cells"]), g1_tmsb10=r(br.loc["TMSB10g1", "TMSB10"]),
                  g2_cells=int(br.loc["TMSB10g2", "n_cells"]),
                  srebf2=r(br.loc["SREBF2 (all guides)", "HMGCR"]), srebf2_hmgcs1=r(br.loc["SREBF2 (all guides)", "HMGCS1"]),
                  mbtps1=r(br.loc["MBTPS1 (all guides)", "HMGCR"]), mbtps2=r(br.loc["MBTPS2 (all guides)", "HMGCR"]),
                  scap=r(br.loc["SCAP (all guides)", "HMGCR"]),
                  aar2g2=r(br.loc["AAR2g2", "HMGCR"]), aar2g2_cells=int(br.loc["AAR2g2", "n_cells"]),
                  aar2g2_hmgcs1=r(br.loc["AAR2g2", "HMGCS1"]), aar2g2_p=r(br.loc["AAR2g2", "HMGCR_null_frac_le"], 3),
                  aar2g1=r(br.loc["AAR2g1", "HMGCR"]), aar2g1_cells=int(br.loc["AAR2g1", "n_cells"]),
                  pooled_sterol=r(br.loc["TMSB10 (all guides)", "sterol_median"]),
                  srebf2_sterol=r(br.loc["SREBF2 (all guides)", "sterol_median"]))

# ---------------------------------------------------------------- same pair elsewhere: Jurkat and HCT116
ju = pd.read_csv(R / "jurkat_focus.tsv", sep="\t").set_index(["group", "feature"])
N["jurkat"] = dict(hmgcr=r(ju.loc[("TMSB10", "HMGCR"), "log2_obs_exp"]), cells=int(ju.loc[("TMSB10", "HMGCR"), "n_cells"]),
                   null_sd=r(ju.loc[("TMSB10", "HMGCR"), "null_sd"]), tmsb10=r(ju.loc[("TMSB10", "TMSB10"), "log2_obs_exp"]),
                   hmgcs1=r(ju.loc[("TMSB10", "HMGCS1"), "log2_obs_exp"]), ldlr=r(ju.loc[("TMSB10", "LDLR"), "log2_obs_exp"]),
                   self=r(ju.loc[("HMGCR", "HMGCR"), "log2_obs_exp"]), self_cells=int(ju.loc[("HMGCR", "HMGCR"), "n_cells"]),
                   aar2=r(ju.loc[("AAR2", "HMGCR"), "log2_obs_exp"]), aar2_cells=int(ju.loc[("AAR2", "HMGCR"), "n_cells"]))
xa = pd.read_csv(R / "xaira_focus.tsv", sep="\t")


def xv(tg, feat, col="log2_obs_exp"):
    return xa[(xa.gene_target == tg) & (xa.feature == feat)][col].iloc[0]


N["hct116"] = dict(hmgcr=r(xv("TMSB10", "HMGCR")), cells=int(xv("TMSB10", "HMGCR", "n_cells")),
                   null_sd=r(xv("TMSB10", "HMGCR", "null_sd")), pct=r(100 * xv("TMSB10", "HMGCR", "percentile_all"), 0),
                   n_perturbations=int(xv("TMSB10", "HMGCR", "n_perturbations")), tmsb10=r(xv("TMSB10", "TMSB10")),
                   self=r(xv("HMGCR", "HMGCR")), self_rank=int(xv("HMGCR", "HMGCR", "rank_all")),
                   csde1=r(xv("TMSB10", "CSDE1")), aar2=r(xv("AAR2", "HMGCR")), tlk1=r(xv("TLK1", "HMGCR")),
                   tmem129=r(xv("TMEM129", "HMGCR")), tmem129_self=r(xv("TMEM129", "TMEM129")),
                   kiaa2013=r(xv("KIAA2013", "HMGCR")), pct1=r(xv("TMSB10", "HMGCR", "pct1_threshold")),
                   same_site_below=int(sum(xv(t, "HMGCR", "percentile_all") <= 0.01 for t in ["TLK1", "AAR2", "TMEM129", "KIAA2013"])),
                   tmsb10_rank=int(xv("TMSB10", "TMSB10", "rank_all")), hmgcs1=r(xv("TMSB10", "HMGCS1")),
                   ldlr=r(xv("TMSB10", "LDLR")), sqle=r(xv("TMSB10", "SQLE")),
                   hmgcs1_pct=r(100 * xv("TMSB10", "HMGCS1", "percentile_all"), 1))

# ---------------------------------------------------------------- genome-wide test (06_generalise.py)
for mode in ["k562", "hct116"]:
    s = pd.read_csv(R / f"gen_{mode}_summary.tsv", sep="\t", header=None, index_col=0)[1]
    t = pd.read_csv(R / f"gen_{mode}_strata.tsv", sep="\t")
    d = dict(window_n=int(s.window_n), window_k=int(s.window_k_pct1), window_pct=r(100 * float(s.window_rate), 1),
             control_n=int(s.control_n), control_k=int(s.control_k_pct1), control_pct=r(100 * float(s.control_rate), 1),
             ratio=r(s.rate_ratio, 1), fisher_p=float(f"{float(s.fisher_p_window_vs_control):.0e}"),
             expected=int(round(float(s.expected_at_control_rate))), excess=int(round(float(s.excess))),
             hit_perturbations=int(s.window_hit_perturbations), hit_genes=int(s.window_hit_genes),
             n_perturbations=int(s.n_perturbations), n_genes=int(s.n_genes))
    sl = t[t.stratum == "seed length"]
    for pam in ["NGG", "NAG"]:
        for b in sl.bin.unique():
            row = sl[(sl.PAM == pam) & (sl.bin == b)].iloc[0]
            d[f"len_{b}_{pam}_pct"] = r(100 * row.rate_pct1, 1)
            d[f"len_{b}_{pam}_n"] = int(row.n_pairs)
    po = t[t.stratum == "position"]
    for b in po.bin:
        d[f"pos_{b}_pct"] = r(100 * po[po.bin == b].rate_pct1.iloc[0], 1)
    if "hits_in_hartman_candidates" in s.index:
        d.update(in_hartman=int(s.hits_in_hartman_candidates), phenocopy=int(s.phenocopy_hits_r03),
                 phenocopy_not_hartman=int(s.phenocopy_hits_r03_not_in_hartman), phenocopy_evaluable=int(s.phenocopy_evaluable))
    N[f"gen_{mode}"] = d
rb = pd.read_csv(R / "gen_k562_robustness.tsv", sep="\t").set_index("key").value
N["gen_k562"].update(weak_window_pct=r(100 * rb.weak_window_k / rb.weak_window_n, 1),
                     weak_control_pct=r(100 * rb.weak_control_k / rb.weak_control_n, 1),
                     paired_n=int(rb.paired_n), paired_lower=int(rb.paired_window_lower),
                     paired_p=float(f"{rb.paired_wilcoxon_p:.0e}"))
w = pd.read_csv(R / "gen_k562_window_tuples.tsv", sep="\t")
hit = w[w.pct <= 0.01]
N["gen_k562"]["tmsb10_hmgcr_in_hits"] = bool(((hit.tgt_sym == "TMSB10") & (hit.off_sym == "HMGCR")).any())
sterol = ["HMGCR", "HMGCS1", "CYP51A1", "GGPS1", "RNF145", "OSBP", "MBTPS2", "FDFT1", "SQLE", "LSS", "MVD", "MVK", "IDI1",
          "FDPS", "DHCR7", "DHCR24", "SC5D", "MSMO1", "NSDHL", "HSD17B7", "INSIG1", "LDLR", "SCAP", "SREBF2"]
N["gen_k562"]["sterol_offtargets"] = sorted(set(hit[hit.off_sym.isin(sterol)].off_sym))

# ---------------------------------------------------------------- guide A's other seeds (14_guideA_seeds.py)
ga2 = pd.read_csv(R / "guideA_seeds.tsv", sep="\t")
c = ga2[(ga2.gene == "CSDE1") & (ga2.guide == "A")].iloc[0]
N["csde1"] = dict(seed=int(c.seed_len), mm=int(c.mm_20), rel=int(c.rel), pam=c.PAM,
                  H1=r(c["H1:log2fc"]), K562=r(c["K562 essential:log2fc"]), RPE1=r(c["RPE1:log2fc"]), HepG2=r(c["HepG2:log2fc"]),
                  gw=r(c["K562 genome-wide:log2"]), hct116=r(c["HCT116:log2"]), hct116_pct=r(100 * c["HCT116:percentile"], 1))
for ds, key in [("H1", "H1"), ("K562 essential", "K562"), ("RPE1", "RPE1"), ("HepG2", "HepG2")]:
    N["csde1"][f"{key}_rank"] = pie[ds]["csde1_under_tmsb10_rank"]
    N["csde1"][f"{key}_n"] = pie[ds]["n_targets"]
N["csde1"]["gw_pct"] = N["gwps"]["TMSB10"]["csde1_pct"]
cs = pd.read_csv(R / "csde1_site_pairs.tsv", sep="\t").set_index("pair_gene")
N["csde1"]["site_pairs"] = {g: dict(seed=int(cs.loc[g, "seed_len"]), rel=int(cs.loc[g, "rel"]), gw=r(cs.loc[g, "gw_csde1"]),
                                    gw_pct=r(100 * cs.loc[g, "gw_csde1_pct"], 1)) for g in cs.index}

(A / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
