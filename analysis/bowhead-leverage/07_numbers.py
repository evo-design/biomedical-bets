"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd

from common import HERE, RES

ts = json.load(open(RES / "tree_summary.json"))
sc = json.load(open(RES / "scan_summary.json"))
sg = json.load(open(RES / "singletons_summary.json"))
rc = json.load(open(RES / "rawcheck_summary.json"))
runs = pd.read_csv(RES / "runs_table.tsv", sep="\t")
models = pd.read_csv(RES / "published_models.tsv", sep="\t")
hsps = pd.read_csv(RES / "published_hsps.tsv", sep="\t")
lev = pd.read_csv(RES / "singletons_leverage.tsv", sep="\t").set_index("species")


def pct(a, b, d=0):
    return round(100 * a / b, d) if d else int(round(100 * a / b))


n = {}
n["panel"] = dict(n_species=ts["n_species"], n_other_proteomes=ts["n_species"] - 2, n_long_lived=ts["n_high"], n_short_lived=ts["n_low"],
                  lr_bowhead=round(ts["lr_bowhead"], 2), lr_right_whale=round(ts["lr_right_whale"], 2),
                  terminal_branch=round(ts["terminal_bowhead"], 4), anage_mammals=ts["anage_n_mammals"],
                  thresholds=dict(p=1e-4, long_lived_lr=0.25, short_lived_lr=-0.09, min_valid=30, min_groups=2,
                                  flank=7, gap_window=3, min_present=8, n_perm=200))
n["scan"] = dict(
    ntests=sc["ntests"], n_p1e4=sc["n_p1e4"], LL=sc["LL"], SL=sc["SL"], LL_with_bowhead=sc["LL_with_bowhead"],
    LL_with_bowhead_pct=pct(sc["LL_with_bowhead"], sc["LL"], 1), LL_without_bowhead=sc["LL"] - sc["LL_with_bowhead"],
    SL_with_right_whale=sc["SL_with_right_whale"], SL_with_right_whale_pct=pct(sc["SL_with_right_whale"], sc["SL"], 1),
    SL_with_bowhead=sc["SL_with_bowhead"], LL_classB=sc["LL_classB"], LL_classB_with_bowhead=sc["LL_classB_with_bowhead"],
    LL_bowhead_with_right_whale=sc["LL_bowhead_with_right_whale"],
    LL_bowhead_doubleton_pct=pct(sc["LL_bowhead_doubletons"], sc["LL_with_bowhead"]))
nb, ne = sc["nobow"], sc["noEgl"]
nh = runs.set_index("run").loc["no_Homo_sapiens"]
n["leave_out"] = dict(
    nobow_p1e4=int(nb["n_p1e4"]), nobow_LL=int(nb["LL"]), nobow_SL=int(nb["SL"]), nobow_LL_with_human=int(nb["LL_with_human"]),
    nobow_LL_classB=int(nb["LL_classB"]), nobow_removed_pct=round(100 * nb["p1e4_removed_frac"], 1),
    noEgl_p1e4=int(ne["n_p1e4"]), noEgl_LL=int(ne["LL"]), noEgl_SL=int(ne["SL"]), noEgl_LL_with_bowhead=int(ne["LL_with_bowhead"]),
    noEgl_removed_pct=round(100 * ne["p1e4_removed_frac"], 1),
    removed_pct_range=[int(round(100 * min(nb["p1e4_removed_frac"], ne["p1e4_removed_frac"]))),
                       int(round(100 * max(nb["p1e4_removed_frac"], ne["p1e4_removed_frac"])))],
    nobow_nohuman_LL=int(sc["nobow_nohuman"]["LL"]), n_single_species=sc["n_single_species_runs"],
    next_species=sc["next_species"], next_species_LL_removed=sc["next_species_LL_removed"],
    next_species_lr=round(sc["next_species_LR"], 2),
    LL_removed_bowhead=sc["LL"] - int(nb["LL"]), LL_removed_right_whale=sc["LL"] - int(ne["LL"]),
    nohuman_LL=int(nh.LL), nohuman_LL_with_bowhead=int(nh.LL_with_bowhead), nohuman_LL_added=int(nh.LL) - sc["LL"],
    n_leave_out_species=int(runs.run.str.startswith("no_").sum()) + 2)
pf, eq = sc["proxyfull"], sc["equal"]
n["tree_variants"] = dict(proxyfull_LL=int(pf["LL"]), proxyfull_LL_with_bowhead=int(pf["LL_with_bowhead"]),
                          proxyfull_LL_with_bowhead_pct=pct(pf["LL_with_bowhead"], pf["LL"]),
                          equal_LL=int(eq["LL"]), equal_LL_with_bowhead=int(eq["LL_with_bowhead"]),
                          equal_top_carriers=sc["equal_top_carriers"])
pm = sc["perm"]
n["permulation"] = dict(n=pm["n"], LL_mean=int(round(pm["LL_mean"])), LL_frac_ge_obs_pct=int(round(100 * pm["LL_frac_ge_obs"])),
                        SL_mean=int(round(pm["SL_mean"])), SL_frac_ge_obs_pct=int(round(100 * pm["SL_frac_ge_obs"])),
                        p1e4_mean=int(round(pm["p1e4_mean"])), p1e4_frac_ge_obs_pct=int(round(100 * pm["p1e4_frac_ge_obs"])))
n["singletons"] = dict(
    rate_aa_bowhead=round(sg["rate_aa_bowhead"], 4), rate_aa_right_whale=round(sg["rate_aa_right_whale"], 4),
    ratio_aa=round(sg["rate_aa_bowhead"] / sg["rate_aa_right_whale"], 1),
    rate_scan_bowhead=round(sg["rate_scan_bowhead"], 4), rate_scan_right_whale=round(sg["rate_scan_right_whale"], 4),
    ratio_scan=round(sg["rate_scan_bowhead"] / sg["rate_scan_right_whale"], 1), rank_scan_bowhead=sg["rate_scan_bowhead_rank"],
    polarized_bowhead=sg["polarized_bowhead"], polarized_right_whale=sg["polarized_right_whale"],
    polarized_ratio=round(sg["polarized_bowhead"] / sg["polarized_right_whale"], 1),
    leverage_t_bowhead=round(sg["leverage_top"][0][1], 2), leverage_top=sg["leverage_top"][0][0],
    leverage_second=sg["leverage_top"][1][0], leverage_t_second=round(sg["leverage_top"][1][1], 2),
    leverage_t_right_whale=round(lev.loc["Eubalaena_glacialis", "leverage_t"], 2),
    singleton_pgls_beta=round(sg["rate_aa"]["beta_LR"], 2), singleton_pgls_p=float(f'{sg["rate_aa"]["p_LR"]:.1e}'),
    singleton_pgls_p_without_bowhead=round(sg["rate_aa"]["without_bowhead"]["p_LR"], 2),
    singleton_pgls_scan_p=round(sg["rate_scan"]["p_LR"], 2))
n["rawcheck"] = dict(n_bowhead_LL_hits=rc["n_bowhead_LL_hits"], n_sampled=rc["n_sampled"], n_callable=rc["n_callable"],
                     n_real=rc["n_real"], n_real_one_right_whale=rc["n_real_one_right_whale"], n_absent=rc["n_absent"],
                     n_shared=rc["n_shared"], n_encoded=rc["n_real"] + rc["n_real_one_right_whale"] + rc["n_shared"],
                     real_pct=pct(rc["n_real"], rc["n_callable"]), absent_pct=pct(rc["n_absent"], rc["n_callable"]),
                     shared_pct=pct(rc["n_shared"], rc["n_callable"]), window=30, min_hsp=20,
                     right_whale_annotated_X=rc["n_right_whale_annotated_X"])
pub = {}
for (g, p), sub in models.groupby(["gene", "pos"]):
    top = sub.sort_values("bitscore", ascending=False).iloc[0]
    pub[f"{g}_{p}"] = dict(model=top.model, model_residue=top.residue, model_pident=round(top.pident, 1))
for (g, p, gen), sub in hsps.groupby(["gene", "pos", "genome"]):
    pub.setdefault(f"{g}_{p}", {})[f"{gen}_hsps"] = [
        dict(contig=r.contig, qstart=int(r.qstart), qend=int(r.qend), pident=round(r.pident, 1), residue=r.residue)
        for r in sub.sort_values("bitscore", ascending=False).head(6).itertuples()]
n["published"] = pub
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, ensure_ascii=False)
print(json.dumps(n, indent=1, ensure_ascii=False))
