"""Step 3: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, GENOTYPES, RES  # noqa: E402


def t(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, d=3):
    return round(float(x), d)


N = {}

# ------------------------------------------------------------------ pull-downs
g = t("pulldown_genotypes.tsv")
pd_ = {}
for gene, sub in g.groupby("gene"):
    sub = sub.set_index("genotype")
    e = {geno: {"runs": int(sub.loc[geno, "n_runs"]), "signal": int(sub.loc[geno, "signal"]),
                "count_ge2": int(sub.loc[geno, "count_ge2"]), "high": int(sub.loc[geno, "high"])} for geno in GENOTYPES}
    intact = sub.loc[["wt", "TMTC2"]].sum(numeric_only=True)
    defic = sub.loc[["TMTC3", "TMTC2_3", "TMTC1_4"]].sum(numeric_only=True)
    e["intact"] = {k: int(intact[c]) for k, c in [("runs", "n_runs"), ("signal", "signal"), ("count_ge2", "count_ge2"),
                                                   ("high", "high")]}
    e["deficient"] = {k: int(defic[c]) for k, c in [("runs", "n_runs"), ("signal", "signal"),
                                                     ("count_ge2", "count_ge2"), ("high", "high")]}
    pd_[gene] = e
N["pulldown"] = pd_
N["pulldown_runs"] = int(g[g.gene == "MANBAL"].n_runs.sum())
fl = t("pulldown_flags.tsv").set_index("gene")
N["pulldown_flags"] = {k: {"with_signal": int(v.deficient_runs_with_signal), "peak_found": int(v.peak_found),
                           "high": int(v.high)} for k, v in fl.iterrows()}

rk = t("pulldown_ranks.tsv")
N["pulldown_ranks"] = {f"{x.metric}_{x.set}": {"n": int(x.n), "manbal": r(x.manbal), "rank": int(x["rank"]),
                                               "next_gene": x.next_gene, "next": r(x.next_value),
                                               "pct": r(100 * x["rank"] / x.n, 1)} for _, x in rk.iterrows()}
prot = t("pulldown_proteins.tsv")
N["pulldown_proteins"] = {"n_all": len(prot), "n_robust": int(prot.robust.sum())}
top = prot.head(4)
N["pulldown_top_losers"] = {x.gene: {"loss": r(x.loss_any_signal), "frac_TMTC2_pct": r(100 * x.frac_TMTC2, 0),
                                     "frac_wt_pct": r(100 * x.frac_wt, 0)} for _, x in top.iterrows()}
pat = t("pulldown_patterns.tsv")
N["clone_patterns"] = {"n_patterns": len(pat), "tmtc3_pattern_n": int(pat[pat.tmtc3_pattern].n_proteins.iloc[0]),
                       "tmtc3_pattern_proteins": pat[pat.tmtc3_pattern].proteins.iloc[0],
                       "other_patterns_total": int(pat[~pat.tmtc3_pattern].n_proteins.sum())}
ex = t("pulldown_extractants.tsv")
N["extractants"] = {"n": len(ex), "deficient_signal_max": int(ex.deficient_signal.max()),
                    "deficient_runs_min": int(ex.deficient_runs.min()), "deficient_runs_max": int(ex.deficient_runs.max()),
                    "intact_signal_min": int(ex.intact_signal.min()),
                    "intact_runs": int(ex.intact_runs.iloc[0])}
wc = t("xie_wholecell.tsv").iloc[0]
N["xie_wholecell"] = {"proteins": int(wc.proteins), "manbal_rows": int(wc.manbal_rows), "tmtc3_rows": int(wc.tmtc3_rows)}

# ------------------------------------------------------------------ co-abundance
c = t("coabundance_ranks.tsv")
co = {}
for _, x in c.iterrows():
    key = f"{x.dataset} {x.kind}".replace(" ", "_")
    e = {"kind": x.kind, "n_samples": int(x.n_samples)}
    if pd.notna(x.tmtc3_rank):
        e.update(r=r(x.r), r2=r(x.r, 2), n_pairs=int(x.n_pairs), rank=int(x.tmtc3_rank), n_candidates=int(x.n_candidates),
                 pct=r(x.pct, 2), reverse_rank=int(x.manbal_rank_for_tmtc3), next_partner=x.next_partner,
                 next_r=r(x.next_r))
    if pd.notna(x.get("control_rank")):
        e.update(control_rank=int(x.control_rank), control_n=int(x.control_n), control_pass=bool(x.control_pass))
    co[key] = e
N["coabundance"] = co
tum = c[c.group == "cptac_tumor"]
adj = c[(c.group == "cptac_adjacent") & c.tmtc3_rank.notna()]
N["cptac_summary"] = {"n_tumor_cohorts": len(tum), "rank1": int((tum.tmtc3_rank == 1).sum()),
                      "top1pct": int((tum.pct <= 1).sum()), "top5pct": int((tum.pct <= 5).sum()),
                      "worst_tumor_pct": r(tum.pct.max(), 1),
                      "n_adjacent_tested": len(adj), "n_adjacent_small": int(((c.group == "cptac_adjacent") &
                                                                               c.tmtc3_rank.isna()).sum()),
                      "adjacent_top1pct": int((adj.pct <= 1).sum()), "adjacent_outside10pct": int((adj.pct > 10).sum()),
                      "tumor_r_min": r(tum.r.min(), 2), "tumor_r_max": r(tum.r.max(), 2)}
# Spearman sensitivity in the CPTAC tumor cohorts
N["cptac_spearman"] = {"rank1": int((tum.tmtc3_rank_spearman == 1).sum()),
                       "top1pct": int((100 * tum.tmtc3_rank_spearman / tum.n_candidates <= 1).sum()),
                       "LUAD_rank": int(tum.loc[tum.dataset == "CPTAC LUAD", "tmtc3_rank_spearman"].iloc[0])}
ccle = t("ccle_partners.tsv")
N["ccle_partners"] = {"n": len(ccle), "second": ccle.gene.iloc[1], "second_r": r(ccle.r.iloc[1]),
                      "below_minus_0p6": int((ccle.r < -0.6).sum()), "r_min": r(ccle.r.min(), 2)}
cpair = t("ccle_pair.tsv")
N["ccle_pair"] = {"n_samples": len(cpair),
                  "n_cell_lines": int(cpair["sample"].str.replace(r"_TenPx\d+$", "", regex=True).nunique())}
nb = t("ccle_no_blood.tsv").iloc[0]
N["ccle_no_blood"] = {"n_blood_samples": int(nb.n_blood_samples_with_both), "n_pairs": int(nb.n_pairs), "r": r(nb.r, 2),
                      "tmtc3_rank": int(nb.tmtc3_rank), "n_candidates": int(nb.n_candidates),
                      "next_partner": nb.next_partner, "next_r": r(nb.next_r, 2)}
it = t("pulldown_intensity.tsv").set_index("gene")
N["pulldown_intensity"] = {"manbal_rank_from_faintest": int(it.loc["MANBAL", "rank_from_faintest"]),
                           "n_robust": int(it.loc["MANBAL", "n_robust"])}

# ------------------------------------------------------------------ context
u = t("context_uniprot.tsv").iloc[0]
N["manbal_protein"] = {"length": int(u.length), "n_tm": int(u.n_transmembrane), "tm_start": int(u.tm_start),
                       "tm_end": int(u.tm_end)}
oc = t("context_opencell.tsv")
N["opencell"] = {"baits_recovering_both": sorted(set(oc[oc.interactor_gene_name == "MANBAL"].target_gene_name) &
                                                set(oc[oc.interactor_gene_name == "TMTC3"].target_gene_name))}
h = t("context_hpa.tsv").set_index("Gene name")
N["hpa"] = {g: {"main": x["Main location"], "additional": x["Additional location"] if pd.notna(x["Additional location"])
                else "", "reliability": x.Reliability} for g, x in h.iterrows()}

out = A / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N["cptac_summary"]), json.dumps(N["pulldown_ranks"]["any_signal_robust"]))
