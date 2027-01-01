#!/usr/bin/env python3
"""Step 05: collect every number shown on the page into numbers.json (rounding done here)."""
import json

import numpy as np
import pandas as pd

from lglib import A, RES

S = json.load(open(RES / "scan_summary.json"))
prim = pd.read_csv(RES / "scan_loss_primary.tsv.gz", sep="\t")
ref = pd.read_csv(RES / "refseq_loss_check.tsv", sep="\t")
ctl = pd.read_csv(RES / "controls_loss_calls.tsv", sep="\t")
spk = pd.read_csv(RES / "power_spikein.tsv", sep="\t").set_index("fold")
ul = pd.read_csv(RES / "scan_ul_positive_hits.tsv", sep="\t")
N = {}


def r(x, k=3):
    return float(round(float(x), k))


p, u = S["primary"], S["u1"]
N["species"] = S["n_species"]
N["orders"] = len(S["orders"])
N["genes_tested"] = p["n_genes"]
N["genes_u1"] = u["n_genes"]
N["n_sims"] = S["n_sims"]
N["n_toga_genes"] = S["n_toga_genes"]
N["n_toga_assemblies"] = S["n_toga_assemblies"]
N["lambda"] = r(S["primary_base"]["lam"], 3)
N["mass_slope"] = r(S["slope_mass"], 3)
N["fracL_rho"] = r(S["cov_fracL"]["rho"], 2)
N["fracL_rho_p_exp"] = int(np.floor(np.log10(S["cov_fracL"]["rho_p"])))
N["fracL_rho_p_mant"] = r(S["cov_fracL"]["rho_p"] / 10 ** N["fracL_rho_p_exp"], 1)
# the Spearman test treats species as independent; the phylogenetic regression (mass + share of lost genes) does not
N["fracL_pgls_t"] = r(S["cov_fracL"]["t"], 2)
N["fracL_pgls_p"] = r(S["cov_fracL"]["p"], 3)
N["null_fpr05"] = r(p["null_fpr05"], 4)
N["null_fpr05_pct"] = r(100 * p["null_fpr05"], 2)
N["obs_frac05_pct"] = r(100 * p["obs_frac05"], 1)
N["obs_pos05_pct"] = r(100 * p["obs_pos05"], 1)
N["obs_neg05_pct"] = r(100 * p["obs_neg05"], 1)
for d in ["pos", "neg"]:
    for q in ["05", "10", "25"]:
        N[f"primary_{d}_q{q}"] = p[f"{d}_q{q}"]
        N[f"u1_{d}_q{q}"] = u[f"{d}_q{q}"]
N["primary_pos_minq"] = r(p["pos_minq"], 3)
N["u1_pos_minq"] = r(u["pos_minq"], 3)
top = p["pos_top"][:3]
N["primary_pos_top3"] = [t["symbol"] for t in top]
N["primary_pos_top3_p_min"] = r(min(t["p"] for t in top) * 1e4, 1)  # x 10^-4
N["primary_pos_top3_p_max"] = r(max(t["p"] for t in top) * 1e4, 1)
for v in ["nofracl", "massonly"]:
    N[f"{v}_pos_q25"] = S[v]["pos_q25"]
    N[f"{v}_neg_q10"] = S[v]["neg_q10"]
N["neg_top_tnfrsf6b_q"] = r(prim.loc[prim.symbol == "TNFRSF6B", "q_neg"].iloc[0], 2)

# power
pw = S["power"]
N["pstar_e5"] = r(pw["pstar"] * 1e5, 1)  # x 10^-5
N["mde_median"] = r(pw["mde_fold_median"], 2)
N["mde_q25"] = r(pw["mde_fold_q25"], 2)
N["mde_q75"] = r(pw["mde_fold_q75"], 2)
N["frac_mde_le_125_pct"] = r(100 * pw["frac_mde_le_1.25"], 1)
N["frac_mde_le_15_pct"] = r(100 * pw["frac_mde_le_1.5"], 0)
N["frac_mde_le_2_pct"] = r(100 * pw["frac_mde_le_2.0"], 0)
for f in spk.index:
    N[f"power_{str(f).replace('.', '_')}_pct"] = r(100 * spk.loc[f, "power"], 0)
N["spikein_genes"] = pw["spikein_genes"]
N["spikein_traits"] = pw["spikein_traits"]
if not (spk.tests == pw["spikein_genes"] * pw["spikein_traits"]).all():
    raise SystemExit("power_spikein.tsv test counts do not equal spike-in genes x traits")

# uncertain losses counted as lost
ulS = S["ul"]
N["ul_genes"] = ulS["n_genes"]
N["ul_pos_q05"], N["ul_pos_q10"], N["ul_pos_q25"] = ulS["pos_q05"], ulS["pos_q10"], ulS["pos_q25"]
N["ul_neg_q25"] = ulS["neg_q25"]
N["ul_pos_q10_genes"] = ul[ul.q_pos <= 0.10].symbol.tolist()
# the same scan with the genome-wide share recomputed to count uncertain losses too
ulm = S["ul_matched"]
ulm_hits = pd.read_csv(RES / "scan_ul_matched_positive_hits.tsv", sep="\t")
N["ulm_pos_q10"], N["ulm_pos_q25"], N["ulm_neg_q25"] = ulm["pos_q10"], ulm["pos_q25"], ulm["neg_q25"]
N["ulm_pos_minq"] = r(ulm["pos_minq"], 3)
N["ulm_pos_q25_genes"] = ulm_hits.symbol.tolist()

# RefSeq check of loss calls
chk = {}
for sym, g in ref.groupby("symbol"):
    chk[sym] = dict(called_lost=int(len(g)), refseq_gene=int(g.refseq_gene.sum()), full_length=int(g.full_length_good.sum()),
                    human_len=int(g.human_len.iloc[0]),
                    full_length_species=sorted(g[g.full_length_good].species.tolist()),
                    full_length_lens=sorted(set(int(x) for x in g[g.full_length_good].max_good_len)))
N["refseq_check"] = chk
top10 = prim[prim.t > 0].sort_values("p", kind="mergesort").head(10).symbol.tolist()
N["primary_top10_pos"] = top10
N["primary_top10_contradicted"] = int(sum(chk[g]["full_length"] > 0 for g in top10))
N["ul_q10_contradicted"] = int(sum(chk[g]["full_length"] > 0 for g in N["ul_pos_q10_genes"]))
N["ul_pos_q25_unchecked"] = N["ul_pos_q25"] - len(N["ul_pos_q10_genes"])
N["refseq_genes_checked"] = len(chk)
N["refseq_genes_contradicted"] = int(sum(v["full_length"] > 0 for v in chk.values()))
# the species called lost for the most checked genes, with its assembly contiguity and genome-wide loss share
tsp = pd.read_csv(RES / "trait_species_used.tsv", sep="\t").set_index("Species")
nlost = ref.groupby("species").symbol.nunique().sort_values(ascending=False, kind="mergesort")
top_sp = nlost.index[0]
N["most_called_species"] = top_sp
N["most_called_species_genes"] = int(nlost.iloc[0])
N["most_called_species_refseq_genes"] = int(ref[ref.species == top_sp].refseq_gene.sum())
N["most_called_species_contig_n50_kb"] = int(round(tsp.loc[top_sp, "best_contigN50"] / 1000))
N["most_called_species_fracL_pct"] = r(100 * tsp.loc[top_sp, "fracL"], 1)
N["median_fracL_pct"] = r(100 * tsp.fracL.median(), 1)

# controls
N["tas1r2_lost"], N["tas1r2_called"] = int(ctl.n_lost[0]), int(ctl.n_called[0])
cet = ctl[ctl.control == "ancestral cetacean losses"]
N["cet_pass"], N["cet_n"] = int((cet.frac_lost >= 0.8).sum()), len(cet)
uc = ctl[ctl.gene == "UCP1"].iloc[0]
N["ucp1_cet_lost"], N["ucp1_cet_called"] = int(uc.n_lost), int(uc.n_called)
m = S["marine"]
N["marine_species"], N["marine_n"], N["marine_genes"] = m["n_species"], m["n_marine"], m["n_genes"]
N["pon1_rank"], N["pon1_lost"] = m["pon1_rank"], m["pon1_lost"]
N["pon1_t"] = r(m["pon1_t"], 2)
N["pon1_p_exp"] = int(np.floor(np.log10(m["pon1_p"])))
N["pon1_p_mant"] = r(m["pon1_p"] / 10 ** N["pon1_p_exp"], 1)
N["pon1_n_orders"] = len(m["pon1_orders"].split(","))
N["pon1_top_pct"] = r(100 * m["pon1_rank"] / m["n_genes"], 2)

# whole values for numbers shown in scientific notation
N["sci"] = dict(fracL_rho_p=S["cov_fracL"]["rho_p"], pon1_p=m["pon1_p"], pstar=pw["pstar"],
                top3_p=[t["p"] for t in top])
json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
