"""Step 10. An inventory of CD8α in spleen and blood, labelled as an estimate (arithmetic on
measured ratios, not a pharmacokinetic simulation).

The littoral pool is expressed in units of the CD8α on all splenic CD8 T cells (rho), from five measurements:
  - protein in situ (step 9, MIBI-TOF, one donor): CD8α signal on CD3-negative CD45-low cells over that on CD3+ cells
    (conservative), and on all CD3-negative cells over CD3+ cells (inclusive);
  - mRNA without dissociation (step 7, GTEx v10): the STAB2 term over the CD8B term within spleen (lower bound, because
    noise in STAB2 attenuates it), and the excess over the CD8B term in the blood-calibrated model (upper bound,
    because the excess also holds any other CD8A not explained by CD8B and KLRF1);
  - mRNA after dissociation (steps 3 and 8, Tabula Sapiens and HPA): littoral over CD8 T-cell share of CD8A reads
    (lower bounds, because dissociation recovers few endothelial cells).
It is then expressed in units of the CD8α on all circulating CD8 T cells by multiplying by the ratio of splenic to
blood T cells in the reference adult man of Sender et al. 2023 (Dataset S2, sheet cell_type_densities: spleen T cells
1.135741e11, blood T cells 7.881499e9; the CD8 fraction of T cells is assumed equal in spleen and blood).
The pool is also expressed against all CD8 T cells of the body (rho x spleen T / total
T, total T cells 4.678386e11, Dataset S2 sheet numbers_by_cell_type, reference man). The STAB2-term estimate is kept in
the table but labelled non-specific, because STAB2's share does not beat expression-matched genes (step 7b); it is left
out of every reported range and of Fig. 1F. Splenic blood flow is not part of the estimate: it counts binding sites.
Assumption stated in the bet: CD8α protein per unit CD8A signal is similar in littoral cells and T cells (step 9
measures it directly in one donor: per-cell CD8 signal of CD3-negative CD8+ cells relative to CD3+CD8+ cells).

Outputs (results/): inventory.tsv, inventory_numbers.json
"""
import json

import pandas as pd

from common import RES, write_json, write_tsv

SPLEEN_T = 1.135741e11   # Sender et al. 2023, Dataset S2, reference man, spleen T cells
BLOOD_T = 7.881499e9     # Sender et al. 2023, Dataset S2, reference man, blood T cells
SENDER_SPLEEN_T_UNC = 1.343124   # multiplicative uncertainty given for the spleen T-cell estimate
BODY_T = 4.678386e11     # Sender et al. 2023, Dataset S2, sheet numbers_by_cell_type, reference man, all T cells


def load(name):
    return json.loads((RES / name).read_text())


def main():
    mibi, gs, ts, hpa = (load(f) for f in ["mibi_numbers.json", "gtex_share_numbers.json", "ts_numbers.json",
                                           "hpa_share_numbers.json"])
    s_cd3neg = mibi["spleen_share_cd3neg_median"]
    s_cd45low = mibi["spleen_share_cd3neg_cd45low_median"]
    rows = [
        ("protein in situ, CD3-negative CD45-low (MIBI-TOF)", "protein", s_cd45low / (1 - s_cd3neg), "central"),
        ("protein in situ, all CD3-negative (MIBI-TOF)", "protein", s_cd3neg / (1 - s_cd3neg), "central"),
        ("mRNA bulk, STAB2 term within spleen (GTEx)", "mRNA", gs["lc_over_t"], "non-specific, not used"),
        ("mRNA bulk, excess over blood calibration (GTEx)", "mRNA", gs["calib_excess_over_t"], "upper bound"),
        ("mRNA dissociated, read share (Tabula Sapiens)", "mRNA", ts["umi_share_lc"] / ts["umi_share_cd8t"],
         "lower bound"),
        ("mRNA dissociated, read share (HPA)", "mRNA", hpa["lc_over_cd8t_reads"], "lower bound"),
    ]
    tab = pd.DataFrame(rows, columns=["estimate", "kind", "rho_lc_over_spleen_cd8t", "role"])
    ratio = SPLEEN_T / BLOOD_T
    tab["lc_over_blood_cd8t"] = tab["rho_lc_over_spleen_cd8t"] * ratio
    # Littoral share of all CD8α on littoral cells, splenic CD8 T cells and blood CD8 T cells.
    tab["lc_share_spleen_plus_blood"] = tab["lc_over_blood_cd8t"] / (tab["lc_over_blood_cd8t"] + ratio + 1)
    # Littoral CD8α against the CD8α on all CD8 T cells of the body (same CD8 fraction of T cells assumed everywhere).
    tab["lc_over_body_cd8t"] = tab["rho_lc_over_spleen_cd8t"] * SPLEEN_T / BODY_T
    write_tsv(tab, RES / "inventory.tsv")
    used = tab[tab["role"] != "non-specific, not used"].reset_index(drop=True)
    prot = used[used["kind"] == "protein"]
    out = {
        "spleen_t": SPLEEN_T, "blood_t": BLOOD_T, "spleen_over_blood_t": ratio,
        "spleen_over_blood_t_lo": ratio / SENDER_SPLEEN_T_UNC, "spleen_over_blood_t_hi": ratio * SENDER_SPLEEN_T_UNC,
        "body_t": BODY_T, "body_over_blood_t": BODY_T / BLOOD_T, "blood_t_frac_of_body": BLOOD_T / BODY_T,
        "rho_min": float(used["rho_lc_over_spleen_cd8t"].min()), "rho_max": float(used["rho_lc_over_spleen_cd8t"].max()),
        "lc_over_body_min": float(used["lc_over_body_cd8t"].min()), "lc_over_body_max": float(used["lc_over_body_cd8t"].max()),
        "lc_over_body_protein_min": float(prot["lc_over_body_cd8t"].min()),
        "lc_over_body_protein_max": float(prot["lc_over_body_cd8t"].max()),
        "lc_over_blood_stab2_nonspecific": float(tab.loc[2, "lc_over_blood_cd8t"]),
        "rho_protein_cd45low": float(tab.loc[0, "rho_lc_over_spleen_cd8t"]),
        "rho_protein_cd3neg": float(tab.loc[1, "rho_lc_over_spleen_cd8t"]),
        "lc_over_blood_min": float(used["lc_over_blood_cd8t"].min()),
        "lc_over_blood_max": float(used["lc_over_blood_cd8t"].max()),
        "lc_over_blood_protein_cd45low": float(tab.loc[0, "lc_over_blood_cd8t"]),
        "lc_over_blood_protein_cd3neg": float(tab.loc[1, "lc_over_blood_cd8t"]),
        "lc_over_blood_min_lowratio": float(used["rho_lc_over_spleen_cd8t"].min() * ratio / SENDER_SPLEEN_T_UNC),
        "lc_share_min": float(used["lc_share_spleen_plus_blood"].min()),
        "lc_share_max": float(used["lc_share_spleen_plus_blood"].max()),
        "lc_share_protein_cd45low": float(tab.loc[0, "lc_share_spleen_plus_blood"]),
        "lc_share_protein_cd3neg": float(tab.loc[1, "lc_share_spleen_plus_blood"]),
        "per_cell_protein_ratio_spleen": mibi["spleen_cd8_per_cell_ratio_median"],
    }
    write_json(RES / "inventory_numbers.json", out)
    print(tab.to_string())
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
