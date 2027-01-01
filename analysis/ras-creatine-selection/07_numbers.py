"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"
T = pd.read_csv(RES / "tcga_tests.tsv", sep="\t")
C = pd.read_csv(RES / "cptac_tests.tsv", sep="\t")
Dm = json.load(open(RES / "depmap_tests.json"))
Tr = json.load(open(RES / "trial.json"))
tab = pd.read_csv(RES / "tcga_table.tsv", sep="\t", index_col=0)


def t(subset, gene, adj):
    r = T[(T.subset == subset) & (T.gene == gene) & (T.adjustment == adj)].iloc[0]
    return {"n": int(r.n), "n_ras": int(r.exposed), "r": round(r.r, 3), "p": round(r.p, 2), "r2": round(r.r, 2),
            "lo": round(r.lo, 2), "hi": round(r.hi, 2), "auc": round(r.auc, 3), "auc_p": round(r.auc_p, 2)}


def c(assay, gene, subset):
    r = C[(C.assay == assay) & (C.gene == gene) & (C.subset == subset)].iloc[0]
    return {"n": int(r.n), "n_ras": int(r.n_ras), "n_other": int(r.n_other), "auc": round(r.auc, 3),
            "auc_p": round(r.auc_p, 2), "auc_p3": round(r.auc_p, 3), "r": round(r.partial_r, 3), "r2": round(r.partial_r, 2),
            "p": round(r.partial_p, 3), "p2": round(r.partial_p, 2), "n_braf": int(r.n_braf)}


def dm(block):
    b = Dm[block]
    return {"n": b["n"], "n_ras": b["n_ras"], "n_other": b["n"] - b["n_ras"],
            "rho_kras": round(b["ge_KRAS"]["rho"], 3), "rho_slc6a8": round(b["ge_SLC6A8"]["rho"], 3),
            "p_slc6a8": round(b["ge_SLC6A8"]["p"], 2), "p_kras": float(f"{b['ge_KRAS']['p']:.1e}"),
            "slc6a8_lo": round(b["ge_SLC6A8"]["lo"], 2), "slc6a8_hi": round(b["ge_SLC6A8"]["hi"], 2),
            "below_ras": b["slc6a8_below_m05_ras"], "below_other": b["slc6a8_below_m05_other"],
            "median_slc6a8": round(b["slc6a8_median_all"], 2),
            "median_kras_ras": round(b["ge_KRAS"]["median_ras"], 2), "median_kras_other": round(b["ge_KRAS"]["median_other"], 2),
            "median_slc6a8_ras": round(b["ge_SLC6A8"]["median_ras"], 2), "median_slc6a8_other": round(b["ge_SLC6A8"]["median_other"], 2)}


pc = Dm["phosphocreatine"]
n = {
    "tcga": {
        "n_crude": int(T[(T.subset == "all") & (T.adjustment == "crude")].n.iloc[0]),
        "n_ras": int(tab.RAS.sum()), "n_braf": int((tab.group == "BRAF V600").sum()), "n_neither": int((tab.group == "Neither").sum()),
        "ckb_adj": t("all", "CKB", "adjusted"), "slc6a8_adj": t("all", "SLC6A8", "adjusted"),
        "ckb_crude": t("all", "CKB", "crude"), "slc6a8_crude": t("all", "SLC6A8", "crude"),
        "ckb_adj_nobraf": t("no_BRAF_V600", "CKB", "adjusted"), "slc6a8_adj_nobraf": t("no_BRAF_V600", "SLC6A8", "adjusted"),
        "slc6a8_crude_nobraf": t("no_BRAF_V600", "SLC6A8", "crude"),
        "median_ckb": {g: round(float(v), 2) for g, v in tab.groupby("group").CKB.median().items()},
    },
    "cptac": {
        "ckb_rna": c("RNA", "CKB", "all"), "ckb_rna_nobraf": c("RNA", "CKB", "no_BRAF_V600"),
        "slc6a8_rna": c("RNA", "SLC6A8", "all"), "slc6a8_rna_nobraf": c("RNA", "SLC6A8", "no_BRAF_V600"),
        "ckb_prot": c("protein", "CKB", "all"),
        "ckb_prot_nobraf": c("protein", "CKB", "no_BRAF_V600"),
    },
    "depmap": {"bowel": dm("bowel_all"), "bowel_one": dm("bowel_one_per_patient"), "pan": dm("pan_cancer"),
               "named": {k: round(v["ge_SLC6A8"], 2) for k, v in Dm["named_lines"].items()}},
    "phosphocreatine": {"n": pc["n"], "rho_slc6a8": round(pc["rna_SLC6A8"]["rho"], 2), "rho_ras": round(pc["RAS"]["rho"], 3),
                        "p_ras": round(pc["RAS"]["p"], 2), "rho_ckb": round(pc["rna_CKB"]["rho"], 2),
                        "bowel_n": pc["bowel_n"], "bowel_rho_slc6a8": round(pc["bowel_rna_SLC6A8"], 2),
                        "bowel_rho_ras": round(pc["bowel_RAS"], 2)},
    "trial": {"ompenaclid": Tr["ompenaclid"], "placebo": Tr["placebo"], "rate_pct": round(100 * Tr["rate_ompenaclid"], 1),
              "newcombe_pts": round(100 * Tr["newcombe_hi"], 1), "n_randomized": Tr["ompenaclid"][1] + Tr["placebo"][1],
              "phase1_fisher_p": round(Tr["phase1_fisher_p"], 2)},
}
json.dump(n, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
