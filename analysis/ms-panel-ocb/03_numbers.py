"""Collect every number shown on the page into numbers.json (values rounded to 6 decimals; the page rounds further)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
DM = "AIM_DM_nMS"
r6 = lambda x: round(float(x), 6)  # noqa: E731

auc = pd.read_csv(R / "auc_strata.tsv", sep="\t")
within = pd.read_csv(R / "within_diagnosis_ocb.tsv", sep="\t")
logit = pd.read_csv(R / "logit_ocb_panel.tsv", sep="\t")
delta = pd.read_csv(R / "panel_minus_clinical.tsv", sep="\t").iloc[0]
check = pd.read_csv(R / "authors_model_check.tsv", sep="\t")
link = pd.read_csv(R / "test_strata_linkage.tsv", sep="\t")
scores = pd.read_csv(R / "test_scores.tsv", sep="\t")

PAIR = {("all", "all"): "all", ("positive", "positive"): "pos_pos", ("negative", "negative"): "neg_neg",
        ("positive", "negative"): "posMS_negDM", ("negative", "positive"): "negMS_posDM"}


def block(subset, scorer, comparator):
    out = {}
    t = auc[(auc.subset == subset) & (auc.scorer == scorer) & (auc.comparator == comparator)]
    for _, row in t.iterrows():
        out[PAIR[(row.ms_ocb, row.comp_ocb)]] = {"auc": r6(row.auc), "lo": r6(row.lo), "hi": r6(row.hi), "p": float(f"{row.p:.4g}"),
                                                 "n_ms": int(row.n_ms), "n_comp": int(row.n_comp)}
    return out


N = {"cohort": {}, "vs_dm": {}, "vs_nc": {}, "unlinked_vs_dm": {}, "within_diagnosis_ocb": {}, "logit_test_ms_vs_dm": {}}
te = scores
coh = pd.read_csv(R / "cohort.tsv", sep="\t").iloc[0]
N["cohort"] = {"n_train": int(coh.n_train), "n_train_ms": int(coh.n_train_ms), "n_test": int(len(te)), "n_peptides": 22,
               "n_linked_discovery_excluded": int(coh.n_linked_discovery_excluded),
               "test_n": {g: int((te.grp == g).sum()) for g in ["MS", "NC", DM, "AIM_P", "AIM_C_nMS"]}}
for s in ["panel", "authors_stellar", "authors_astral", "igg_index_analogue", "clinical_reference", "panel_C1_unbalanced",
          "panel_ms_vs_dm_training", "panel_minus_humoral", "panel_minus_humoral_ctsw"]:
    N["vs_dm"][s] = block("all_records", s, DM)
    N["unlinked_vs_dm"][s] = block("unlinked_only", s, DM)
for s in ["panel", "authors_stellar"]:
    N["vs_nc"][s] = block("all_records", s, "NC")
for _, row in within.iterrows():
    N["within_diagnosis_ocb"].setdefault(row.scorer, {})[row.group] = {"auc": r6(row.auc), "lo": r6(row.lo), "hi": r6(row.hi),
                                                                      "n_pos": int(row.n_pos), "n_neg": int(row.n_neg)}
for _, row in logit.iterrows():
    N["logit_test_ms_vs_dm"].setdefault(row.model, {})[row.term] = {"coef": r6(row.coef), "p": float(f"{row.p:.4g}")}
N["logit_test_ms_vs_dm"]["n"] = int(logit.n.iloc[0])
N["panel_minus_clinical_neg_neg"] = {"panel": r6(delta.auc_panel), "clinical": r6(delta.auc_clinical),
                                     "difference": r6(delta.difference), "lo": r6(delta.lo), "hi": r6(delta.hi)}
wmd = pd.read_csv(R / "within_minus_diagnostic.tsv", sep="\t").set_index("group")
N["within_minus_diagnostic"] = {g: {"difference": r6(wmd.loc[g, "difference"]), "lo": r6(wmd.loc[g, "lo"]),
                                    "hi": r6(wmd.loc[g, "hi"]), "frac_bootstrap_le_0": r6(wmd.loc[g, "frac_bootstrap_le_0"])}
                                for g in wmd.index}
N["authors_model_check"] = {"max_abs_diff": r6(check.abs_diff.max()), "n_checks": int(len(check)),
                            "by_model": {m: {"max_abs_diff": r6(d.abs_diff.max()), "n_checks": int(len(d))}
                                         for m, d in check.groupby("model")}}
dep = check[(check.model == "Stellar") & (check.ocb_status == "OCB_negatives") & (check.other == DM)].iloc[0]
N["deposited_table_neg_ms_vs_dm"] = {"proteomic": r6(dep.auc_deposited), "clinical": r6(dep.auc_clinical_deposited),
                                     "p": r6(dep.p_deposited), "difference": r6(dep.auc_deposited - dep.auc_clinical_deposited)}
L = link.set_index(["grp", "ocb"])
N["linkage"] = {"neg_ms_linked": int(L.loc[("MS", "negative"), "linked"]), "neg_ms_n": int(L.loc[("MS", "negative"), "n"]),
                "neg_dm_linked": int(L.loc[(DM, "negative"), "linked"]), "neg_dm_n": int(L.loc[(DM, "negative"), "n"]),
                "pos_ms_linked": int(L.loc[("MS", "positive"), "linked"]), "pos_dm_linked": int(L.loc[(DM, "positive"), "linked"]),
                "neg_ms_unlinked": int(L.loc[("MS", "negative"), "n"] - L.loc[("MS", "negative"), "linked"]),
                "neg_dm_unlinked": int(L.loc[(DM, "negative"), "n"] - L.loc[(DM, "negative"), "linked"])}
# Median panel score per group (for the text on panel B)
med = te[te.grp.isin(["MS", DM]) & te.ocb.isin(["positive", "negative"])].groupby(["grp", "ocb"]).panel.median()
N["median_panel_score"] = {f"{g}_{o}": r6(v) for (g, o), v in med.items()}
# Discordant AUC range across the scorers shown in Fig. 1E
disc = [N["vs_dm"][s]["negMS_posDM"]["auc"] for s in ["panel", "panel_C1_unbalanced", "panel_ms_vs_dm_training",
                                                       "panel_minus_humoral", "panel_minus_humoral_ctsw", "authors_stellar", "authors_astral"]]
N["discordant_range"] = {"min": min(disc), "max": max(disc)}
json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N["vs_dm"]["panel"], indent=1))
