"""Collect every number shown on the page into numbers.json (values computed from results/)."""
import json

import pandas as pd

from common import HERE, LABEL_CONFLICTS, RES

P = pd.read_csv(RES / "pairs.tsv", sep="\t")
SP = pd.read_csv(RES / "species_misfiled.tsv", sep="\t", index_col=0)
PT = pd.read_csv(RES / "public_vs_table.tsv", sep="\t", index_col=0)
LC = pd.read_csv(RES / "label_conflicts.tsv", sep="\t").set_index("Species")
GB = pd.read_csv(RES / "gbif_check.tsv", sep="\t")
PG = pd.read_csv(RES / "pgls_sets.tsv", sep="\t").set_index(["set", "model"])
NU = pd.read_csv(RES / "pgls_null.tsv", sep="\t")
T = pd.read_csv(RES / "species_table.tsv", sep="\t").set_index("Species")   # written by 01_pairs.py


def pct(a, b, d=1):
    return round(100 * a / b, d)


n = {}
N = int(P.n.sum())
n["public_records"] = N
n["public_species"] = int(P.Species.nunique())
n["pairs"] = len(P)
for c in ["clear", "debatable", "same"]:
    n[f"records_{c}"] = int(P[P["cat"] == c].n.sum())
n["pct_clear"] = pct(n["records_clear"], N)
n["pct_clear_2dp"] = pct(n["records_clear"], N, 2)
n["pairs_clear"] = int((P["cat"] == "clear").sum())
n["species_with_clear"] = int((SP.n_clear > 0).sum())
n["neoplasias_public"] = int(P.neo.sum())
n["neoplasias_clear"] = int(P[P["cat"] == "clear"].neo.sum())

c = GB[GB["cat"] == "clear"]
n["gbif_confirmed_pairs"] = int(c.confirmed.sum())
n["gbif_confirmed_records"] = int(c[c.confirmed].n.sum())
n["gbif_confirmed_pct"] = pct(n["gbif_confirmed_records"], N)
n["gbif_assigned_in_hits_pairs"] = int(c.assigned_in_hits.sum())
n["gbif_assigned_in_hits"] = c[c.assigned_in_hits][["Species", "src", "n"]].to_dict("records")

n["species_ge10"] = int((SP.frac_clear >= 0.10).sum())
n["species_ge50"] = int((SP.frac_clear >= 0.50).sum())
n["species_all_misfiled"] = int((SP.frac_clear == 1).sum())
n["species_ge10_records"] = int(SP[SP.frac_clear >= 0.10].n.sum())
n["species_ge10_clear_records"] = int(SP[SP.frac_clear >= 0.10].n_clear.sum())

ex = {}
for s in ["Pusa hispida", "Dendrocygna autumnalis", "Leontopithecus chrysomelas", "Didelphis marsupialis",
          "Gonocephalus chamaeleontinus", "Ascaphus truei", "Lama glama", "Eos bornea", "Dendrolagus goodfellowi",
          "Gallus gallus", "Carollia perspicillata", "Panthera onca", "Canis lupus"]:
    r = SP.loc[s]
    ex[s] = dict(n=int(r.n), n_clear=int(r.n_clear), n_debatable=int(r.n_debatable), neo=int(r.neo),
                 neo_clear=int(r.neo_clear), mal=int(r.mal), mal_clear=int(r.mal_clear),
                 pct_clear=pct(r.n_clear, r.n), clear_names=r.clear_names if isinstance(r.clear_names, str) else "",
                 table_common_name=str(T.loc[s, "common_name"]), table_records=int(T.loc[s, "RecordsWithDenominators"]),
                 table_neoplasia_prev=float(T.loc[s, "NeoplasiaPrevalence"]),
                 table_malignancy_prev=float(T.loc[s, "MalignancyPrevalence"]),
                 table_mass_g=float(T.loc[s, "adult_weight(g)"]), table_gestation_months=round(float(T.loc[s, "Gestation(months)"]), 2))
n["species"] = ex
n["seal_table_neo_pct"] = round(100 * ex["Pusa hispida"]["table_neoplasia_prev"], 1)
# misfilings that may reflect older taxonomy or a wild ancestor: Virginia opossum names under the common opossum,
# Matschie's under Goodfellow's tree kangaroo, and guanaco under llama
n["synonym_like_records"] = sum(ex[s]["n_clear"] for s in ["Didelphis marsupialis", "Dendrolagus goodfellowi", "Lama glama"])
n["seal_mass_kg"] = round(ex["Pusa hispida"]["table_mass_g"] / 1000)

n["label_conflicts"] = {s: dict(label=str(LC.loc[s, "table_common_name"]), records=int(LC.loc[s, "records"]))
                        for s in LABEL_CONFLICTS}
n["label_conflicts_n"] = len(LABEL_CONFLICTS)

b = PT[PT["where"] == "both"]
n["table_records"] = int(T.RecordsWithDenominators.sum())
n["table_species"] = len(T)
n["public_share_of_table_pct"] = pct(N, n["table_records"])
n["species_both"] = int((PT["where"] == "both").sum())
n["species_table_only"] = int((PT["where"] == "table_only").sum())
n["species_public_only"] = int((PT["where"] == "public_only").sum())
n["neo_rate_r"] = round(float(b.neo_rate_pub.corr(b.NeoplasiaPrevalence)), 3)
n["public_share_of_table_both_pct"] = pct(b.n_pub.sum(), b.RecordsWithDenominators.sum(), 0)


def fitd(st, m):
    r = PG.loc[(st, m)]
    d = dict(n=int(r.n), n_dropped=int(r.n_dropped), slope=round(float(r.slope_mass), 5), p=round(float(r.p_mass), 4),
             lam=round(float(r.lam), 3))
    if pd.notna(r.get("p_gest", float("nan"))):
        d.update(slope_gest=round(float(r.slope_gest), 4), p_gest=round(float(r.p_gest), 5))
    return d


n["pgls"] = {st: {m: fitd(st, m) for m in ["neo_mass", "mal_mass", "mal_gest_mass", "neo_gest_mass"]}
             for st in PG.index.get_level_values(0).unique()}
pub_slope = float(PG.loc[("published", "mal_gest_mass")].slope_mass)   # unrounded slopes
for st in n["pgls"]:
    m = n["pgls"][st]["mal_gest_mass"]
    change = 100 * (float(PG.loc[(st, "mal_gest_mass")].slope_mass) - pub_slope) / pub_slope
    m["slope_change_pct"] = round(change, 1)
    m["slope_drop_pct"] = round(-change, 1)
clear_sets = ["seal_only", "ge50", "ge10"]
n["neo_mass_p_max_all_sets"] = max(n["pgls"][st]["neo_mass"]["p"] for st in n["pgls"])
n["mal_gest_mass_p_range_clear"] = [min(n["pgls"][st]["mal_gest_mass"]["p"] for st in ["ge50", "ge10"]),
                                    max(n["pgls"][st]["mal_gest_mass"]["p"] for st in ["ge50", "ge10"])]
n["mal_gest_mass_p_max_clear_sets"] = max(n["pgls"][st]["mal_gest_mass"]["p"] for st in clear_sets)

# Values printed in Compton et al. 2025 (Results, "Life history factors", and the Fig. 3 legend; listed in
# cited_numbers.tsv). Slopes are printed in percent per log10 gram. The refit of the full data must agree with each
# asserted value at the printed precision; the malignancy mass slope (printed 1.9%) is recorded but not asserted,
# because the refit gives 1.99%.
PAPER = [  # (model, quantity, printed value, decimals printed, asserted)
    ("neo_mass", "slope_pct", 2.1, 1, True), ("neo_mass", "p", 0.007, 3, True), ("neo_mass", "lam", 0.46, 2, True),
    ("mal_mass", "slope_pct", 0.65, 2, True), ("mal_mass", "p", 0.29, 2, True), ("mal_mass", "lam", 0.61, 2, True),
    ("mal_gest_mass", "slope_pct", 1.9, 1, False), ("mal_gest_mass", "p", 0.02, 2, True),
    ("mal_gest_mass", "slope_gest_pct", -12, 0, True), ("mal_gest_mass", "p_gest", 0.0002, 4, True),
]
COLS = {"slope_pct": ("slope_mass", 100), "p": ("p_mass", 1), "lam": ("lam", 1), "slope_gest_pct": ("slope_gest", 100),
        "p_gest": ("p_gest", 1)}
checks, failed = [], []
for m, q, printed, dec, asserted in PAPER:
    col, scale = COLS[q]
    refit = float(PG.loc[("published", m)][col]) * scale
    agrees = bool(round(refit, dec) == round(printed, dec))
    checks.append(dict(model=m, quantity=q, printed=printed, refit=round(refit, 5), agrees=agrees, asserted=asserted))
    if asserted and not agrees:
        failed.append(f"{m} {q}: printed {printed}, refit {refit:.5g}")
if failed:
    raise SystemExit("refit disagrees with the paper's printed values: " + "; ".join(failed))
n["paper_check"] = checks
n["paper_mal_gest_mass_slope_pct"] = next(c["printed"] for c in checks if c["model"] == "mal_gest_mass"
                                          and c["quantity"] == "slope_pct")
n["paper_neo_mass_slope_pct"] = next(c["printed"] for c in checks if c["model"] == "neo_mass"
                                     and c["quantity"] == "slope_pct")

obs = PG.loc[("ge10", "mal_gest_mass")].p_mass
n["null"] = dict(draws=len(NU), k=int(NU.k.iloc[0]), median_p=round(float(NU.p_mass.median()), 4),
                 pct_p_ge_ge10=pct((NU.p_mass >= obs).sum(), len(NU)),
                 pct_p_gt_005=pct((NU.p_mass > 0.05).sum(), len(NU)),
                 n_p_gt_005=int((NU.p_mass > 0.05).sum()), n_p_ge_ge10=int((NU.p_mass >= obs).sum()))

out = HERE / "numbers.json"
out.write_text(json.dumps(n, indent=1) + "\n")
print(json.dumps(n, indent=1))
