"""Check the codebook formulas of the Compton et al. 2025 species table against the deposited values, work out what the
columns contain, count neoplasms of unrecorded type, and compare a reanalysis's deposited counts with the table.

Inputs: DATA/compton/ (species table, codebook, GitHub API answers) and DATA/butler/species_data.csv.
Writes results/row_checks.tsv (one row per species), results/formula_checks.tsv, results/butler_compare.tsv,
results/input_sha256.tsv, results/tolerance_sweep.tsv (formula checks at tolerances 1,000 times tighter and looser),
and results/checks.json (summary values).
"""
import hashlib
import json

import numpy as np
import pandas as pd

from common import BUTLER, CODEBOOK, CODEBOOK_OLD, COMPTON, RECORDS, RES, TABLE, TOL

RES.mkdir(exist_ok=True)
S = {}

# --- inputs and their checksums ---
files = [TABLE, RECORDS, CODEBOOK, CODEBOOK_OLD, COMPTON / "min20Fixed516.nwk", BUTLER]
pd.DataFrame({"file": [f"{f.parent.name}/{f.name}" for f in files],
              "sha256": [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]}
             ).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
cb = CODEBOOK.read_text()
assert cb == CODEBOOK_OLD.read_text(), "the two codebook files differ"
legend = {ln.split()[0]: " ".join(ln.split()[1:]) for ln in cb.splitlines() if ln.strip() and not ln.startswith(("-", "Variable"))}
for col in ["MalignancyKnown", "Malignant", "MalignancyPrevalence", "PropMalignant", "PropBenign", "NeoplasiaPrevalence"]:
    S[f"legend_{col}"] = legend[col]
assert "(MalignancyKnown/RecordsWithDenominators)" in legend["MalignancyPrevalence"]
assert "(MalignancyKnown/NeoplasiaWithDenominators)" in legend["PropMalignant"]
assert "unknown" not in cb.lower() and "unclassified" not in cb.lower()   # no column or note for untyped neoplasms
commits = json.load(open(COMPTON / "github_commits.json"))
issues = json.load(open(COMPTON / "github_issues.json"))
S["repo_last_commit"] = commits[0]["sha"][:7]
S["repo_last_commit_date"] = commits[0]["commit"]["committer"]["date"][:10]
S["repo_n_commits"] = len(commits)
S["repo_n_issues_and_prs"] = len(issues)

# --- the species table ---
d = pd.read_csv(TABLE)
R, N, MK, M, B = (d[c].astype(float) for c in
                  ["RecordsWithDenominators", "NeoplasiaWithDenominators", "MalignancyKnown", "Malignant", "Benign"])
PM, PB = d.PropMalignant.astype(float), d.PropBenign.astype(float)
NA, RA = d.NeoplasiaFromAllSources.astype(float), d.RecordsFromAllSources.astype(float)
S["n_rows"] = len(d)
S["n_by_class"] = d.Class.value_counts().sort_index().to_dict()
S["min_records"] = int(R.min())


def match(est, dep, tol=TOL):
    return np.isclose(est, dep, atol=tol, rtol=0) & dep.notna()


with np.errstate(divide="ignore", invalid="ignore"):
    checks = {
        "NeoplasiaPrevalence = NeoplasiaWithDenominators / RecordsWithDenominators (codebook)": match(N / R, d.NeoplasiaPrevalence),
        "BenignPrevalence = Benign / RecordsWithDenominators (codebook)": match(B / R, d.BenignPrevalence),
        "MalignancyPrevalence = MalignancyKnown / RecordsWithDenominators (codebook)": match(MK / R, d.MalignancyPrevalence),
        "MalignancyPrevalence = Malignant / RecordsWithDenominators": match(M / R, d.MalignancyPrevalence),
        "PropMalignant = MalignancyKnown / NeoplasiaWithDenominators (codebook)": match(MK / N, PM),
        "PropBenign = Benign / NeoplasiaWithDenominators (codebook)": match(B / N, PB),
        "PropMalignant = Malignant / NeoplasiaWithDenominators": match(M / N, PM),
        "PropMalignant = Malignant / (Malignant + Benign)": match(M / (M + B), PM),
        "PropMalignant + PropBenign = 1": match(PM + PB, pd.Series(1.0, index=d.index)) & PM.notna(),
        "PropMalignant x MalignancyKnown is a whole number": match(PM * MK, np.round(PM * MK)) & PM.notna(),
    }
checks["PropMalignant + PropBenign = 1 and PropMalignant x MalignancyKnown is a whole number"] = (
    checks["PropMalignant + PropBenign = 1"] & checks["PropMalignant x MalignancyKnown is a whole number"])
fc = pd.DataFrame([(k, int(v.sum()), int(PM.notna().sum()) if "Prop" in k else len(d)) for k, v in checks.items()],
                  columns=["check", "n_match", "n_rows_tested"])
fc.to_csv(RES / "formula_checks.tsv", sep="\t", index=False)
print(fc.to_string())
S["n_match_malignant"] = int(checks["MalignancyPrevalence = Malignant / RecordsWithDenominators"].sum())
S["n_match_codebook"] = int(checks["MalignancyPrevalence = MalignancyKnown / RecordsWithDenominators (codebook)"].sum())
S["n_fail_codebook"] = S["n_rows"] - S["n_match_codebook"]
S["n_match_neoplasia"] = int(checks["NeoplasiaPrevalence = NeoplasiaWithDenominators / RecordsWithDenominators (codebook)"].sum())
S["n_match_benign"] = int(checks["BenignPrevalence = Benign / RecordsWithDenominators (codebook)"].sum())
S["n_propmal_nonmissing"] = int(PM.notna().sum())
S["n_propmal_missing"] = int(PM.isna().sum())
S["n_propmal_codebook"] = int(checks["PropMalignant = MalignancyKnown / NeoplasiaWithDenominators (codebook)"].sum())
S["n_propben_codebook"] = int(checks["PropBenign = Benign / NeoplasiaWithDenominators (codebook)"].sum())
S["n_propmal_mal_over_neo"] = int(checks["PropMalignant = Malignant / NeoplasiaWithDenominators"].sum())
S["n_propmal_typed_subset"] = int(checks["PropMalignant = Malignant / (Malignant + Benign)"].sum())
S["n_prop_sum1"] = int(checks["PropMalignant + PropBenign = 1"].sum())
S["n_prop_integer"] = int(checks["PropMalignant x MalignancyKnown is a whole number"].sum())
S["n_prop_sum1_and_integer"] = int(
    checks["PropMalignant + PropBenign = 1 and PropMalignant x MalignancyKnown is a whole number"].sum())

# --- the same formula checks at tolerances 1,000 times tighter and looser than TOL ---
TOL_SWEEP = [1e-9, 1e-8, TOL, 1e-4, 1e-3]
assert np.isclose(min(TOL_SWEEP), TOL / 1000, rtol=1e-12) and np.isclose(max(TOL_SWEEP), TOL * 1000, rtol=1e-12)
sweep = []
with np.errstate(divide="ignore", invalid="ignore"):
    for t in TOL_SWEEP:
        sweep.append(dict(
            tolerance=t,
            n_match_malignant=int(match(M / R, d.MalignancyPrevalence, t).sum()),
            n_match_codebook=int(match(MK / R, d.MalignancyPrevalence, t).sum()),
            n_propmal_codebook=int(match(MK / N, PM, t).sum()),
            n_propmal_mal_over_neo=int(match(M / N, PM, t).sum()),
            n_propmal_typed_subset=int(match(M / (M + B), PM, t).sum()),
            n_match_neoplasia=int(match(N / R, d.NeoplasiaPrevalence, t).sum()),
            n_match_benign=int(match(B / R, d.BenignPrevalence, t).sum())))
sweep = pd.DataFrame(sweep)
sweep.to_csv(RES / "tolerance_sweep.tsv", sep="\t", index=False)
print(sweep.to_string())
S["tol_sweep_factor"] = 1000
S["tol_sweep_malignancy_stable"] = bool(
    all(sweep[c].nunique() == 1 for c in ["n_match_malignant", "n_match_codebook", "n_propmal_codebook"]))
S["n_mk_le_neo_all_sources"] = int((MK <= NA).sum())
S["n_mk_ge_typed"] = int((MK >= M + B).sum())
S["n_mk_eq_mal"] = int((MK == M).sum())
S["n_mk_eq_mal_zero"] = int(((MK == M) & (M == 0)).sum())
S["n_mk_gt_mal"] = int((MK > M).sum())
S["n_mk_lt_mal"] = int((MK < M).sum())
S["n_rows_more_records_all_sources"] = int((RA > R).sum())
# rows with no neoplasm in the denominator set that still carry a PropMalignant value
S["n_propmal_with_zero_neo"] = int(((N == 0) & PM.notna()).sum())

# --- consequence of following the codebook: malignancy prevalence above neoplasia prevalence ---
cbp, pub, neo = MK / R, d.MalignancyPrevalence.astype(float), N / R
S["n_codebook_gt_neoplasia"] = int((cbp > neo + TOL).sum())
mam = d.Class.eq("Mammalia")
S["n_mammals"] = int(mam.sum())
S["n_codebook_gt_neoplasia_mammals"] = int(((cbp > neo + TOL) & mam).sum())
S["n_codebook_gt_neoplasia_by_class"] = d[cbp > neo + TOL].Class.value_counts().sort_index().to_dict()
fail = ~checks["MalignancyPrevalence = MalignancyKnown / RecordsWithDenominators (codebook)"]
S["n_fail_by_class"] = d[fail].Class.value_counts().sort_index().to_dict()
S["n_codebook_gt1"] = int((cbp > 1).sum())
S["codebook_max"] = float(cbp.max())
S["n_codebook_ge2x"] = int((fail & (pub > 0) & (cbp >= 2 * pub)).sum())
S["n_pub0_codebook_pos"] = int((fail & (pub == 0) & (cbp > 0)).sum())
S["median_excess_failing_pts"] = float(100 * np.median((cbp - pub)[fail]))

# --- neoplasms of unrecorded type in the denominator set ---
U = N - M - B
assert (U >= 0).all()
S["unclassified_total"] = int(U.sum())
S["unclassified_species"] = int((U > 0).sum())
S["unclassified_species_ge25pct"] = int(((U > 0) & (U >= 0.25 * N)).sum())
S["unclassified_mammal_species"] = int(((U > 0) & mam).sum())
S["unclassified_max"] = int(U.max())
S["typed_rows_eq"] = int((M + B == N).sum())
for k, v in {"records": R, "neoplasia": N, "malignant": M, "benign": B}.items():
    S[f"total_{k}"] = int(v.sum())

# --- worked example: Asian elephant ---
e = d[d.Species == "Elephas maximus"].iloc[0]
S["elephant"] = {k: (float(e[k]) if k not in ("Species", "common_name") else e[k]) for k in
                 ["Species", "common_name", "RecordsWithDenominators", "NeoplasiaWithDenominators", "MalignancyKnown",
                  "Malignant", "Benign", "MalignancyPrevalence", "NeoplasiaPrevalence", "PropMalignant", "PropBenign",
                  "RecordsFromAllSources", "NeoplasiaFromAllSources"]}
S["elephant"]["codebook_prevalence"] = e.MalignancyKnown / e.RecordsWithDenominators
S["elephant"]["unclassified"] = e.NeoplasiaWithDenominators - e.Malignant - e.Benign
S["elephant"]["propmal_times_mk"] = e.PropMalignant * e.MalignancyKnown
S["elephant"]["upper_bound"] = (e.Malignant + S["elephant"]["unclassified"]) / e.RecordsWithDenominators

q = d[d.Species == "Saimiri sciureus"].iloc[0]
S["squirrel_monkey"] = {k: float(q[k]) for k in ["NeoplasiaWithDenominators", "MalignancyKnown", "Malignant", "Benign",
                                                 "PropMalignant"]}
S["n_fail_within_bounds"] = int((fail & ~(cbp > neo + TOL)).sum())

# --- can the public record-level file settle the definitions? ---
rec = pd.read_csv(RECORDS, low_memory=False)
per = rec.groupby("Species").size()
inter = d[d.Species.isin(per.index)]
S["records_public_n"] = len(rec)
S["records_public_species"] = int(per.size)
S["records_public_species_in_table"] = int(len(inter))
S["records_public_rows_match_records"] = int((inter.RecordsWithDenominators.values == per[inter.Species].values).sum())
S["records_public_share_pct"] = 100 * len(rec) / S["total_records"]

rows = d[["Species", "common_name", "Class"]].assign(
    records=R, neoplasia=N, malignant=M, benign=B, unclassified=U, malignancy_known=MK,
    neoplasia_all_sources=NA, records_all_sources=RA, pub_malignancy_prev=pub, codebook_malignancy_prev=cbp,
    neoplasia_prev=neo, prop_malignant=PM, codebook_prop_malignant=(MK / N).where(N > 0),
    codebook_match=~fail)
rows.sort_values("Species").to_csv(RES / "row_checks.tsv", sep="\t", index=False, float_format="%.9g")

# --- the deposited counts of a 2025 reanalysis (Butler et al., PNAS) ---
b = pd.read_csv(BUTLER)
c = d.assign(key=d.Species.str.strip().str.replace(" ", "_"))
m = b.merge(c, left_on="Species", right_on="key", how="left", suffixes=("_b", ""))
if m.Malignant.isna().any():
    raise SystemExit(f"unmatched Butler species: {int(m.Malignant.isna().sum())}")
mu = m.NeoplasiaWithDenominators - m.Malignant - m.Benign
S["butler"] = {
    "n_species": len(b), "n_mammals": int(m.mammal.sum()),
    "mal_eq_malignant": int((m.mal == m.Malignant).sum()),
    "mal_eq_mk": int((m.mal == m.MalignancyKnown).sum()),
    "ben_eq_benign": int((m.ben == m.Benign).sum()),
    "ben_eq_neo_minus_mal": int((m.ben == m.NeoplasiaWithDenominators - m.Malignant).sum()),
    "log_rec_eq_log_records": int(np.isclose(m.log_rec, np.log(m.RecordsWithDenominators), atol=1e-6).sum()),
    "species_extra": int((m.ben > m.Benign).sum()),
    "mammals_extra": int(((m.ben > m.Benign) & (m.mammal == 1)).sum()),
    "extra_total": int((m.ben - m.Benign).sum()),
    "ben_total": int(m.ben.sum()), "benign_total": int(m.Benign.sum()), "mal_total": int(m.mal.sum()),
    "unclassified_in_set": int(mu.sum()),
}
S["butler"]["extra_pct_of_benign"] = 100 * S["butler"]["extra_total"] / S["butler"]["benign_total"]
m.assign(unclassified=mu)[["Species", "mammal", "mal", "ben", "Malignant", "Benign", "NeoplasiaWithDenominators",
                           "unclassified"]].sort_values("Species").to_csv(RES / "butler_compare.tsv", sep="\t", index=False)

json.dump(S, open(RES / "checks.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(S, indent=1, sort_keys=True, default=float))
