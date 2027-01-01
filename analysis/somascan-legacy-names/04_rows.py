"""Step 4: what the three printed names touch inside the 2026 study.

Lists the Data 38 rows (protein - metabolic trait - disease) of the three reagents, compares their Data 39 druggability
values with those of the separate reagents for the measured proteins (MFAP2 9294_45, DLK1 6496_60, SIGLEC5 16792_4),
and counts how many metabolite-disease pairs each of the three shares with the separate reagent for its measured
protein, and with what signs (exploratory). Outputs: results/rows_three.tsv, results/tiers.tsv, results/pair_overlap.tsv.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CONFLICT, RES, TAB, read_tsv, write_tsv  # noqa: E402

s38 = read_tsv(TAB / "wang_S38.tsv")
s39 = {r["Protein"].split("_")[0] + "_" + r["Protein"].split("_")[1]: r for r in read_tsv(TAB / "wang_S39.tsv")}
sweep = {r["SeqId"]: r for r in read_tsv(RES / "label_sweep.tsv")}


def sid_of(label):
    a, b = label.split("_")[:2]
    return f"{a}_{b}"


def sign(x):
    v = float(x)
    return "+" if v > 0 else ("-" if v < 0 else "0")


rows, tiers, overlap = [], [], []
for sid, printed, measured in CONFLICT:
    mine = [r for r in s38 if sid_of(r["Protein"]) == sid]
    other_ids = [s for s, r in sweep.items() if r["D36_gene"] == measured and s != sid]
    if len(other_ids) != 1:
        raise ValueError(f"expected one separate reagent for {measured}, found {other_ids}")
    oid = other_ids[0]
    other = {(r["Metabolic trait"], r["Disease"]): r for r in s38 if sid_of(r["Protein"]) == oid}
    for r in sorted(mine, key=lambda r: (r["Disease"], r["Metabolic trait"])):
        o = other.get((r["Metabolic trait"], r["Disease"]))
        rows.append({
            "SeqId": sid, "printed_label": r["Protein"], "measured_gene": measured, "metabolic_trait": r["Metabolic trait"],
            "disease_code": r["Disease"], "disease": r["Disease (full name)"], "category": r["Disease category"],
            "beta_step1": r["beta_step1"], "beta_step2": r["beta_step2"], "beta_step3": r["beta_step3"],
            "p_step3": r["p_step3"], "quantitative_endpoint": r["Disease category"] == "Quantitative endpoints",
            "separate_reagent": oid, "pair_in_separate_reagent": o is not None,
            "same_signs_all_steps": (o is not None and all(sign(r[k]) == sign(o[k]) for k in ("beta_step1", "beta_step2", "beta_step3"))),
        })
    for s in (sid, oid):
        t = s39[s]
        tiers.append({"SeqId": s, "printed_label": t["Protein"], "measured_gene": measured,
                      "role": "printed as " + printed if s == sid else "separate reagent for " + measured,
                      "druggability_tier": t["Druggability tier"], "GREP_target": t["GREP target"], "safety_scale": t["Safety scale"]})
    shared = [x for x in rows if x["SeqId"] == sid and x["pair_in_separate_reagent"]]
    overlap.append({"SeqId": sid, "printed_gene": printed, "measured_gene": measured, "separate_reagent": oid,
                    "rows": len(mine), "separate_reagent_rows": len(other), "pairs_shared": len(shared),
                    "pairs_shared_same_signs": sum(1 for x in shared if x["same_signs_all_steps"])})

write_tsv(RES / "rows_three.tsv", rows)
write_tsv(RES / "tiers.tsv", tiers)
write_tsv(RES / "pair_overlap.tsv", overlap)
for x in rows:
    print(x["SeqId"], x["metabolic_trait"], x["disease_code"], "|", x["disease"], "| shared:", x["pair_in_separate_reagent"], x["same_signs_all_steps"])
for t in tiers:
    print(t)
for o in overlap:
    print(o)
print("rows:", len(rows), "quantitative endpoints:", sum(x["quantitative_endpoint"] for x in rows))
