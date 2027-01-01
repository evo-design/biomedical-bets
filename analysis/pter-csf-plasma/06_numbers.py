"""Step 6. Collect every number shown on the page into numbers.json (values as computed; the page rounds them)."""
import csv
import json

from common import HERE, RES, STUDIES


def rows(name):
    return list(csv.DictReader(open(RES / name), delimiter="\t"))


def num(x):
    if x in ("NA", "", None):
        return None
    v = float(x)
    return None if v != v else v      # NaN (an undefined correlation) is stored as null


eff = {(r["study"], r["marker"]): r for r in rows("marker_effects.tsv")}


def e(study, marker):
    r = eff[(study, marker)]
    return {"beta": num(r["beta"]), "se": num(r["se"]), "z": num(r["z"]), "p": num(r["p"]), "n": num(r["n"]),
            "eaf": num(r["eaf"]), "direction": r["direction"]}


out = {}
# rs12572781-A (marker A) and the other markers in every study
for m in ("A", "Bp", "C", "D"):
    out[f"marker_{m}"] = {s: e(s, m) for s in sorted({k[0] for k in eff}) if eff[(s, m)]["beta"] != "NA"}

split = rows("csf_split.tsv")
out["csf_split"] = {f"{r['marker']}|{r['set']}": {"beta": num(r["beta"]), "se": num(r["se"]), "p": num(r["p"])} for r in split}
out["metsim"] = {f"{r['marker']}|{r['metabolite']}": {"beta": num(r["beta"]), "se": num(r["se"]), "p": num(r["p"]),
                                                      "n": num(r["n"])} for r in rows("metsim.tsv")}

cur = rows("curated_rows.tsv")
tag = [r for r in cur if r["r_with_A"] != "NA" and float(r["r_with_A"]) ** 2 >= 0.8]
out["curated_rows_tagging_A"] = {f"{r['gcst']}|{r['rsid']}": {"beta": num(r["beta"]), "p": num(r["p"]),
                                                              "r_with_A": num(r["r_with_A"]),
                                                              "r2_with_A": round(num(r["r_with_A"]) ** 2, 4),
                                                              "r_with_B": num(r["r_with_B"])} for r in tag}
out["curated_r2_range"] = [min(v["r2_with_A"] for v in out["curated_rows_tagging_A"].values()),
                           max(v["r2_with_A"] for v in out["curated_rows_tagging_A"].values())]
out["curated_min_r2_with_B"] = min(num(r["r_with_B"]) ** 2 for r in tag)
out["curated_min_r2_with_B_floor2"] = int(out["curated_min_r2_with_B"] * 100) / 100      # shown as "at least"
out["curated_all_negative"] = all(v["beta"] < 0 for v in out["curated_rows_tagging_A"].values())
rare = [r for r in cur if r["rsid"] == "rs76119360"][0]
out["interval_rare_variant"] = {"beta": num(rare["beta"]), "p": num(rare["p"]), "r_with_A": num(rare["r_with_A"])}

# plasma studies of NABA or NAT with a negative A-aligned effect
plasma = {"CLSA": eff[("CLSA_NABA", "A")]["beta"], "METSIM": out["metsim"]["A|NABA"]["beta"],
          "GCKD": eff[("GCKDp_NABA", "A")]["beta"], "Knight": eff[("Knight_NABA", "A")]["beta"]}
plasma = {k: float(v) for k, v in plasma.items()}
out["n_plasma_studies"] = len(plasma) + len({r["cohort"] for r in tag})
out["n_plasma_studies_negative"] = sum(v < 0 for v in plasma.values()) + len({r["cohort"] for r in tag if float(r["beta"]) < 0})
# N-acetyl-beta-alanine alone: INTERVAL and EPIC-Norfolk tag the haplotype only through N-acetyltaurine, and their
# N-acetyl-beta-alanine lead is a rare variant unlinked to rs12572781 (interval_rare_variant).
tag_naba = [r for r in tag if "beta-alanine" in r["trait"]]
out["n_plasma_studies_naba"] = len(plasma) + len({r["cohort"] for r in tag_naba})
out["n_plasma_studies_naba_negative"] = (sum(v < 0 for v in plasma.values())
                                         + len({r["cohort"] for r in tag_naba if float(r["beta"]) < 0}))

out["n_region_studies"] = len(STUDIES)
hc = {r["haplotype"]: int(r["count"]) for r in rows("haplotype_counts.tsv")}
out["haplotypes"] = hc
out["common_background_fraction"] = hc["A with B (common background)"] / hc["haplotypes"]
out["rarer_background_fraction"] = hc["A with C (rarer background)"] / hc["haplotypes"]
out["marker_ld"] = {f"{r['marker1']}|{r['marker2']}": {"r": num(r["r"]), "r2": num(r["r2"]), "freq1": num(r["freq1"]),
                                                       "freq2": num(r["freq2"])} for r in rows("marker_ld.tsv")}
bp = rows("b_proxy.tsv")[0]
out["b_proxy"] = {"pos": int(bp["pos"]), "allele": bp["proxy_allele"], "r_with_B": num(bp["r_with_B"]),
                  "r2_with_B": round(num(bp["r_with_B"]) ** 2, 4), "r_with_A": num(bp["r_with_A"]),
                  "r2_with_A": round(num(bp["r_with_A"]) ** 2, 4)}

out["joint"] = {f"{r['study']}|{r['marker']}": {"beta": num(r["beta_joint"]), "z": num(r["z_joint"]), "p": num(r["p_joint"])}
                for r in rows("joint.tsv")}
sens = rows("joint_sensitivity.tsv")
for k in ("CSF_NABA", "CLSA_NABA"):
    for m in ("Bp", "C"):
        zs = [num(r["z_joint"]) for r in sens if r["study"] == k and r["marker"] == m]
        out[f"joint_sensitivity_z_range|{k}|{m}"] = [min(zs), max(zs)]
out["joint_sensitivity_signs_unchanged"] = all(
    (num(r["z_joint"]) > 0) == (out["joint"][f"{r['study']}|{r['marker']}"]["z"] > 0) for r in sens)

out["regional"] = {r["comparison"]: {"n": int(r["n_snv"]), "spearman": num(r["spearman"]),
                                     "n_far": int(r["n_snv_beyond_20kb"]), "spearman_far": num(r["spearman_beyond_20kb"]),
                                     "n_strong": int(r["n_snv_study1_p_lt_1e-30"]), "n_opposite": int(r["n_opposite_sign"]),
                                     "spearman_strong": num(r["spearman_strong"])} for r in rows("regional_stats.tsv")}

out["coloc"] = {r["analysis"]: {"n_snv": int(r["n_snv"]), "PP.H3": num(r["PP.H3"]), "PP.H4": num(r["PP.H4"]),
                                "lead1_pos": int(r["lead1_pos"]), "lead2_pos": int(r["lead2_pos"])} for r in rows("coloc.tsv")}
out["coloc_lead_ld"] = {f"{r['analysis']}|{r['lead']}": {"trait": r["trait"], "pos": int(r["pos"]),
                                                          "r2_with_A": num(r["r2_with_rs12572781"]),
                                                          "r2_with_B": num(r["r2_with_rs10795395"])}
                        for r in rows("coloc_lead_ld.tsv")}
pr = rows("coloc_prior.tsv")
out["coloc_prior_PP.H3_range"] = [min(num(r["PP.H3"]) for r in pr), max(num(r["PP.H3"]) for r in pr)]
out["coloc_prior_p12_range"] = [min(num(r["p12"]) for r in pr), max(num(r["p12"]) for r in pr)]

# ratios quoted in the text
a = out["marker_A"]
out["ratio_nat_to_naba_csf"] = a["CSF_NAT"]["beta"] / a["CSF_NABA"]["beta"]
out["ratio_naala_to_naba_cortex"] = a["cortex_NAAla"]["beta"] / a["cortex_NABA"]["beta"]

json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(out)} top-level entries")
