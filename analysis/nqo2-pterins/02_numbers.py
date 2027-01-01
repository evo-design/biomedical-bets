"""Collect every number the nqo2-pterins page shows into numbers.json. Reads results/ only.

    python3 02_numbers.py
"""
import csv
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def tsv(name):
    return list(csv.DictReader(open(os.path.join(RES, name)), delimiter="\t"))


out = {"variants": {}}
for r in tsv("named_variants.tsv"):
    v = out["variants"].setdefault(f"{r['variant']}-{r['up_allele']}", {"position": int(r["position"]),
                                                                       "consequence": r["consequence"]})
    v[r["measure"]] = {"beta": float(r["beta"]), "se": float(r["se"]), "p": float(r["p"]), "z": float(r["z"]),
                       "ci_lo": float(r["beta"]) - 1.96 * float(r["se"]), "ci_hi": float(r["beta"]) + 1.96 * float(r["se"])}
out["concordance"] = {f"{r['measure']}_{r['protein_p_below']}": {k: r[k] for k in ("n", "n_same_direction", "pearson_r")}
                      for r in tsv("concordance.tsv")}
for k, v in out["concordance"].items():
    for kk in list(v):
        v[kk] = float(v[kk]) if v[kk] not in ("",) else v[kk]
out["conditional"] = {f"{r['measure']}_r{r['sign_r']}": {"z_missense": float(r["z_rs1143684_T"]),
                                                          "z_noncoding": float(r["z_rs12200513_A"]),
                                                          "cond_noncoding": float(r["cond_z_rs12200513_given_rs1143684"]),
                                                          "cond_missense": float(r["cond_z_rs1143684_given_rs12200513"])}
                      for r in tsv("conditional.tsv")}
out["ld"] = json.load(open(os.path.join(RES, "ld.json")))
out["gtex"] = {r["variant"]: {"up": r["up_allele"], "n_sig": int(r["n_tissues_significant"]),
                              "n_rna_up": int(r["n_up_allele_raises_rna"]),
                              "min_p": float(r["min_p"]) if r["min_p"] else None,
                              "median_nes": float(r["median_nes_up"]) if r["median_nes_up"] else None}
               for r in tsv("gtex.tsv")}
out["gtex_summary"] = json.load(open(os.path.join(RES, "gtex_summary.json")))
out["catalog"] = {}
for r in tsv("catalog_rows.tsv"):
    m = re.match(r"\[([-0-9.]+)-([-0-9.]+)\]", r["95% CI (TEXT)"])
    out["catalog"][f"{r['STUDY ACCESSION']}_{r['STRONGEST SNP-RISK ALLELE']}"] = {
        "author": r["FIRST AUTHOR"], "trait": r["DISEASE/TRAIT"], "n": r["INITIAL SAMPLE SIZE"], "p": float(r["P-VALUE"]),
        "beta": float(r["OR or BETA"]), "ci": r["95% CI (TEXT)"]}
out["studies"] = {}
for r in tsv("studies.tsv"):
    n = int(re.match(r"([0-9,]+)", r["initial_sample_size"]).group(1).replace(",", ""))
    out["studies"][r["label"] or r["accession"]] = {"accession": r["accession"], "n": n}
# window variants with strong urinary effects but weaker CSF protein effects (outside the double threshold)
wp = tsv("window_pairs.tsv")
out["window_urine_only"] = {}
for lab in ("isoxanthopterin", "pterin"):
    sig = [r for r in wp if r[f"{lab}_p"] != "" and float(r[f"{lab}_p"]) < 1e-8]
    weak = [r for r in sig if float(r["protein_p"]) >= 1e-50]
    null = [r for r in weak if float(r["protein_p"]) > 0.05]
    out["window_urine_only"][lab] = {"n_urine_p_below_1e-8": len(sig), "n_protein_p_ge_1e-50": len(weak),
                                     "n_protein_p_above_0.05": len(null),
                                     "min_urine_p_protein_p_above_0.05": min(float(r[f"{lab}_p"]) for r in null)}
cmin = [r for r in tsv("concordance.tsv") if r["measure"] == "csf_isoxanthopterin_min_p_in_window"][0]
out["csf_isoxanthopterin_window"] = {"n_variants": int(cmin["n"]), "min_p": float(cmin["pearson_r"])}
json.dump(out, open(os.path.join(HERE, "numbers.json"), "w"), indent=1, sort_keys=True)
print(json.dumps({k: out[k] for k in ("concordance", "conditional", "gtex", "catalog", "studies", "csf_isoxanthopterin_window")},
                 indent=1)[:5000])
