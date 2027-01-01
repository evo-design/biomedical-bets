"""Merge results/*.json into numbers.json, with the derived values the web page shows.

    python3 -I analysis/col9a3-retinal-detachment/04_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "col9a3-retinal-detachment"
R = A / "results"
lof = json.load(open(R / "lof.json"))
reg = json.load(open(R / "region.json"))
ukb = json.load(open(R / "ukb.json"))
gene = json.load(open(R / "col9a3_gene.json"))

STOP = 62838758
exon = [e for e in gene["cds"] if e[0] <= STOP <= e[1]]
if len(exon) != 1:
    raise SystemExit("ERROR: the stop-gained position is not inside exactly one coding exon")
idx = gene["cds"].index(exon[0])
cds_pos = sum(e - s + 1 for s, e in gene["cds"][:idx]) + STOP - exon[0][0] + 1
sv = gene["stop_variant"]
if cds_pos != sv["cds_start"] or (cds_pos + 2) // 3 != sv["protein_start"] or sv["exon"] != f"{idx + 1}/{len(gene['cds'])}":
    raise SystemExit(f"ERROR: transcript arithmetic ({cds_pos}, exon {idx + 1}) disagrees with VEP ({sv})")
m = ukb["masks"]["COL9A3_pLoF"]
car = m["carrier_cases"] + m["carrier_controls"]
N = ukb["n_cases"] + ukb["n_controls"]
d = {
    "stop_exon_index_1based": idx + 1,
    "n_coding_exons": len(gene["cds"]),
    "stop_nt_after_in_exon": exon[0][1] - STOP,        # gene on the plus strand: exon bases 3' of the variant
    "stop_codon_number": (cds_pos + 2) // 3,
    "stop_protein_length": sum(e - s + 1 for s, e in gene["cds"]) // 3 - 1,
    "stop_in_last_or_penultimate_exon": idx >= len(gene["cds"]) - 2,
    "fg_allele_freq_pct": 100 * reg["stop"]["H7_RETINALBREAK"]["af"],
    "ukb_carriers": car,
    "ukb_n_exomes": N,
    "ukb_pct_carriers_affected": 100 * m["carrier_cases"] / car,
    "ukb_pct_noncarriers_affected": 100 * (ukb["n_cases"] - m["carrier_cases"]) / (N - car),
    "ukb_phewas_bonferroni_p": 0.05 / ukb["phewas_n_tests"],
    "fg_phewas_bonferroni_p": lof["genes"]["COL9A3"]["bonferroni_p"],
    "ukb_caf_pct": 100 * ukb["qc_pLoF"]["CAF"],
    "ukb_carriers_est_caf": ukb["carriers_est_caf"],
    "fg_top10_rank": {e["PHENO"]: i + 1 for i, e in enumerate(lof["genes"]["COL9A3"]["top10"])},
}
out = {"lof": lof, "region": reg, "ukb": ukb, "gene": gene, "derived": d}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps(d, indent=1))
