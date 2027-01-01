"""Merge results/*.json into numbers.json, with the derived values shown on the web page.

    python3 -I analysis/fam151a-zygotic-knockouts/03_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "fam151a-zygotic-knockouts"
z = json.loads((A / "results/zga.json").read_text())
g = json.loads((A / "results/gnomad.json").read_text())
m = g["main"]
d = {
    "main_af_exome_pct": 100 * m["af_exome"], "main_af_genome_pct": 100 * m["af_genome"],
    "fin_genome_hom_pct": 100 * g["max_group_hom_freq"]["hom_freq"],
    "fin_exome_af_pct": 100 * g["by_group"]["exome|fin"]["af"], "nfe_exome_af_pct": 100 * g["by_group"]["exome|nfe"]["af"],
    "fin_exome_ratio": g["by_group"]["exome|fin"]["hom"] / g["by_group"]["exome|fin"]["hom_exp"],
    "nfe_exome_ratio": g["by_group"]["exome|nfe"]["hom"] / g["by_group"]["exome|nfe"]["hom_exp"],
    "main_share_of_hom_pct": 100 * m["hom_total"] / g["hom_total"],
    "e3_frac_pct": 100 * z["fam151a"]["e3_frac"], "frac_8cell_ge5_pct": 100 * z["fam151a"]["frac_8cell_ge5"],
    "codons_lost_main": g["length"] - m["last_codon"],
    "people_exome_genome": m["n_people_exome"] + m["n_people_genome"],
}
a, b = (int(x) for x in m["hgvsc"].replace("c.", "").replace("del", "").split("_"))
d["main_deletion_bp"] = b - a + 1
out = {"zga": z, "gnomad": g, "derived": d}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(d, indent=1))
