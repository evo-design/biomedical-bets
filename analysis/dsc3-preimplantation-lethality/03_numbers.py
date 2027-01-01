"""Merge results/*.json into numbers.json, with the derived values shown on the web page.

    python3 -I analysis/dsc3-preimplantation-lethality/03_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "dsc3-preimplantation-lethality"
m = json.loads((A / "results/mouse.json").read_text())
g = json.loads((A / "results/gnomad.json").read_text())
st = m["impc"]["stages"]
d = {f"hom_pct_{k.replace('.', '_').replace('-', '_').replace(' ', '_')}": 100 * v["hom_frac"] for k, v in st.items()}
d.update({f"hom_ci_pct_{k.replace('.', '_').replace('-', '_').replace(' ', '_')}": [100 * v["hom_ci_lo"], 100 * v["hom_ci_hi"]]
          for k, v in st.items()})
d["e12_e15_hom_pct"] = 100 * m["impc"]["e12_e15_hom"] / m["impc"]["e12_e15_total"]
d["mendelian_pct"] = 25
d["weaning_expected_hom"] = st["before weaning"]["hom_expected"]
d["truncated_residues_leu710"] = g["length"] - g["published_leu710"]["stop_codon"] + 1
out = {"mouse": m, "gnomad": g, "derived": d}
(A / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1))
