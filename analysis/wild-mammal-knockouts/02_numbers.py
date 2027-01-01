"""Merge the fourteen parts' numbers into one numbers.json for the page.

numbers.json holds
  parts     each part's own numbers.json, unchanged, under its folder name;
  overview  the per-part values drawn in Fig. 1 (results/overview.tsv from 01_overview.py);
  figures   which page figure shows which part (Fig. 1 is the overview; Figs. 2 to 15 are the part figures).

Run 01_overview.py first.
"""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Page order of the parts, which is also the order of their figures (fig2.png to fig15.png): clotting and lipids;
# metabolism, inflammation, and growth signaling; pregnancy; regeneration in spiny mice.
PARTS = ["f11_bats", "angptl3_rousettes", "apoc3_leafnosed", "apoc3_camelids", "npc1l1_rhinos", "abcg8_seals",
         "map3k15_camelids", "nlrp3_molossids", "alkal1_bats", "cxcl11_canids", "htra4_placentals", "ubd_spiny",
         "folr2_spiny", "tnni3k_spiny"]

parts = {p: json.load(open(HERE / p / "numbers.json")) for p in PARTS}


def opt_int(x):
    """An integer, or None where a part does not count this value (TOGA calls for CXCL11)."""
    return int(x) if x != "" else None


overview = {}
for r in csv.DictReader(open(HERE / "results" / "overview.tsv"), delimiter="\t"):
    overview[r["part"]] = {
        "gene": r["gene"], "group": r["group"],
        "toga_lost_or_uncertain": opt_int(r["toga_k"]), "toga_examined": opt_int(r["toga_n"]),
        "toga_unit": r["toga_unit"],
        "shared_stop": int(r["stop"]), "shared_frameshift": int(r["fs"]), "shared_deletion": int(r["deletion"]),
        "direct_broken": int(r["direct_k"]), "direct_examined": int(r["direct_n"]),
        "separate_losses_min": int(r["losses_min"]), "separate_losses_label": r["losses_label"],
    }
assert list(overview) == PARTS, list(overview)

numbers = {
    "n_parts": len(PARTS),
    "figures": {"overview": "fig1.png", **{p: f"fig{i}.png" for i, p in enumerate(PARTS, start=2)}},
    "overview": overview,
    "parts": parts,
}
with open(HERE / "numbers.json", "w") as f:
    json.dump(numbers, f, indent=1, ensure_ascii=False)
    f.write("\n")
print(f"wrote {HERE / 'numbers.json'} ({len(PARTS)} parts)")
