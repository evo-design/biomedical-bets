"""Merge the per-step number files into numbers.json; every number quoted on the page is traceable here."""
import json

from common import HERE, RES

num = {k: json.load(open(RES / f"numbers_{i:02d}.json")) for i, k in [(2, "coloc"), (3, "exon"), (4, "gwas"), (5, "eqtl")]}
t = num["coloc"]["tally"]
num["derived"] = dict(
    exon_gtex_same_pct=100 * t["cassette exon::GTEx_v10"]["same"] / (t["cassette exon::GTEx_v10"]["same"] + t["cassette exon::GTEx_v10"]["opposite"]),
    mane_gtex_opposite_pct=100 * t["MANE transcript::GTEx_v10"]["opposite"] / (t["MANE transcript::GTEx_v10"]["same"] + t["MANE transcript::GTEx_v10"]["opposite"]),
    exon_independent_same=t["cassette exon::ROSMAP"]["same"] + t["cassette exon::BrainSeq"]["same"],
    exon_independent_opposite=t["cassette exon::ROSMAP"]["opposite"] + t["cassette exon::BrainSeq"]["opposite"],
    exon_gtex_opposite_other=num["coloc"]["cassette exon::odd_rows"] - num["coloc"]["cassette exon::odd_rows_urine_gbb"],
    signed={k: v["same"] + v["opposite"] for k, v in t.items()},
    protein_fraction_pct=100 * num["exon"]["first_stop_aa"] / num["exon"]["mane_protein_aa"],
    # splicing QTLs of the junctions that include or skip the exon, over all QTL sources
    junction_signed={f: num["coloc"][f"{f}::all"]["same"] + num["coloc"][f"{f}::all"]["opposite"]
                     for f in ("inclusion junction", "skipping junction")},
    junction_tissues_n=len(set(num["coloc"]["inclusion junction::tissues"])
                           | set(num["coloc"]["skipping junction::tissues"])),
)
with open(HERE / "numbers.json", "w") as f:
    json.dump(num, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote numbers.json")
