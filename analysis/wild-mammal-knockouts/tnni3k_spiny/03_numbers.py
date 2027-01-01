"""Collect the values in the text and the figure, counting each species once."""
from pathlib import Path
import json
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
all_loci = pd.read_table(RESULTS / "loci.tsv", index_col=0)
loci = all_loci[all_loci.group != "repeat assembly"]
ac = loci[loci.group == "spiny mouse"]
alt = all_loci[all_loci.group == "repeat assembly"].squeeze()
win = pd.read_table(RESULTS / "windows.tsv")
early = win[win.split_residue == 50].set_index("label")
# A one-base difference within the C tract after the first four codons.
shorter = early.loc["Aco_percivali", "first_bases"]
longer = early.loc["Aco_cahirinus", "first_bases"]
assert shorter[:12] + "C" + shorter[12:-1] == longer
assert early.loc["Aco_russatus", "first_bases"] == shorter
assert early.loc[alt.name, "first_bases"] == longer
same = early.loc[ac.index].first_bases == longer
stop_rows = win[(win.label.isin(ac.index)) & (win.stop > 0)].copy()
stop_rows["projected"] = stop_rows.split_residue + stop_rows.stop
assert set(stop_rows.label) == set(ac.index)
dna = pd.read_table(RESULTS / "nucleotide.tsv")
counts = dna.groupby("label").recovered.sum()
mid = dna[dna.segment.between(12, 17)]
block = mid.groupby("label").recovered.sum()
controls = loci[loci.group == "murine"]
numbers = {
    "assemblies": len(all_loci), "species": len(loci), "species_per_group": loci.group.value_counts().to_dict(),
    "spiny_flanked": int(ac.flanked.sum()), "flanked_genomes": int(loci.flanked.sum()),
    "spiny_span_in_kb": [round(ac.width.min()/1000), round(ac.width.max()/1000)],
    "same_early_insertion": int(same.sum()), "projected_stops": stop_rows.projected.to_list(),
    "repeat_assembly_shifts": {ref: int(alt[ref + "_shifts"]) for ref in ("mouse", "human")},
    "coding_segments": int(dna.segment.max()), "control_segments_found": counts.loc[controls.index].to_dict(),
    "segments_found": counts.to_dict(), "segments_12_to_17_found": block.to_dict(),
    "same_insertion_and_no_middle_hits": int((same & (block.loc[ac.index] == 0)).sum()),
    "sensitivity_middle_hits_evalue_point_one": int(
        ((mid.label.isin(same[same].index)) & (mid.evalue <= .1)).sum()),
    "any_segment_hits": int(dna.recovered.sum())
}
for ref in ["mouse", "human"]:
    shift = ac[ref + "_shifts"]
    span = ac[ref + "_span"]
    clean = loci[ref + "_clean"] > 0
    numbers[ref] = {
        "length": int(ac[ref + "_length"].iloc[0]),
        "spiny_shift_range": [int(shift.min()), int(shift.max())],
        "spiny_shifts": shift.to_dict(), "spiny_total_shifts": int(shift.sum()),
        "spiny_full_span": int((span == 1).sum()), "spiny_min_span_pct": round(100*span.min(), 1),
        "spiny_overlapping": int(ac[ref + "_overlap"].sum()),
        "spiny_clean": int(clean.loc[ac.index].sum()),
        "murine_clean": int(clean.loc[controls.index].sum()),
        "great_gerbil_span_pct": round(100*loci.loc["Rhombomys_opimus", ref + "_span"], 1),
        "gerbil_clean": int(clean[loci.group == "gerbil"].sum()),
        "gerbil_disrupted": int(((loci.group == "gerbil") & (loci[ref + "_span"] > .90)
                                 & (loci[ref + "_shifts"] > 0) & ~clean).sum())
    }
# Public TOGA calls (02_toga.py), by assembly; species merge subspecies labels into their binomial name.
toga = pd.read_table(RESULTS / "toga_tnni3k.tsv", keep_default_na=False)
toga["binomial"] = toga.species.str.split().str[:2].str.join(" ")
toga_spiny = toga[toga.binomial.str.startswith("Acomys ")]
toga_other = toga[~toga.binomial.str.startswith("Acomys ") & (toga.group != "gerbil")]
numbers["toga"] = {
    "rodent_assemblies": len(toga), "rodent_species": int(toga.binomial.nunique()),
    "spiny_assemblies": len(toga_spiny),
    "spiny_calls": dict(zip(toga_spiny.assembly, toga_spiny.transcript_call)),
    "spiny_lost_or_uncertain": int(toga_spiny.transcript_call.isin(["L", "UL"]).sum()),
    "gerbil_calls": dict(zip(toga[toga.group == "gerbil"].binomial, toga[toga.group == "gerbil"].transcript_call)),
    "murine_control_calls": dict(zip(toga[toga.group == "murine"].assembly,
                                     toga[toga.group == "murine"].transcript_call)),
    "golden_hamster_calls": dict(zip(toga[toga.binomial == "Mesocricetus auratus"].assembly,
                                     toga[toga.binomial == "Mesocricetus auratus"].transcript_call)),
    "other_rodent_species_lost": int(toga_other[toga_other.transcript_call == "L"].binomial.nunique()),
    "other_rodent_species_lost_names": sorted(toga_other[toga_other.transcript_call == "L"].binomial.unique())
}
(HERE / "numbers.json").write_text(json.dumps(numbers, indent=2) + "\n")
