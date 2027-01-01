"""Read the public TOGA calls for TNNI3K in every rodent assembly.

TOGA (Kirilenko et al. 2023) projects each human transcript onto a query genome and classifies the projection as
intact (I), partially intact (PI), uncertain loss (UL), lost (L), missing (M), partially missing (PM), or paralogous
projection (PG). This step reads the human (hg38) reference tables for the order Rodentia and keeps the rows for
TNNI3K, gene ENSG00000116783 and its single scored transcript ENST00000326637.

Inputs : DATA/wild-mammal-knockouts/tnni3k_spiny/toga/dirs_Rodentia.txt (the directory listing) and
         DATA/wild-mammal-knockouts/tnni3k_spiny/toga/<directory>/loss_summ_data.tsv.gz
Output : results/toga_tnni3k.tsv, one row per TOGA assembly, with the group of the species in assemblies.tsv
"""
from pathlib import Path
import gzip
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA

TOGA = DATA / "wild-mammal-knockouts" / HERE.name / "toga"
RESULTS = HERE / "results"
GENE, TRANSCRIPT = "ENSG00000116783", "ENST00000326637.TNNI3K"


def calls(path):
    """Return the TRANSCRIPT and GENE classes for TNNI3K in one loss summary."""
    found = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            kind, name, call = line.rstrip("\n").split("\t")
            if (kind, name) in (("TRANSCRIPT", TRANSCRIPT), ("GENE", GENE)):
                if kind in found:
                    raise ValueError(f"two {kind} rows for TNNI3K in {path}")
                found[kind] = call
    return found.get("TRANSCRIPT", "absent"), found.get("GENE", "absent")


def main():
    groups = pd.read_table(HERE / "assemblies.tsv")
    groups = groups[groups.group != "repeat assembly"].set_index("species").group
    dirs = [d.strip() for d in (TOGA / "dirs_Rodentia.txt").read_text().splitlines() if d.strip()]
    rows = []
    for d in dirs:
        species, common, assembly = d.split("__")
        species = species.replace("_", " ")
        transcript, gene = calls(TOGA / d / "loss_summ_data.tsv.gz")
        if transcript == "absent":
            print(f"warning: no TNNI3K transcript row for {d}", file=sys.stderr)
        rows.append(dict(directory=d, species=species, common_name=common.replace("_", " "), assembly=assembly,
                         group=groups.get(species, ""), transcript_call=transcript, gene_call=gene))
    table = pd.DataFrame(rows).sort_values(["species", "assembly"])
    RESULTS.mkdir(exist_ok=True)
    table.to_csv(RESULTS / "toga_tnni3k.tsv", sep="\t", index=False)
    print(table[table.group != ""].to_string(index=False))


if __name__ == "__main__":
    main()
