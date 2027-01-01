"""The lifespan regression of 05_pgls.py repeated over every aligned genome with AnAge values, with leave-outs.

Genomes: every genome with a valid call at 793 in the 447-way alignment (step 02), including human, plus the bowhead
from its own genome (step 01), placed beside the right whale as in step 03 (the two split the Eubalaena japonica
terminal branch in half). AnAge entry: the genome's own name, otherwise the entry given in anage_synonyms.tsv (subspecies
and genome labels, the same species under another name, and species split from an AnAge species). Each AnAge entry
enters once: a genome whose name matches an entry exactly keeps it, and the synonym table maps no other genome to an
entry that is already used. Genomes without an entry, or whose entry lacks maximum longevity or weight, are left out.
Model, trait, and tree handling are those of the panel (pgls_model.py).

Fits: all genomes; without the bowhead; without cetaceans (the 447-way clade of Tursiops truncatus and Balaenoptera
acutorostrata, plus the bowhead); without each Figure 1B group that leaves at least two carriers; and the first three
again with only exact names and same-species mappings (no former members of a species).

Outputs: results/pgls_genomes_species.tsv (every genome: group, residue, AnAge entry, mapping, LR, used),
results/pgls_genomes_site.tsv (fits), results/pgls_genomes_summary.json.
"""
import json

import numpy as np
import pandas as pd
from Bio import Phylo

from common import DL, HERE, RES, residue_groups
from pgls_model import BMTree, anage_mammals, gls, longevity_residual

BOWHEAD = "Balaena_mysticetus"

gen = pd.read_csv(RES / "genome_residues_793.tsv", sep="\t")
gen = gen[gen.valid]
prot = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
bow = prot[prot.species == "Balaena mysticetus"].iloc[0]
assert bow.valid
calls = dict(zip(gen.genome, gen.res793))
assert BOWHEAD not in calls
calls[BOWHEAD] = bow.res793
placement = {g: g for g in calls}
placement[BOWHEAD] = "Eubalaena_japonica"

full = Phylo.read(DL / "ucsc" / "hg38.447way.scientificNames.nh.txt", "newick")
group_of = {}
for name, members in residue_groups(full, calls):
    for m in members:
        if m in calls:
            assert m not in group_of
            group_of[m] = name
cetaceans = {t.name for t in full.common_ancestor("Tursiops_truncatus", "Balaenoptera_acutorostrata").get_terminals()} | {BOWHEAD}

# AnAge mapping
an, slope, icpt, n_fit = anage_mammals()
syn = pd.read_csv(HERE / "anage_synonyms.tsv", sep="\t")
assert syn.genome.is_unique and syn.anage.is_unique
assert set(syn.kind) <= {"genome label", "same species", "former member"}
assert not set(syn.genome) - set(calls), sorted(set(syn.genome) - set(calls))
assert not set(syn.genome) & set(an.index), "a synonym row overrides an exact AnAge name"
assert not set(syn.anage) & set(calls), "a synonym row maps to an entry that an aligned genome matches exactly"
syn_entry = dict(zip(syn.genome, syn.anage))
syn_kind = dict(zip(syn.genome, syn.kind))
rows = []
for g in sorted(calls):
    entry = g if g in an.index else syn_entry.get(g)
    mapping = "exact" if g in an.index else syn_kind.get(g, "no AnAge entry")
    lr = longevity_residual(an, slope, icpt, entry) if entry else None
    rows.append(dict(genome=g, group=group_of[g], cetacean=g in cetaceans, res793=calls[g], anage=entry or "",
                     mapping=mapping, LR=np.nan if lr is None else lr, used=lr is not None))
res = pd.DataFrame(rows)
assert res[res.used].anage.is_unique
res.to_csv(RES / "pgls_genomes_species.tsv", sep="\t", index=False)
use = res[res.used].rename(columns={"genome": "species"}).reset_index(drop=True)

bm = BMTree({s: placement[s] for s in use.species})
fits = [gls(bm, use, "all genomes"),
        gls(bm, use[use.species != BOWHEAD], "without bowhead"),
        gls(bm, use[~use.cetacean], "without cetaceans")]
for name in [n for n, _ in residue_groups(full, calls)]:
    sub = use[use.group != name]
    if (sub.res793 == "G").sum() >= 2 and len(sub) < len(use):
        fits.append(gls(bm, sub, f"without {name}"))
strict = use[use.mapping != "former member"]
fits += [gls(bm, strict, "same-species mapping"),
         gls(bm, strict[strict.species != BOWHEAD], "same-species mapping, without bowhead"),
         gls(bm, strict[~strict.cetacean], "same-species mapping, without cetaceans")]
# 10 significant digits: the large covariance inverses differ in the last bits between machines
fits = pd.DataFrame(fits)
for c in ["beta", "se", "t", "p"]:
    fits[c] = [float(f"{x:.10g}") for x in fits[c]]
fits.to_csv(RES / "pgls_genomes_site.tsv", sep="\t", index=False)

summ = dict(n_genomes=int(len(res)), n_aligned=int(len(res) - 1), n_used=int(len(use)),
            n_no_entry=int((res.mapping == "no AnAge entry").sum()),
            n_entry_without_values=int(((res.mapping != "no AnAge entry") & ~res.used).sum()),
            mapping_used=use.mapping.value_counts().to_dict(), residues=use.res793.value_counts().to_dict(),
            carriers=sorted(use.species[use.res793 == "G"]),
            glycine_not_used=sorted(res.genome[(res.res793 == "G") & ~res.used]),
            n_cetaceans_used=int(use.cetacean.sum()), anage_n_mammals=n_fit,
            fits=fits.set_index("model")[["n", "carriers", "beta", "t", "p"]].to_dict("index"))
json.dump(summ, open(RES / "pgls_genomes_summary.json", "w"), indent=1, sort_keys=True)
print(fits.to_string())
print(json.dumps({k: v for k, v in summ.items() if k != "fits"}, indent=1))
