"""Minimum number of changes to glycine at RP1 793 on the mammal tree (Fitch-Hartigan parsimony).

Tree: UCSC hg38 447-way species tree, pruned to the genomes with a valid call in the 447-way alignment
(results/genome_residues_793.tsv). The bowhead whale, which is not in that alignment, is added from its own genome
(protein model confirmed on the raw scaffolds) as sister to the right whale (Eubalaena), its sister genus; the
right-whale tip's terminal branch is split in half. A second count leaves out the primate genomes.

Outputs: results/parsimony_summary.json, results/glycine_lineages.tsv (maximal all-glycine clades), and a copy of the
UCSC species tree (results/hg38.447way.scientificNames.nh.txt) for 06_numbers.py and 07_fig1.py.
"""
import json
import shutil

import pandas as pd
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade

from common import DL, RES

g = pd.read_csv(RES / "genome_residues_793.tsv", sep="\t")
g = g[g.valid]
state = dict(zip(g.genome, g.res793))
prot = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
bow = prot[prot.species == "Balaena mysticetus"].iloc[0]
raw = pd.read_csv(RES / "bowhead_raw_check.tsv", sep="\t").iloc[0]
assert bow.valid and bow.res793 == raw.res793, "bowhead model and raw scaffold disagree"
state["Balaena_mysticetus"] = bow.res793

shutil.copyfile(DL / "ucsc" / "hg38.447way.scientificNames.nh.txt", RES / "hg38.447way.scientificNames.nh.txt")
tree = Phylo.read(DL / "ucsc" / "hg38.447way.scientificNames.nh.txt", "newick")
primates = {t.name for t in tree.common_ancestor("Homo_sapiens", "Microcebus_murinus").get_terminals()}
for t in list(tree.get_terminals()):
    if t.name not in state:
        tree.prune(t)
ej = next(c for c in tree.get_terminals() if c.name == "Eubalaena_japonica")
L = ej.branch_length
ej.name, ej.branch_length = None, L / 2
ej.clades = [Clade(branch_length=L / 2, name="Eubalaena_japonica"), Clade(branch_length=L / 2, name="Balaena_mysticetus")]
assert {t.name for t in tree.get_terminals()} == set(state)


def fitch(clade, f):
    """(state set, minimum cost) by Hartigan's generalization of Fitch parsimony (unit costs, polytomies allowed)."""
    if clade.is_terminal():
        return {f(clade.name)}, 0
    sets, cost = [], 0
    for c in clade.clades:
        s, k = fitch(c, f)
        sets.append(s)
        cost += k
    counts = {}
    for s in sets:
        for x in s:
            counts[x] = counts.get(x, 0) + 1
    top = max(counts.values())
    return {x for x, n in counts.items() if n == top}, cost + len(sets) - top


root_g, n_g = fitch(tree.root, lambda n: state[n] == "G")
root_all, n_all = fitch(tree.root, lambda n: state[n])

# the same count without primate genomes
tree_np = Phylo.read(DL / "ucsc" / "hg38.447way.scientificNames.nh.txt", "newick")
keep_np = {n for n in state if n not in primates}
for t in list(tree_np.get_terminals()):
    if t.name not in keep_np:
        tree_np.prune(t)
ej = next(c for c in tree_np.get_terminals() if c.name == "Eubalaena_japonica")
L = ej.branch_length
ej.name, ej.branch_length = None, L / 2
ej.clades = [Clade(branch_length=L / 2, name="Eubalaena_japonica"), Clade(branch_length=L / 2, name="Balaena_mysticetus")]
_, n_g_np = fitch(tree_np.root, lambda n: state[n] == "G")

lineages = []


def walk(clade):
    leaves = [t.name for t in clade.get_terminals()]
    if all(state[x] == "G" for x in leaves):
        lineages.append(sorted(leaves))
        return
    for c in clade.clades:
        walk(c)


walk(tree.root)
lineages.sort(key=lambda c: (-len(c), c[0]))
pd.DataFrame([dict(lineage=i + 1, n_genomes=len(c), primate=all(x in primates for x in c), genomes=",".join(c))
              for i, c in enumerate(lineages)]).to_csv(RES / "glycine_lineages.tsv", sep="\t", index=False)

# the toothed-whale lineage: every valid odontocete genome except sperm whales (Physeteroidea)
odo = tree.common_ancestor("Tursiops_truncatus", "Kogia_breviceps")
odo_tips = [t.name for t in odo.get_terminals()]
phys = [t for t in odo_tips if t.startswith(("Kogia", "Physeter"))]
summ = dict(n_genomes_valid=int(len(state) - 1), n_tips_with_bowhead=int(len(state)), n_glycine=int(sum(v == "G" for v in state.values())),
            fitch_changes_to_glycine=int(n_g), root_is_glycine=sorted(root_g) == [True],
            fitch_changes_to_glycine_without_primates=int(n_g_np), fitch_changes_all_states=int(n_all),
            n_glycine_lineages=len(lineages), n_glycine_lineages_primate=sum(all(x in primates for x in c) for c in lineages),
            n_primate_genomes=int(sum(1 for n in state if n in primates)),
            odontocete_genomes=len(odo_tips), odontocete_glycine=sum(state[t] == "G" for t in odo_tips),
            sperm_whale_genomes={t: state[t] for t in phys},
            residue_counts_genomes=g.res793.value_counts().to_dict())
json.dump(summ, open(RES / "parsimony_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summ, indent=1))
for c in lineages:
    print(len(c), ",".join(c))
