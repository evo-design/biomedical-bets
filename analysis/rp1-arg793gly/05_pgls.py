"""Is glycine at RP1 793 associated with long life for body size across a panel of eutherians, and does that rest on
one species? Phylogenetic generalized least squares (Brownian motion) of the longevity residual on glycine carriage.

Species: the 55 eutherians listed in lifespan_species.tsv (species, clade, and the species' own tip or a close relative
in the 447-way tree), plus human. The panel is the species set of a residue-level longevity scan of public mammal
proteomes: eutherians with a public annotated proteome, used as given (05b_pgls_genomes.py repeats the regression over
every aligned genome). Residue at 793: the species' own RefSeq protein call from step 01 (the bowhead from
its own genome) when valid, otherwise its own genome call in the 447-way alignment from step 02 when valid; species
with neither are left out. Tree: the 447-way species tree; species sharing a tip form a polytomy that splits the tip's
terminal branch in half. Trait LR = residual of log10(maximum longevity) on log10(adult weight), OLS over all AnAge
(build 15) mammals with both values. Model LR ~ 1 + I(G); two-sided t-test, df = n - 2 (pgls_model.py).

Outputs: results/pgls_site.tsv (fits), results/pgls_species.tsv (residues, sources, LR), results/pgls_summary.json.
"""
import json

import numpy as np
import pandas as pd

from common import HERE, RES
from pgls_model import BMTree, anage_mammals, gls, longevity_residual

sp = pd.read_csv(HERE / "lifespan_species.tsv", sep="\t")
n_listed = len(sp)
sp = pd.concat([sp, pd.DataFrame([dict(species="Homo_sapiens", clade="Primates", tree_tip="Homo_sapiens")])], ignore_index=True)
assert sp.species.is_unique
bm = BMTree(dict(zip(sp.species, sp.tree_tip)))

# trait; AnAge entries read for five panel species whose own entry is missing or lacks a value (see README)
an, slope, icpt, n_fit = anage_mammals()
syn = {"Fukomys_damarensis": "Cryptomys_damarensis", "Nannospalax_galili": "Spalax_ehrenbergi", "Physeter_catodon": "Physeter_macrocephalus",
       "Pongo_abelii": "Pongo_pygmaeus", "Acomys_russatus": "Acomys_cahirinus"}
lr = {}
for s in sp.species:
    v = longevity_residual(an, slope, icpt, syn.get(s, s))
    if v is not None:
        lr[s] = v

# residues: own RefSeq call (01), else own genome call (02); human is the reference (Arg)
prot = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
prot_call = {s.replace(" ", "_"): (r, src) for s, r, src, v in zip(prot.species, prot.res793, prot.source, prot.valid) if v}
gen = pd.read_csv(RES / "genome_residues_793.tsv", sep="\t")
gen_call = {s: r for s, r, v in zip(gen.genome, gen.res793, gen.valid) if v}
rows = []
for s, clade in zip(sp.species, sp.clade):
    if s == "Homo_sapiens":
        res793, source = "R", "reference"
    elif s in prot_call:
        res793, source = prot_call[s]
    elif s in gen_call:
        res793, source = gen_call[s], "447-way genome"
    else:
        res793, source = "", "no valid call"
    rows.append(dict(species=s, clade=clade, res793=res793, source=source, valid=source != "no valid call",
                     LR=lr.get(s, np.nan)))
res = pd.DataFrame(rows).sort_values(["clade", "species"]).reset_index(drop=True)
res.to_csv(RES / "pgls_species.tsv", sep="\t", index=False)
use = res[res.valid & res.LR.notna()].reset_index(drop=True)


fits = [gls(bm, use, "all species"),
        gls(bm, use[use.species != "Balaena_mysticetus"], "without bowhead"),
        gls(bm, use[use.clade != "Cetacea"], "without cetaceans")]
for c in sorted(set(use.clade) - {"Cetacea"}):
    sub = use[use.clade != c]
    if (sub.res793 == "G").sum() >= 2:
        fits.append(gls(bm, sub, f"without {c}"))
fits = pd.DataFrame(fits)
fits.to_csv(RES / "pgls_site.tsv", sep="\t", index=False)
summ = dict(anage_n_mammals=n_fit, allometry_slope=slope, n_species_listed=n_listed,
            n_species_with_call=int(res.valid.sum()), n_valid_with_LR=int(len(use)),
            residues=use.res793.value_counts().to_dict(), sources=use.source.value_counts().to_dict(),
            carriers=sorted(use.species[use.res793 == "G"]),
            LR_bowhead=lr["Balaena_mysticetus"], LR_right_whale=lr["Eubalaena_glacialis"],
            fits=fits.set_index("model")[["n", "carriers", "t", "p"]].to_dict("index"))
json.dump(summ, open(RES / "pgls_summary.json", "w"), indent=1, sort_keys=True)
print(fits.to_string())
print(json.dumps({k: v for k, v in summ.items() if k != "fits"}, indent=1))
