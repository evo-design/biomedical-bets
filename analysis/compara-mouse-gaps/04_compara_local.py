#!/usr/bin/env python3
"""Where do the gap pairs sit in the Compara 116 dumps? For every gap and control pair: is the mouse partner in the
mouse dump at all, do the human gene and the mouse partner share an ortholog in any third species (usually, but not
always, a sign of one gene tree), is the mouse partner paired with another human gene, and does the human gene have a rat ortholog.

Writes results/compara_local.tsv.
"""
import collections
import pandas as pd
from common import RES, COMPARA_HUMAN, COMPARA_MOUSE

idt = pd.read_csv(RES / "identity.tsv", sep="\t", dtype=str)
idt = idt[idt.group.isin(["gap", "control"])]
H = set(idt.ensg); M = set(idt.mouse_ensg.dropna())
cols = ["gene_stable_id", "homology_type", "homology_gene_stable_id", "homology_species"]
def collect(path, keep):
    orth = collections.defaultdict(set); species = collections.defaultdict(set)
    human_partners = collections.defaultdict(set); present = set()
    for ch in pd.read_csv(path, sep="\t", chunksize=3_000_000, usecols=cols, dtype=str):
        ch = ch[ch.gene_stable_id.isin(keep)]
        present |= set(ch.gene_stable_id)
        o = ch[ch.homology_type.str.startswith("ortholog")]
        for g, hg, sp in zip(o.gene_stable_id, o.homology_gene_stable_id, o.homology_species):
            orth[g].add(hg); species[g].add(sp)
            if sp == "homo_sapiens":
                human_partners[g].add(hg)
    return orth, species, human_partners, present
ho, hsp, _, hpres = collect(COMPARA_HUMAN, H)
mo, msp, mhum, mpres = collect(COMPARA_MOUSE, M)
rows = []
for r in idt.itertuples():
    m = r.mouse_ensg if isinstance(r.mouse_ensg, str) else None
    shared = (ho.get(r.ensg, set()) & mo.get(m, set())) if m else set()
    rows.append(dict(group=r.group, ensg=r.ensg, symbol=r.symbol, mgi_symbol=r.mgi_symbol, mouse_ensg=m,
                     mouse_in_compara=(m in mpres) if m else False, n_shared_third_species=len(shared),
                     mouse_partner_paired_to_other_human=";".join(sorted(mhum.get(m, set()) - {r.ensg})) if m else "",
                     human_has_rat_orthologue="rattus_norvegicus" in hsp.get(r.ensg, set())))
df = pd.DataFrame(rows)
df.to_csv(RES / "compara_local.tsv", sep="\t", index=False)
for g in ["gap", "control"]:
    s = df[df.group == g]
    print(g, len(s), "partner absent", int((~s.mouse_in_compara).sum()), "shared third", int((s.n_shared_third_species > 0).sum()),
          "paired other human", int((s.mouse_partner_paired_to_other_human != "").sum()), "rat", int(s.human_has_rat_orthologue.sum()))
