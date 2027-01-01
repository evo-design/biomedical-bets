"""TOGA calls for HHLA2 and its receptor TMIGD2 across 681 mammal assemblies (human hg38 reference).

Reads TOGA/<order>/<dir>/loss_summ_data.tsv.gz (GENE rows: gene, call) for the assemblies in toga_assemblies.tsv and
overview.table.tsv (species, lineage, contig N50 by assembly name). TOGA gene calls: I intact, PI partially intact,
UL uncertain loss, L lost, M and PM missing and partially missing, PG paralogous projection only.

Rules
  * Species = the binomial (genus and species) of the directory token before the first "__", so that subspecies (for
    example Gorilla_gorilla_gorilla and Gorilla_gorilla) count as one species; labels of unnamed species
    ("Microcebus_sp._3_GT-2019") are kept whole. The full directory label is kept in the column "label".
  * Only assemblies listed in overview.table.tsv are used for the species tables (21 newer assemblies are not).
  * One preferred assembly per species: most intact genes (I calls), then the largest contig N50.
  * Joint classes count species with a definite call (I or L) at both genes.
  * Subsets: one species per genus (the genus member with the most intact genes, then contig N50), high-quality
    assemblies (at least 16,000 intact genes and contig N50 of at least 1 Mb), orders from the lineage.
  * Within-family permutation: among families in which either gene varies, TMIGD2 states are shuffled within each
    family (10,000 permutations, seed 320) and concordant species (both intact or both lost) are counted. Species of
    one genus share ancestry, so the test is repeated with each genus counted once per joint state (species of a
    genus with the same calls collapse to one unit; same permutation scheme, a fresh generator with the same seed).
  * Comparators: for every gene with definite calls in at least 50 TMIGD2-lost and 150 TMIGD2-intact species, the
    fraction lost among TMIGD2-lost species minus the fraction lost among TMIGD2-intact species.
  * Co-loss lineages: for each species with both genes lost, the largest taxon of its lineage (overview lineage plus
    the species) that holds no jointly callable species with both genes intact. Distinct taxa are counted. A stricter
    count also requires that the taxon hold no species with only one gene lost.
  * Assembly flips: species with more than one TOGA assembly (all 681) whose HHLA2 or TMIGD2 calls differ.

Writes results/toga_assemblies_calls.tsv, results/toga_preferred.tsv, results/classes.tsv, results/rodent_families.tsv,
results/comparators.tsv, results/colossage.tsv (co-loss lineages), results/flips.tsv, and results/toga_summary.json.
"""
import collections
import gzip
import json

import numpy as np
import pandas as pd

from common import CALLS, HHLA2, HQ_INTACT, HQ_N50, MIN_INTACT, MIN_LOST, N_PERM, RES, SEED, TMIGD2, TOGA, HERE

RES.mkdir(exist_ok=True)


def binomial(label):
    """Genus and species of a TOGA directory label; unnamed species ('Genus_sp._...') are kept whole."""
    t = label.split("_")
    return label if len(t) > 1 and t[1] == "sp." else "_".join(t[:2])


ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
ov.columns = [c.strip() for c in ov.columns]
asm_list = pd.read_csv(HERE / "toga_assemblies.tsv", sep="\t")
if len(asm_list) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(asm_list)}")

# ---- read GENE rows of every assembly into a compact code matrix
gene_ix, code_ix = {}, {}
per_asm, recs = [], []
for a in asm_list.itertuples():
    f = TOGA / a.order / a.dir / "loss_summ_data.tsv.gz"
    gi, ci = [], []
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                p = line.rstrip("\n").split("\t")
                gi.append(gene_ix.setdefault(p[1], len(gene_ix)))
                ci.append(code_ix.setdefault(p[2], len(code_ix) + 1))
    if len(gi) < 15000:
        raise SystemExit(f"{f}: only {len(gi)} GENE rows")
    per_asm.append((np.array(gi), np.array(ci, dtype=np.uint8)))
    parts = a.dir.split("__")
    recs.append(dict(order=a.order, dir=a.dir, species=binomial(parts[0]), label=parts[0],
                     common=parts[1] if len(parts) > 2 else "",
                     assembly=parts[-1], n_genes=len(gi)))
codes = {v: k for k, v in code_ix.items()}
codes[0] = "absent"
M = np.zeros((len(per_asm), len(gene_ix)), dtype=np.uint8)
for i, (gi, ci) in enumerate(per_asm):
    M[i, gi] = ci
genes = np.array(sorted(gene_ix, key=gene_ix.get))
D = pd.DataFrame(recs)
D["n_I"] = (M == code_ix["I"]).sum(axis=1)
D["HHLA2"] = [codes[c] for c in M[:, gene_ix[HHLA2]]]
D["TMIGD2"] = [codes[c] for c in M[:, gene_ix[TMIGD2]]]
D["row"] = np.arange(len(D))
o = ov.drop_duplicates("Assembly name").set_index("Assembly name")
D["contigN50"] = D.assembly.map(o["contig N50 (bp)"])
D["lineage"] = D.assembly.map(o["Taxonomic Lineage"])
D["ov_species"] = D.assembly.map(o["Species"])
print(f"tables {len(D)}, genes {len(genes)}, tables without overview match {int(D.lineage.isna().sum())}, "
      f"species labels {D.species.nunique()}")
D.drop(columns="row").to_csv(RES / "toga_assemblies_calls.tsv", sep="\t", index=False)

# ---- preferred assembly per species label
Dm = D[D.lineage.notna()].drop_duplicates("assembly")
P = (Dm.sort_values(["species", "n_I", "contigN50", "assembly"], ascending=[True, False, False, True])
     .drop_duplicates("species").copy())
ORDERS = ("Rodentia", "Chiroptera", "Carnivora", "Primates", "Lagomorpha", "Eulipotyphla", "Artiodactyla",
          "Perissodactyla", "Pholidota", "Scandentia", "Dermoptera", "Afrotheria", "Xenarthra", "Metatheria",
          "Prototheria")


def family(lin):
    for t in str(lin).split("; "):
        if t.endswith("idae"):
            return t
    return "NA"


def order(lin):
    toks = str(lin).split("; ")
    for t in toks:
        if t in ORDERS:
            return t
    return "other"


P["family"] = P.lineage.map(family)
P["clade"] = P.lineage.map(order)
P["genus"] = P.species.str.split("_").str[0]
P["joint"] = P.HHLA2 + "/" + P.TMIGD2
P.drop(columns="row").to_csv(RES / "toga_preferred.tsv", sep="\t", index=False)
print("preferred assemblies (one per species):", len(P))


def classes(X, label):
    j = X[X.HHLA2.isin(CALLS) & X.TMIGD2.isin(CALLS)]
    c = collections.Counter(zip(j.HHLA2, j.TMIGD2))
    out = dict(group=label, n=len(j), both_I=c[("I", "I")], only_TMIGD2_I=c[("L", "I")],
               only_HHLA2_I=c[("I", "L")], both_L=c[("L", "L")])
    print(out)
    return out


rows = [classes(P, "all")]
G1 = P.sort_values(["genus", "n_I", "contigN50", "species"], ascending=[True, False, False, True]).drop_duplicates("genus")
rows.append(classes(G1, "genus"))
rows.append(classes(P[(P.n_I >= HQ_INTACT) & (P.contigN50 >= HQ_N50)], "high_quality"))
for cl in ["Rodentia", "Carnivora", "Chiroptera", "Primates"]:
    rows.append(classes(P[P.lineage.str.contains(cl)], cl))
rows.append(classes(P[~P.lineage.str.contains("Rodentia|Carnivora|Chiroptera|Primates")], "other"))
pd.DataFrame(rows).to_csv(RES / "classes.tsv", sep="\t", index=False)

J = P[P.HHLA2.isin(CALLS) & P.TMIGD2.isin(CALLS)].copy()
J["state"] = J.HHLA2 + J.TMIGD2

# ---- rodent families
R = J[J.lineage.str.contains("Rodentia")]
fam_rows = []
for f_, v in R.groupby("family"):
    c = collections.Counter(v.state)
    fam_rows.append(dict(family=f_, n=len(v), II=c["II"], IL=c["IL"], LI=c["LI"], LL=c["LL"],
                         species_II=",".join(v[v.state == "II"].species), species_LL=",".join(v[v.state == "LL"].species)))
pd.DataFrame(fam_rows).sort_values(["II", "n"], ascending=False).to_csv(RES / "rodent_families.tsv", sep="\t", index=False)

# ---- within-family permutation
j = J.copy()
j["h"] = (j.HHLA2 == "I").astype(int)
j["t"] = (j.TMIGD2 == "I").astype(int)
var = j.groupby("family").filter(lambda v: v.h.nunique() > 1 or v.t.nunique() > 1)
both_vary = sum(1 for _, v in var.groupby("family") if v.h.nunique() > 1 and v.t.nunique() > 1)
obs = int((var.h == var.t).sum())
rng = np.random.default_rng(SEED)
null = []
for _ in range(N_PERM):
    tt = var.groupby("family").t.transform(lambda s: rng.permutation(s.values))
    null.append(int((var.h.values == tt.values).sum()))
null = np.array(null)
perm = dict(n_families=int(var.family.nunique()), n_species=len(var), families_both_vary=both_vary, observed=obs,
            null_mean=float(null.mean()), null_p95=float(np.percentile(null, 95)),
            p_one_sided=float((np.sum(null >= obs) + 1) / (len(null) + 1)))
print("permutation", perm)
gu = var.groupby(["family", "genus", "h", "t"]).size().reset_index(name="n_species")
obs_g = int((gu.h == gu.t).sum())
rng_g = np.random.default_rng(SEED)
null_g = np.array([int((gu.h.values == gu.groupby("family").t.transform(lambda s: rng_g.permutation(s.values)).values)
                       .sum()) for _ in range(N_PERM)])
perm_genus = dict(n_units=len(gu), n_genera=int(gu[["family", "genus"]].drop_duplicates().shape[0]), observed=obs_g,
                  null_mean=float(null_g.mean()), p_one_sided=float((np.sum(null_g >= obs_g) + 1) / (len(null_g) + 1)))
print("permutation, genus units", perm_genus)

# ---- comparator genes, conditional on TMIGD2
rowsP = P.row.values
tm = P.TMIGD2.values
Lc, Ic = code_ix["L"], code_ix["I"]
A = M[rowsP[tm == "L"]]
B = M[rowsP[tm == "I"]]
aL, aI = (A == Lc).sum(0), (A == Ic).sum(0)
bL, bI = (B == Lc).sum(0), (B == Ic).sum(0)
keep = (aL + aI >= MIN_LOST) & (bL + bI >= MIN_INTACT) & (genes != TMIGD2)
C = pd.DataFrame({"gene": genes[keep], "lost_in_tmigd2_lost": aL[keep], "called_in_tmigd2_lost": (aL + aI)[keep],
                  "lost_in_tmigd2_intact": bL[keep], "called_in_tmigd2_intact": (bL + bI)[keep]})
C["diff"] = C.lost_in_tmigd2_lost / C.called_in_tmigd2_lost - C.lost_in_tmigd2_intact / C.called_in_tmigd2_intact
C = C.sort_values(["diff", "gene"], ascending=[False, True]).reset_index(drop=True)
C["rank"] = np.arange(1, len(C) + 1)
C.to_csv(RES / "comparators.tsv", sep="\t", index=False, float_format="%.6f")
hh = C[C.gene == HHLA2].iloc[0]
print(f"comparators {len(C)}; HHLA2 rank {int(hh['rank'])}, diff {hh['diff']:.3f}; next {C['diff'].iloc[1]:.3f}")

# ---- co-loss lineages on the taxonomy


def path(r):
    return tuple(str(r.lineage).split("; ")) + (r.species,)


def lineages(blockers):
    block = set()
    for r in J[J.state.isin(blockers)].itertuples():
        p = path(r)
        for k in range(1, len(p) + 1):
            block.add(p[:k])
    out = collections.defaultdict(list)
    for r in J[J.state == "LL"].itertuples():
        p = path(r)
        k = next(k for k in range(1, len(p) + 1) if p[:k] not in block)
        out[p[:k]].append(r.species)
    return out


lin_main = lineages({"II"})
lin_strict = lineages({"II", "IL", "LI"})
lrows = []
for name, lin in (("main", lin_main), ("strict", lin_strict)):
    for node, sp in sorted(lin.items(), key=lambda kv: -len(kv[1])):
        ordr = next((t for t in node if t in ORDERS), "other")
        lrows.append(dict(rule=name, taxon=node[-1].replace("_", " "), order=ordr, n_species=len(sp),
                          path="; ".join(node), species=",".join(sp)))
pd.DataFrame(lrows).to_csv(RES / "colossage.tsv", sep="\t", index=False)
for name, lin in (("main", lin_main), ("strict", lin_strict)):
    print(name, len(lin), "lineages:", [(k[-1], len(v)) for k, v in sorted(lin.items(), key=lambda kv: -len(kv[1]))])

single = J[J.state.isin(["IL", "LI"])]
single_fams = sorted(single.family.unique())

# ---- assembly flips across all 681 tables
multi = D.groupby("species").filter(lambda x: len(x) > 1)
flip = multi.groupby("species")[["HHLA2", "TMIGD2"]].nunique().max(axis=1) > 1
multi[multi.species.isin(flip[flip].index)][["species", "assembly", "HHLA2", "TMIGD2", "n_I"]].to_csv(
    RES / "flips.tsv", sep="\t", index=False)

key_species = {}
for s in ["Cavia_porcellus", "Heterocephalus_glaber", "Mus_musculus", "Rattus_norvegicus"]:
    key_species[s] = [dict(assembly=r.assembly, HHLA2=r.HHLA2, TMIGD2=r.TMIGD2) for r in Dm[Dm.species == s].itertuples()]

summary = dict(
    n_tables=len(D), n_tables_no_overview=int(D.lineage.isna().sum()), n_assemblies_overview=len(Dm),
    n_species_labels=int(P.species.nunique()), n_genes=len(genes),
    classes={r["group"]: r for r in rows}, permutation=perm, permutation_genus=perm_genus,
    n_comparators=len(C), hhla2_rank=int(hh["rank"]), hhla2_diff=float(hh["diff"]), next_diff=float(C["diff"].iloc[1]),
    hhla2_lost_in_tmigd2_lost=int(hh.lost_in_tmigd2_lost), hhla2_called_in_tmigd2_lost=int(hh.called_in_tmigd2_lost),
    hhla2_lost_in_tmigd2_intact=int(hh.lost_in_tmigd2_intact), hhla2_called_in_tmigd2_intact=int(hh.called_in_tmigd2_intact),
    n_lineages=len(lin_main), n_lineages_strict=len(lin_strict),
    lineage_sizes=sorted((len(v) for v in lin_main.values()), reverse=True),
    n_single_gene=len(single), n_single_families=len(single_fams), single_families=single_fams,
    n_multi_assembly_species=int(multi.species.nunique()), n_flip_species=int(flip.sum()),
    rodent_families_with_II=int(sum(1 for r in fam_rows if r["II"] > 0)),
    rodent_families_with_LL=int(sum(1 for r in fam_rows if r["LL"] > 0)),
    rodent_families=len(fam_rows), key_species=key_species,
)
json.dump(summary, open(RES / "toga_summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if k not in ("classes", "key_species")}, indent=0))
