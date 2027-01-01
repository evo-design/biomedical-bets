#!/usr/bin/env python3
"""Build the strict consensus one-to-one human-mouse set and find the genes that legacy Ensembl Compara leaves without
a mouse ortholog.

Universe: HGNC protein-coding genes with an Ensembl ID that BioMart 116 lists. A gene is in the strict base if (1) its
MGI homology classes, pooled, give it exactly one mouse partner and that partner exactly one human gene, (2) NCBI
Orthologs pairs it with the same mouse gene, and (3) at least 3 HCOP resources other than Ensembl support the pair.
A base gene is a gap gene if the BioMart table of a release lists no mouse ortholog for it. Also builds the control
pool (base genes whose single Ensembl 116 one-to-one ortholog is the MGI partner), maps genes to the proteins that
Compara 116 uses, and checks the new Ensembl platform's homology file.

Writes results/gene_table.tsv, results/gap_genes.tsv, results/strict_summary.tsv, results/named_genes.tsv.
"""
import collections
import pandas as pd
from common import (DATA, RES, RELEASES, COMPARA_HUMAN, COMPARA_MOUSE, MIN_HCOP, POS_HUMAN, POS_MOUSE, NAMED)

RES.mkdir(exist_ok=True)
summ = []
def S(key, value):
    summ.append(dict(key=key, value=value)); print(key, value, flush=True)

hg = pd.read_csv(DATA / "hgnc/hgnc_complete_set.txt.gz", sep="\t", dtype=str, low_memory=False)
pc = hg[(hg.locus_group == "protein-coding gene") & hg.ensembl_gene_id.notna()].copy()
U = set(pc.ensembl_gene_id)
hgnc2ens = dict(zip(pc.hgnc_id, pc.ensembl_gene_id)); ens2sym = dict(zip(pc.ensembl_gene_id, pc.symbol))
sym2ens = dict(zip(pc.symbol, pc.ensembl_gene_id))
ent2ens = {e: g for e, g in zip(pc.entrez_id, pc.ensembl_gene_id) if isinstance(e, str)}
S("hgnc_protein_coding", len(U))

present, listed, bm = {}, {}, {}
for r in RELEASES:
    t = pd.read_csv(DATA / f"biomart/bm_human_mouse_ens{r}.tsv", sep="\t", dtype=str)
    t.columns = ["hg", "hsym", "mg", "msym", "otype", "pid"]
    bm[r] = t
    listed[r] = set(t.hg) & U
    present[r] = set(t.dropna(subset=["mg"]).hg) & U
    S(f"biomart_{r}_listed", len(listed[r])); S(f"biomart_{r}_with_mouse", len(present[r]))
t116 = bm[116].dropna(subset=["mg"])
o2o = t116[t116.otype == "ortholog_one2one"]
h_o2o = collections.defaultdict(set)
for a, b in zip(o2o.hg, o2o.mg):
    h_o2o[a].add(b)

# MGI: partners pooled over every homology class of a gene
hom = pd.read_csv(DATA / "mgi/HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hom.columns = [c.strip() for c in hom.columns]
h_partners = collections.defaultdict(set); m_partners = collections.defaultdict(set)
m_entrez, m_sym = {}, {}
for key, g in hom.groupby("DB Class Key", sort=True):
    h = g[g["NCBI Taxon ID"] == "9606"]; m = g[g["NCBI Taxon ID"] == "10090"]
    hs = [hgnc2ens[x] for x in h["HGNC ID"].dropna() if x in hgnc2ens]
    for _, mr in m.iterrows():
        m_entrez[mr["Mouse MGI ID"]] = mr["EntrezGene ID"]; m_sym[mr["Mouse MGI ID"]] = mr["Symbol"]
    for e in hs:
        for mid in m["Mouse MGI ID"]:
            h_partners[e].add(mid); m_partners[mid].add(e)
union11 = {e for e in h_partners if len(h_partners[e]) == 1 and len(m_partners[next(iter(h_partners[e]))]) == 1}
mono = {e: next(iter(h_partners[e])) for e in union11}
S("mgi_one_to_one", len(union11))

nc = pd.read_csv(DATA / "ncbi/ncbi_orthologs_9606_10090.tsv", sep="\t", dtype=str)
nc.columns = ["tax", "gid", "rel", "otax", "ogid"]
ncbi = collections.defaultdict(set)
for r in nc.itertuples():
    hgid, mgid = (r.gid, r.ogid) if r.tax == "9606" else (r.ogid, r.gid)
    if hgid in ent2ens:
        ncbi[ent2ens[hgid]].add(mgid)
hc = pd.read_csv(DATA / "hcop/human_mouse_hcop_fifteen_column.txt.gz", sep="\t", dtype=str)
hc = hc[hc.human_ensembl_gene.isin(U)].copy()
hc["n_nonens"] = hc.support.str.split(",").map(lambda s: len([x for x in s if x != "Ensembl"]))
hcop_pair, hcop_mens = {}, {}
for r in hc.itertuples():
    k = (r.human_ensembl_gene, r.mgi_id)
    hcop_pair[k] = max(hcop_pair.get(k, -1), r.n_nonens)
    if isinstance(r.mouse_ensembl_gene, str) and r.mouse_ensembl_gene.startswith("ENSMUSG"):
        hcop_mens[r.mgi_id] = r.mouse_ensembl_gene

def strict_ok(e):
    if e not in union11:
        return False
    mid = mono[e]
    return (m_entrez.get(mid) in ncbi.get(e, set())) and hcop_pair.get((e, mid), 0) >= MIN_HCOP
base = {e for e in listed[116] if strict_ok(e)}
gap = {e for e in base if e not in present[116]}
pers = {e for e in gap if all(e not in present[r] for r in RELEASES)}
S("strict_base", len(base)); S("gap_116", len(gap))
for r in RELEASES:
    S(f"gap_release_{r}", len({e for e in base if e not in present[r]}))
S("gap_all_four_releases", len({e for e in base if all(e not in present[r] for r in RELEASES)}))
S("gap_116_persistent", len(pers))

# mouse Ensembl IDs of MGI partners (MGI MRK_ENSEMBL first, HCOP second)
mrk = pd.read_csv(DATA / "mgi/MRK_ENSEMBL.rpt.gz", sep="\t", header=None, dtype=str)
mgi2ens = dict(zip(mrk[0], mrk[5])); msym2mgi = dict(zip(mrk[1], mrk[0]))
def mouse_ens(mid):
    return mgi2ens.get(mid) or hcop_mens.get(mid)

pool = {e for e in base - gap if mouse_ens(mono[e]) and mouse_ens(mono[e]) in h_o2o.get(e, set()) and len(h_o2o[e]) == 1}
S("control_pool", len(pool))

def compara_prot(path, keep):
    d = {}
    for ch in pd.read_csv(path, sep="\t", chunksize=3_000_000, usecols=["gene_stable_id", "protein_stable_id"], dtype=str):
        ch = ch[ch.gene_stable_id.isin(keep)].drop_duplicates()
        for g, p in zip(ch.gene_stable_id, ch.protein_stable_id):
            d.setdefault(g, set()).add(p)
    return d
pos_h_ens = [sym2ens[s] for s in POS_HUMAN]
pos_m_ens = [mgi2ens[msym2mgi[s]] for s in POS_MOUSE]
hkeep = set(base) | set(pos_h_ens)
mkeep = {mouse_ens(mono[e]) for e in base if mouse_ens(mono[e])} | set(pos_m_ens)
hprot = compara_prot(COMPARA_HUMAN, hkeep)
mprot = compara_prot(COMPARA_MOUSE, mkeep)
if any(len(v) > 1 for v in hprot.values()) or any(len(v) > 1 for v in mprot.values()):
    raise SystemExit("a gene maps to more than one Compara protein")

# new Ensembl platform: does the human gene have a mouse homolog, and is it the MGI partner?
ne = pd.read_csv(DATA / "newplat/homology.tsv.gz", sep="\t", dtype=str)
nm = ne[(ne.ref_species == "mus_musculus") & (ne.query_species == "homo_sapiens")]
# a homolog is the MGI partner if its gene name or its gene stable ID matches (some mouse genes have no name)
nid = nm.groupby("query_gene_stable_id").ref_gene_stable_id.apply(set).to_dict()
nsym = nm.dropna(subset=["ref_gene_name"]).groupby("query_gene_stable_id").ref_gene_name.apply(set).to_dict()
nlab = nm.assign(lab=nm.ref_gene_name.fillna(nm.ref_gene_stable_id)).groupby("query_gene_stable_id").lab.apply(set).to_dict()
restored = {e for e in gap if e in nid}
restored_mgi = {e for e in restored if m_sym[mono[e]] in nsym.get(e, set()) or mouse_ens(mono[e]) in nid[e]}
S("newplat_restored", len(restored)); S("newplat_restored_mgi_partner", len(restored_mgi))
S("newplat_own_gap_in_base", len({e for e in base if e not in nid}))

rows = []
for e in sorted(base):
    mid = mono[e]; me = mouse_ens(mid)
    rows.append(dict(ensg=e, symbol=ens2sym[e], mgi_id=mid, mgi_symbol=m_sym.get(mid), mouse_ensg=me,
                     group="gap" if e in gap else ("pool" if e in pool else "base_other"), persistent=e in pers,
                     present_rel=",".join(str(r) for r in RELEASES if e in present[r]),
                     hprot=next(iter(hprot.get(e, [""]))), mprot=next(iter(mprot.get(me, [""]))) if me else "",
                     newplat_mouse=";".join(sorted(nlab.get(e, []))), newplat_restored=e in restored,
                     newplat_mgi_partner=e in restored_mgi))
for hs, he, ms, me in zip(POS_HUMAN, pos_h_ens, POS_MOUSE, pos_m_ens):
    rows.append(dict(ensg=he, symbol=hs, mgi_id=msym2mgi[ms], mgi_symbol=ms, mouse_ensg=me, group="poscontrol",
                     persistent=False, present_rel="", hprot=next(iter(hprot.get(he, [""]))),
                     mprot=next(iter(mprot.get(me, [""]))), newplat_mouse="", newplat_restored=False, newplat_mgi_partner=False))
df = pd.DataFrame(rows)
df.to_csv(RES / "gene_table.tsv", sep="\t", index=False)
df[df.group == "gap"].drop(columns=["group"]).to_csv(RES / "gap_genes.tsv", sep="\t", index=False)
named = df[df.symbol.isin(NAMED)][["symbol", "group", "present_rel", "newplat_mouse", "newplat_mgi_partner"]]
named.to_csv(RES / "named_genes.tsv", sep="\t", index=False)
print(named.to_string())
pd.DataFrame(summ).to_csv(RES / "strict_summary.tsv", sep="\t", index=False)
