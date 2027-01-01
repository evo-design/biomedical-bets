"""Which mouse gene each orthology resource pairs with human RNF113A (and RNF113B).

Resources: Ensembl BioMart for releases 113 to 116; the Ensembl Compara 116 mouse-centred homology dump (orthology
type, percent identity, gene-order conservation score, whole-genome alignment coverage, high-confidence flag); the new
Ensembl platform's human homology file; Alliance of Genome Resources combined orthology (methods agreeing, best
score); HGNC HCOP (supporting sources); NCBI Gene orthologs; MGI homology classes.

For context, the share of all Ensembl 116 human-mouse one-to-one pairs that have a gene-order score of 0 and no
whole-genome alignment coverage, and the share flagged as not high confidence.

Writes results/orthology_calls.tsv (one row per resource and gene pair) and results/orthology_context.tsv.
"""
import gzip
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "rnf113a-ortholog-pairing"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

HUMAN = {"ENSG00000125352": "RNF113A", "ENSG00000139797": "RNF113B"}
MOUSE = {"ENSMUSG00000036537": "Rnf113a1", "ENSMUSG00000098134": "Rnf113a2"}
H_ENTREZ = {"7737": "RNF113A", "140432": "RNF113B"}
M_ENTREZ = {"69942": "Rnf113a1", "66381": "Rnf113a2"}
rows = []


def add(resource, human, mouse, call, identity=None, detail=""):
    rows.append(dict(resource=resource, human=human, mouse=mouse, call=call, identity=identity, detail=detail))


# ---------------------------------------------------------------- Ensembl BioMart, releases 113-116
for rel in (113, 114, 115, 116):
    bm = pd.read_csv(DL / "ensembl" / f"biomart_human_mouse_ens{rel}.tsv", sep="\t", dtype=str)
    bm.columns = ["hid", "hsym", "mid", "msym", "type", "pid"]
    for hid, hsym in HUMAN.items():
        sub = bm[(bm.hid == hid) & bm.mid.notna()]
        if not len(sub):
            add(f"Ensembl {rel}", hsym, "none", "no mouse orthologue")
        for r in sub.itertuples():
            add(f"Ensembl {rel}", hsym, MOUSE.get(r.mid, r.msym), r.type, float(r.pid))

# ---------------------------------------------------------------- Ensembl Compara 116, mouse-centred dump
cols = ["gene_stable_id", "homology_type", "homology_gene_stable_id", "homology_species", "identity",
        "homology_identity", "goc_score", "wga_coverage", "is_high_confidence"]
chunks = []
for ch in pd.read_csv(DL / "ensembl" / "Compara.116.mus_musculus.protein_default.homologies.tsv.gz", sep="\t",
                      usecols=cols, dtype=str, chunksize=2_000_000):
    chunks.append(ch[ch.homology_species == "homo_sapiens"])
hm = pd.concat(chunks)
if not len(hm):
    raise RuntimeError("no human rows in the Compara 116 mouse dump")
for r in hm[hm.gene_stable_id.isin(MOUSE)].itertuples():
    hsym = HUMAN.get(r.homology_gene_stable_id)
    if hsym is None:
        continue
    add("Ensembl Compara 116", hsym, MOUSE[r.gene_stable_id], r.homology_type, float(r.homology_identity),
        f"goc_score={r.goc_score}; wga_coverage={r.wga_coverage}; is_high_confidence={r.is_high_confidence}")
o2o = hm[hm.homology_type == "ortholog_one2one"].copy()
o2o["goc"] = pd.to_numeric(o2o.goc_score, errors="coerce")
o2o["wga"] = pd.to_numeric(o2o.wga_coverage, errors="coerce")
ctx = [dict(measure="ens116_one2one_pairs", value=len(o2o)),
       dict(measure="ens116_one2one_goc0_wga0", value=int(((o2o.goc == 0) & (o2o.wga == 0)).sum())),
       dict(measure="ens116_one2one_not_high_confidence", value=int((o2o.is_high_confidence == "0").sum()))]

# ---------------------------------------------------------------- new Ensembl platform (homology file, 2026_04)
ne = pd.read_csv(DL / "ensembl" / "new_platform_human_homology.tsv.gz", sep="\t", dtype=str)
ne = ne[(ne.ref_species == "mus_musculus") & (ne.query_species == "homo_sapiens")]
if not len(ne):
    raise RuntimeError("no mouse rows in the new-platform homology file")
for mid, msym in MOUSE.items():
    sub = ne[(ne.ref_gene_stable_id == mid) & ne.query_gene_stable_id.isin(HUMAN)]
    if not len(sub):
        add("Ensembl new platform", "RNF113A", msym, "no human homologue listed")
    for r in sub.itertuples():
        add("Ensembl new platform", HUMAN[r.query_gene_stable_id], msym, r.homology_type, float(r.query_perc_id))

# ---------------------------------------------------------------- Alliance combined orthology
al = pd.read_csv(DL / "alliance" / "alliance_human_mouse.tsv", sep="\t", dtype=str)
al = al[(al.Gene1SpeciesTaxonID == "NCBITaxon:9606") & (al.Gene2SpeciesTaxonID == "NCBITaxon:10090")]
for r in al[al.Gene1Symbol.isin(["RNF113A", "RNF113B"]) & al.Gene2Symbol.isin(MOUSE.values())].itertuples():
    add("Alliance", r.Gene1Symbol, r.Gene2Symbol, "best score" if r.IsBestScore == "Yes" else "not best score",
        None, f"methods={r.AlgorithmsMatch}/{r.OutOfAlgorithms}; IsBestRevScore={r.IsBestRevScore}; {r.Algorithms}")

# ---------------------------------------------------------------- HCOP
hc = pd.read_csv(DL / "hcop" / "human_mouse_hcop_fifteen_column.txt.gz", sep="\t", dtype=str)
for r in hc[hc.human_symbol.isin(["RNF113A", "RNF113B"]) & hc.mouse_symbol.isin(MOUSE.values())].itertuples():
    src = r.support.split(",")
    add("HCOP", r.human_symbol, r.mouse_symbol, f"{len(src)} sources", None, ",".join(src))

# ---------------------------------------------------------------- NCBI Gene orthologs
nc = pd.read_csv(DL / "ncbi" / "gene_orthologs_9606_10090.tsv", sep="\t", dtype=str)
nc.columns = [c.lstrip("#") for c in nc.columns]
pairs = set()
for r in nc.itertuples():
    if r.tax_id == "9606" and r.GeneID in H_ENTREZ and r.Other_GeneID in M_ENTREZ:
        pairs.add((H_ENTREZ[r.GeneID], M_ENTREZ[r.Other_GeneID]))
    if r.tax_id == "10090" and r.GeneID in M_ENTREZ and r.Other_GeneID in H_ENTREZ:
        pairs.add((H_ENTREZ[r.Other_GeneID], M_ENTREZ[r.GeneID]))
for h in ("RNF113A", "RNF113B"):
    for m in MOUSE.values():
        if (h, m) in pairs:
            add("NCBI", h, m, "ortholog")
    if not any(p[0] == h for p in pairs):
        add("NCBI", h, "none", "no mouse orthologue")

# ---------------------------------------------------------------- MGI homology classes
hom = pd.read_csv(DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hom.columns = [c.strip() for c in hom.columns]
for h in ("RNF113A", "RNF113B"):
    keys = hom[(hom["NCBI Taxon ID"] == "9606") & (hom.Symbol == h)]["DB Class Key"]
    if not len(keys):
        add("MGI", h, "none", "not in a homology class")
    for k in keys:
        cls = hom[hom["DB Class Key"] == k]
        for m in cls[cls["NCBI Taxon ID"] == "10090"].Symbol:
            nh = int((cls["NCBI Taxon ID"] == "9606").sum())
            add("MGI", h, m, f"class {k}", None, f"{nh} human and {len(cls) - nh} mouse genes in the class")

T = pd.DataFrame(rows)
T.to_csv(RES / "orthology_calls.tsv", sep="\t", index=False)
pd.DataFrame(ctx).to_csv(RES / "orthology_context.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 110)
print(T.to_string(index=False))
print(pd.DataFrame(ctx).to_string(index=False))
