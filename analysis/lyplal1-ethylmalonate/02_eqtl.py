"""Step 02: what rs12080335 does to nearby genes, and whether it tags a protein change.

- GTEx v8 portal single-tissue eQTLs for chr1_219286645_T_C_b38 (the C allele is the alternative allele, so NES is the
  effect of C). Genes are given current names: the portal's "LYPLAL1-AS1" (ENSG00000228063, GENCODE v26 name) is
  LYPLAL1-DT in GENCODE v44.
- Gene coordinates from GENCODE v44, and from the Ensembl release current at download (116), which adds a longer
  LYPLAL1 transcript.
- Variants in linkage disequilibrium with rs12080335 (r2 >= 0.8, 1000 Genomes phase 3 Europeans) and their most severe
  predicted consequence (Ensembl VEP).

Writes results/gtex_portal_eqtl.tsv, results/genes.tsv, results/ld_partners.tsv and results/numbers_02.json.
"""
import gzip
import json
import re

import pandas as pd

from common import DL, GENES, POS, PUBLIC, RESULTS, dump

num = {}

# ---------------------------------------------------------------- GTEx v8 portal eQTLs
g = pd.DataFrame(json.load(open(DL / "gtex" / "singleTissueEqtl_chr1_219286645_T_C_b38.json"))["data"])
if g.empty:
    raise SystemExit("GTEx API response has no rows")
assert (g.variantId == "chr1_219286645_T_C_b38").all()
g["gene_id"] = g.gencodeId.str.split(".").str[0]
g["gene"] = g.gene_id.map(GENES).fillna(g.geneSymbol)
g = g.rename(columns={"geneSymbol": "gtex_symbol", "tissueSiteDetailId": "tissue", "pValue": "p"})
g = g[["gene", "gene_id", "gtex_symbol", "tissue", "nes", "p"]].sort_values(["gene", "p", "tissue"])
g.to_csv(RESULTS / "gtex_portal_eqtl.tsv", sep="\t", index=False, float_format="%.6g")
for gid, name in (("ENSG00000143353", "lyplal1"), ("ENSG00000228063", "lyplal1_dt")):
    s = g[g.gene_id == gid]
    num[f"gtex_{name}_n_tissues"] = len(s)
    num[f"gtex_{name}_n_up"] = int((s.nes > 0).sum())
    num[f"gtex_{name}_n_down"] = int((s.nes < 0).sum())
    num[f"gtex_{name}_nes_min"] = round(float(s.nes.min()), 3)
    num[f"gtex_{name}_nes_max"] = round(float(s.nes.max()), 3)
    best = s.loc[s.p.idxmin()]
    num[f"gtex_{name}_min_p"] = float(f"{best.p:.3g}")
    num[f"gtex_{name}_min_p_tissue"] = best.tissue
    num[f"gtex_{name}_min_p_nes"] = round(float(best.nes), 3)
    num[f"gtex_{name}_portal_symbol"] = s.gtex_symbol.iloc[0]
num["gtex_other_genes"] = sorted(set(g.gene) - {"LYPLAL1", "LYPLAL1-DT"})
fib = g[(g.gene_id == "ENSG00000143353") & (g.tissue == "Cells_Cultured_fibroblasts")]
num["gtex_lyplal1_fibroblast_p"] = float(f"{fib.p.iloc[0]:.3g}")
art = g[(g.gene_id == "ENSG00000143353") & (g.tissue == "Artery_Tibial")]
num["gtex_lyplal1_artery_tibial_p"] = float(f"{art.p.iloc[0]:.2g}")
num["gtex_lyplal1_artery_tibial_nes"] = round(float(art.nes.iloc[0]), 3)

# ---------------------------------------------------------------- gene coordinates
rows, chr1 = [], []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t", 9)
        if x[0] != "chr1" or x[2] != "gene":
            continue
        gid = re.search(r'gene_id "([^".]+)', x[8]).group(1)
        chr1.append({"gene_id": gid, "gene": re.search(r'gene_name "([^"]+)"', x[8]).group(1),
                     "type": re.search(r'gene_type "([^"]+)"', x[8]).group(1), "start": int(x[3]), "end": int(x[4])})
        if gid in GENES:
            rows.append({"gene": GENES[gid], "gene_id": gid, "source": "GENCODE v44", "start": int(x[3]),
                         "end": int(x[4]), "strand": x[6]})
# GENCODE v44 genes overlapping the CLSA p < 1e-8 block (from step 01), and the nearest protein-coding genes outside it
L1 = json.load(open(RESULTS / "numbers_01.json"))
b0, b1 = L1["clsa_block_start"], L1["clsa_block_end"]
chr1 = pd.DataFrame(chr1)
blk = chr1[(chr1.end >= b0) & (chr1.start <= b1)].sort_values("start")
blk.to_csv(RESULTS / "block_genes.tsv", sep="\t", index=False)
pc = blk[blk.type == "protein_coding"]
num["block_n_genes"] = int(len(blk))
num["block_protein_coding"] = pc.gene.tolist()
num["block_n_protein_coding"] = int(len(pc))
num["block_gene_types"] = {k: int(v) for k, v in blk.type.value_counts().sort_index().items()}
allpc = chr1[chr1.type == "protein_coding"]
left = allpc[allpc.end < b0].sort_values("end").iloc[-1]
right = allpc[allpc.start > b1].sort_values("start").iloc[0]
num["block_nearest_pc_left"], num["block_nearest_pc_left_kb"] = left.gene, round((b0 - left.end) / 1000)
num["block_nearest_pc_right"], num["block_nearest_pc_right_kb"] = right.gene, round((right.start - b1) / 1000)
for gid in GENES:
    e = json.load(open(DL / "ensembl" / f"lookup_{gid}.json"))
    rows.append({"gene": GENES[gid], "gene_id": gid, "source": "Ensembl", "start": int(e["start"]), "end": int(e["end"]),
                 "strand": "+" if e["strand"] == 1 else "-"})
genes = pd.DataFrame(rows).sort_values(["gene", "source"])
if len(genes) != 6:
    raise SystemExit(f"expected 3 genes in each source, got {len(genes)} rows")
genes.to_csv(RESULTS / "genes.tsv", sep="\t", index=False)
G = genes.set_index(["gene", "source"])
num["ensembl_release"] = int(json.load(open(DL / "ensembl" / "info_data.json"))["releases"][0])
v44 = G.loc[("LYPLAL1", "GENCODE v44")]
num["lyplal1_v44_start"], num["lyplal1_v44_end"] = int(v44.start), int(v44.end)
num["index_kb_past_lyplal1_v44_end"] = round((POS - v44.end) / 1000)
ens = G.loc[("LYPLAL1", "Ensembl")]
num["lyplal1_ensembl_end"] = int(ens.end)
num["index_inside_ensembl_lyplal1"] = bool(ens.start <= POS <= ens.end)
as1 = G.loc[("LYPLAL1-AS1", "GENCODE v44")]
num["lyplal1_as1_v44_start"] = int(as1.start)
num["index_kb_to_lyplal1_as1"] = round((as1.start - POS) / 1000)
dt = G.loc[("LYPLAL1-DT", "GENCODE v44")]
num["lyplal1_dt_v44_start"], num["lyplal1_dt_v44_end"] = int(dt.start), int(dt.end)

# ---------------------------------------------------------------- linkage disequilibrium partners and consequences
ld = pd.DataFrame(json.load(open(DL / "ensembl" / "ld_rs12080335_EUR_r2_0.8.json")))
ld["r2"] = ld.r2.astype(float)
vep = {v["id"]: v for v in json.load(open(DL / "ensembl" / "vep_ld_partners.json"))}
PROTEIN = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion",
           "inframe_deletion", "protein_altering_variant", "splice_acceptor_variant", "splice_donor_variant"}
out = []
for v in sorted({"rs12080335"} | set(ld.variation2)):
    if v not in vep:
        print(f"WARNING no VEP record for {v}")
        out.append({"variant": v, "r2": ld.set_index("variation2").r2.get(v, 1.0), "most_severe": "not returned",
                    "protein_altering": False, "genes": ""})
        continue
    rec = vep[v]
    tc = rec.get("transcript_consequences", [])
    terms = {t for c in tc for t in c.get("consequence_terms", [])}
    out.append({"variant": v, "r2": ld.set_index("variation2").r2.get(v, 1.0), "most_severe": rec["most_severe_consequence"],
                "protein_altering": bool(terms & PROTEIN),
                "genes": ",".join(sorted({c.get("gene_symbol", "") for c in tc if c.get("gene_symbol")}))})
out = pd.DataFrame(out).sort_values("variant")
out.to_csv(RESULTS / "ld_partners.tsv", sep="\t", index=False, float_format="%.4g")
num["ld_n_partners"] = int(len(ld))
num["ld_r2_threshold"] = 0.8
num["ld_n_protein_altering"] = int(out.protein_altering.sum())
num["ld_n_no_vep"] = int((out.most_severe == "not returned").sum())
num["ld_consequence_counts"] = {k: int(v) for k, v in out.most_severe.value_counts().sort_index().items()}

dump(num, "numbers_02.json")
print(g.to_string(index=False))
print(genes.to_string(index=False))
print(out.most_severe.value_counts().to_string())
