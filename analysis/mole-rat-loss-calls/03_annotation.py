"""Two independent annotations of the claim genes.

1. NCBI RefSeq annotation of the 2025 long-read assembly (GCF_053883595.1): for each of the eight genes, every mRNA
   model with its encoded protein length and the RNA-seq support statement NCBI attaches to it ("N% coverage of the
   annotated genomic feature by RNAseq alignments, including K samples with support for all annotated introns").
2. TOGA gene classes against human hg38 for two naked mole-rat assemblies (hetGla2 and HLhetGla3): I intact,
   PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing, PG paralogous projection.
Writes results/refseq_models.tsv, results/refseq_support.tsv, and results/toga_classes.tsv.
"""
import gzip
import re
import urllib.parse

import pandas as pd

from common import CLAIM_GENES, DATA, EIGHT, RES

roles = pd.read_csv(RES / "query_roles.tsv", sep="\t")
hlen = dict(zip(roles[roles.role == "claim"].symbol, roles[roles.role == "claim"].length))

# 1. RefSeq models
want = {g.upper(): g for g in EIGHT}
mrna, cds = {}, {}
with gzip.open(DATA / "genomes/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.gff.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("mRNA", "CDS"):
            continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        g = want.get(at.get("gene", "").upper())
        if g is None:
            continue
        if f[2] == "mRNA":
            ev = urllib.parse.unquote(at.get("model_evidence", ""))
            m1 = re.search(r"(\d+)% coverage of the annotated genomic feature by RNAseq", ev)
            m2 = re.search(r"including (\d+) samples? with support for all annotated introns", ev)
            mrna[at["ID"]] = dict(gene=g, mrna=at.get("Name"), product=urllib.parse.unquote(at.get("product", "")),
                                  rnaseq_coverage=int(m1.group(1)) if m1 else None,
                                  samples_all_introns=int(m2.group(1)) if m2 else 0,
                                  partial=at.get("partial", ""), exception=urllib.parse.unquote(at.get("exception", "")),
                                  contig=f[0])
        else:
            cds.setdefault(at["Parent"], 0)
            cds[at["Parent"]] += int(f[4]) - int(f[3]) + 1
rows = []
for k, v in mrna.items():
    if k not in cds:
        continue
    aa = cds[k] // 3 - 1
    rows.append(dict(**v, protein_aa=aa, human_aa=hlen[v["gene"]], frac_human_length=round(aa / hlen[v["gene"]], 4),
                     low_quality="LOW QUALITY" in v["product"].upper()))
R = pd.DataFrame(rows).sort_values(["gene", "mrna"]).reset_index(drop=True)
R.to_csv(RES / "refseq_models.tsv", sep="\t", index=False)
sup = []
for g in EIGHT:
    r = R[R.gene == g]
    full = r[r.frac_human_length >= 0.9]
    sup.append(dict(gene=g, n_models=len(r), n_full_length=len(full),
                    max_samples_all_introns_full_length=int(full.samples_all_introns.max()) if len(full) else 0,
                    max_rnaseq_coverage_full_length=int(full.rnaseq_coverage.max()) if len(full) and full.rnaseq_coverage.notna().any() else None,
                    any_low_quality=bool(r.low_quality.any()), any_exception=bool((r.exception != "").any())))
SUP = pd.DataFrame(sup)
SUP.to_csv(RES / "refseq_support.tsv", sep="\t", index=False)
print(SUP.to_string())

# curated RefSeq record of naked mole-rat Azin2: review status, source sequence, and encoded protein length
gb = open(DATA / "ref/NM_001293743.1.gb").read()
m = re.search(r"/translation=\"([A-Z\s]+)\"", gb)
cur = dict(record="NM_001293743.1", reviewed="REVIEWED REFSEQ" in gb,
           derived_from=re.search(r"derived from\s+(\S+?)\.?\s", gb).group(1).rstrip("."),
           protein_aa=len(re.sub(r"\s", "", m.group(1))), human_aa=hlen["AZIN2"])
pd.DataFrame([cur]).to_csv(RES / "curated_azin2.tsv", sep="\t", index=False)
print(cur)

# 2. TOGA gene classes (GENE rows are keyed by Ensembl gene ID)
ms = pd.read_csv(DATA / "ref/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"]
ensg = dict(zip(ms.symbol, ms.Ensembl_Gene.str.split(".").str[0]))
T = []
for a in ["hetGla2", "HLhetGla3"]:
    cls = {}
    with gzip.open(DATA / f"toga/{a}/loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] == "GENE":
                cls[p[1]] = p[2]
    if not cls:
        raise SystemExit(f"no GENE rows in TOGA table for {a}")
    for g in CLAIM_GENES:
        T.append(dict(gene=g, toga_assembly=a, ensembl_gene=ensg.get(g, ""), toga_class=cls.get(ensg.get(g, ""), "absent")))
T = pd.DataFrame(T)
T.to_csv(RES / "toga_classes.tsv", sep="\t", index=False)
print(T.pivot(index="gene", columns="toga_assembly", values="toga_class").loc[EIGHT].to_string())
