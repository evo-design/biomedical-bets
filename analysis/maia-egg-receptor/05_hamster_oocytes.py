"""Step 5: FCRL and Fc receptor genes in golden hamster oocytes (GSE164656, GV oocytes, raw counts on Ensembl
MesAur1.0 genes; wild-type and heterozygous control samples only).

Hamster genes are the Ensembl Compara (release 116) orthologues of the human genes; expression is counts per million
(CPM) per sample, and the percentile of each gene's mean CPM among all genes with at least one count.
The four golden hamster RefSeq proteins compared with the antibody immunogen in step 6 (Fcrl1, Fcrl2, Fcrl6, and
LOC101842634) are placed on Ensembl MesAur1.0 genes by their best BLASTP match (highest bit score) among the Ensembl
release 116 hamster peptides. Compara links no hamster gene to human FCRL6, so the Fcrl6 match is checked against the
one-to-one golden hamster orthologue of mouse Fcrl6. BLASTP binary from BLASTP (default: on PATH).
Outputs: results/hamster_oocytes.tsv, results/hamster_oocytes_refseq.tsv
"""
import gzip
import os
import subprocess

import pandas as pd

from common import DL, WORK, load_json, write_tsv

BLASTP = os.environ.get("BLASTP", "blastp")

c = pd.read_csv(DL / "geo" / "GSE164656_ensembl.99.MesAur1.0.Piwil3_Tex101.from_RefSeq.raw_counts.oocyte.txt.gz",
                sep=r"\s+", index_col=0)
ctrl = [x for x in c.columns if "_WT_" in x or "_HET_" in x]
cpm = c[ctrl] / c[ctrl].sum() * 1e6
mean = cpm.mean(axis=1)
expressed = mean[c[ctrl].sum(axis=1) > 0]
rows = []
for g in ["IZUMO1R", "ZP2", "ZP3", "FCRL5", "FCRL1", "FCGR2B", "FCGR3A", "FCGRT"]:
    hom = load_json(DL / "api" / f"ensembl_maur_{g}.json")["data"][0]["homologies"]
    if not hom:
        print(f"WARNING: no golden hamster orthologue of {g}")
        continue
    for h in hom:
        gid = h["id"]
        if gid not in cpm.index:
            print(f"WARNING: {g} orthologue {gid} absent from the count table")
            continue
        v = cpm.loc[gid]
        rows.append({"human_gene": g, "hamster_gene": gid, "type": h["type"], "n_samples": len(ctrl),
                     "n_ge1_cpm": int((v >= 1).sum()), "mean_cpm": v.mean(), "max_cpm": v.max(),
                     "pct_among_expressed": 100 * (expressed < mean[gid]).mean()})
write_tsv(pd.DataFrame(rows), "hamster_oocytes.tsv")
print(pd.DataFrame(rows).to_string(index=False))


def stats(gid):
    v = cpm.loc[gid]
    return {"n_samples": len(ctrl), "n_ge1_cpm": int((v >= 1).sum()), "mean_cpm": v.mean(), "max_cpm": v.max(),
            "pct_among_expressed": 100 * (expressed < mean[gid]).mean()}


# RefSeq hamster proteins of step 6 -> Ensembl genes, by best BLASTP match among Ensembl release 116 peptides.
pep = WORK / "hamster_pep" / "Mesocricetus_auratus.MesAur1.0.pep.all.fa"
pep.parent.mkdir(parents=True, exist_ok=True)
pep_gene = {}
with gzip.open(DL / "ensembl" / "Mesocricetus_auratus.MesAur1.0.pep.all.fa.gz", "rt") as fh, open(pep, "w") as out:
    for line in fh:
        if line.startswith(">"):
            f = line[1:].split()
            pep_gene[f[0]] = (next(x for x in f if x.startswith("gene:")).split(":")[1].split(".")[0],
                              next((x.split(":")[1] for x in f if x.startswith("gene_symbol:")), ""))
        out.write(line)
rrows = []
for name in ["LOC101842634", "Fcrl1", "Fcrl2", "Fcrl6"]:
    q = DL / "api" / f"seq_Mau_{name}.fasta"
    res = subprocess.run([BLASTP, "-query", str(q), "-subject", str(pep), "-outfmt",
                          "6 sseqid pident length qlen slen bitscore evalue"], capture_output=True, text=True, check=True)
    hits = [ln.split("\t") for ln in res.stdout.strip().splitlines()]
    if not hits:
        raise SystemExit(f"ERROR: no BLASTP hit for hamster {name}")
    best = sorted(hits, key=lambda h: (-float(h[5]), h[0]))[0]
    gid, sym = pep_gene[best[0]]
    if gid not in cpm.index:
        raise SystemExit(f"ERROR: best Ensembl match {gid} of hamster {name} is absent from the count table")
    rrows.append({"refseq_name": name, "refseq_protein": q.read_text().split()[0].lstrip(">"),
                  "ensembl_peptide": best[0], "ensembl_gene": gid, "ensembl_symbol": sym,
                  "pident": float(best[1]), "aln_length": int(best[2]), "query_length": int(best[3]),
                  "bits": float(best[5]), **stats(gid)})
rr = pd.DataFrame(rrows)
# the two proteins with Ensembl ortholog links must land on those genes
ens = pd.DataFrame(rows).set_index("human_gene").hamster_gene
assert rr.set_index("refseq_name").loc["LOC101842634", "ensembl_gene"] == ens["FCRL5"]
assert rr.set_index("refseq_name").loc["Fcrl1", "ensembl_gene"] == ens["FCRL1"]
# hamster Fcrl6 must land on the one-to-one orthologue of mouse Fcrl6 (no human FCRL6 link exists in Compara)
fc6 = load_json(DL / "api" / "ensembl_maur_mmu_Fcrl6.json")["data"][0]["homologies"]
if len(fc6) != 1 or fc6[0]["type"] != "ortholog_one2one":
    raise SystemExit(f"ERROR: expected one one-to-one hamster orthologue of mouse Fcrl6, found {fc6}")
assert rr.set_index("refseq_name").loc["Fcrl6", "ensembl_gene"] == fc6[0]["id"]
write_tsv(rr, "hamster_oocytes_refseq.tsv")
print(rr.to_string(index=False))
