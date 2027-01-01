"""TOGA copy counts of CST7 (cystatin F) and of every other gene across 53 Muroidea assemblies.

TOGA (Kirilenko et al. 2023) projects each human gene onto a query genome; orthologsClassification.tsv.gz lists the
query-genome gene loci it assigns to each human gene (one2one, one2many, and so on), and loss_summ_data.tsv.gz gives a
status for each projection (I intact, PI partly intact, UL uncertain loss, L lost, M missing, ...).

For CST7 (ENSG00000077984) this script counts, per assembly, the orthologous query loci and those with at least one
intact projection. For every human gene it also counts the orthologous query loci per assembly, to ask how many genes
share CST7's pattern: at least 2 loci in every spiny-mouse (Acomys) assembly and at most 1 in every other Muroidea
assembly.

Writes results/toga_cst7.tsv (one row per assembly), results/toga_acomys_only_duplications.tsv, and
results/toga_summary.tsv (number of human genes with orthology calls, and of Acomys-only duplications).
"""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "spiny-mouse-cst7" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
CST7 = "ENSG00000077984"

overview = {r["Assembly name"]: r for r in csv.DictReader(open(DL / "overview.table.tsv"), delimiter="\t")}
assemblies = [r for r in csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t")]
if len(assemblies) != 53:
    raise SystemExit(f"expected 53 Muroidea assemblies, found {len(assemblies)}")


def subfamily(lin):
    for k in ("Deomyinae", "Gerbillinae", "Murinae", "Cricetidae", "Spalacidae", "Nesomyidae"):
        if k in lin:
            return k
    return "other Muroidea"


rows, loci_by_asm = [], {}
symbols = defaultdict(set)   # human gene ID -> gene symbols carried by its TOGA transcript IDs (ENST....SYMBOL)
for a in assemblies:
    d = DL / a["order"] / a["dir"]
    asm = a["dir"].split("__")[-1]
    ov = overview[asm]
    pstat, gstat = {}, None
    with gzip.open(d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            lvl, ident, s = line.rstrip("\n").split("\t")[:3]
            if lvl == "PROJECTION" and ".CST7." in ident:
                pstat[ident] = s
            elif lvl == "GENE" and ident == CST7:
                gstat = s
    loci = defaultdict(set)
    cst7_loci, cst7_intact = set(), set()
    with gzip.open(d / "orthologsClassification.tsv.gz", "rt") as fh:
        header = next(fh).rstrip("\n").split("\t")
        ix = {k: header.index(k) for k in ("t_gene", "t_transcript", "q_gene", "q_transcript")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            g, qg = f[ix["t_gene"]], f[ix["q_gene"]]
            symbols[g].add(f[ix["t_transcript"]].split(".", 1)[1])
            if qg in ("", "None"):
                continue
            loci[g].add(qg)
            if g == CST7:
                cst7_loci.add(qg)
                if pstat.get(f[ix["q_transcript"]]) == "I":
                    cst7_intact.add(qg)
    if not loci:
        raise SystemExit(f"{d}: no orthology rows")
    loci_by_asm[a["dir"]] = {g: len(v) for g, v in loci.items()}
    lin = ov.get("Taxonomic Lineage", "")
    rows.append(dict(dir=a["dir"], assembly=asm, species=ov.get("Species") or a["dir"].split("__")[0].replace("_", " "),
                     subfamily=subfamily(lin), acomys=int("Acomys" in a["dir"]), cst7_status=gstat or "NA",
                     cst7_loci=len(cst7_loci), cst7_intact_loci=len(cst7_intact)))
    print(a["dir"], gstat, len(cst7_loci), len(cst7_intact), flush=True)

with open(RES / "toga_cst7.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

aco = [r["dir"] for r in rows if r["acomys"]]
oth = [r["dir"] for r in rows if not r["acomys"]]
genes = sorted(set().union(*(set(v) for v in loci_by_asm.values())))
hits = [g for g in genes if all(loci_by_asm[d].get(g, 0) >= 2 for d in aco) and all(loci_by_asm[d].get(g, 0) <= 1 for d in oth)]
for g in hits:
    if len(symbols[g]) != 1:
        raise SystemExit(f"{g}: TOGA transcript IDs carry {len(symbols[g])} gene symbols: {sorted(symbols[g])}")
with open(RES / "toga_acomys_only_duplications.tsv", "w") as fo:
    fo.write("gene\tsymbol\t" + "\t".join(aco) + "\n")
    for g in hits:
        fo.write(g + "\t" + next(iter(symbols[g])) + "\t" + "\t".join(str(loci_by_asm[d].get(g, 0)) for d in aco) + "\n")
with open(RES / "toga_summary.tsv", "w") as fo:
    fo.write(f"genes_with_orthology_calls\t{len(genes)}\nacomys_only_duplications\t{len(hits)}\n")
print(f"genes {len(genes)}; Acomys-only duplications {len(hits)}: {hits}")
