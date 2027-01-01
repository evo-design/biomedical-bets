"""Summarize the Logan per-run contigs that span the ABCG8 codon 163 site (logan/<run>.flank.tsv).

The flank patterns allow the variants seen in Phocini assemblies, so they also match a few unrelated sequences. A hit
spans the codon 163 site only if the sequence between the flanks contains the conserved CCAACCT just upstream of the
site and the flank distance is 27 (intact sequence) or 23 (net 4-base deletion); other hits are kept as "off-target"
and are not counted. The k-mer abundance of each contig (the "ka:f:" tag, the mean count of its k-mers in the run's
reads) shows how many reads support it. Writes

  results/logan_contigs.tsv   every spanning contig: run, species, group, contig, abundance, distance, allele, segment
  results/logan_runs.tsv      per run: contigs scanned, spanning contigs, and how many carry each allele
"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "abcg8_seals" / "logan"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ALLELE = {27: "intact", 23: "deletion"}

SITE = "CCAACCT"


def call(dist, seg):
    if dist in ALLELE and SITE in seg:
        return ALLELE[dist]
    return "off-target"


contigs, runs = [], []
for r in csv.DictReader(open(HERE / "logan_runs.tsv"), delimiter="\t"):
    lines = (D / f"{r['run']}.flank.tsv").read_text().splitlines()
    scanned = [x for x in lines if x.startswith("# contigs scanned")]
    if not scanned:
        raise RuntimeError(f"{r['run']}: scan did not finish")
    n_scanned = int(scanned[0].split("\t")[1])
    hits = [x.split("\t") for x in lines[1:] if not x.startswith("#")]
    seen = set()
    for run, header, strand, dist, seg in hits:
        cid = header.split()[0]
        if cid in seen:
            continue
        seen.add(cid)
        ka = [t for t in header.split() if t.startswith("ka:f:")]
        contigs.append(dict(run=run, species=r["species"], common_name=r["common_name"], group=r["group"],
                            contig=cid, abundance=float(ka[0][5:]) if ka else float("nan"), strand=strand,
                            distance=int(dist), allele=call(int(dist), seg), segment=seg))
    mine = [c for c in contigs if c["run"] == r["run"] and c["allele"] != "off-target"]
    runs.append(dict(run=r["run"], species=r["species"], common_name=r["common_name"], group=r["group"],
                     contigs_scanned=n_scanned, spanning=len(mine),
                     deletion=sum(c["allele"] == "deletion" for c in mine),
                     intact=sum(c["allele"] == "intact" for c in mine),
                     off_target=sum(c["run"] == r["run"] and c["allele"] == "off-target" for c in contigs)))

for name, rows, cols in (("logan_contigs.tsv", contigs, ["run", "species", "common_name", "group", "contig",
                                                         "abundance", "strand", "distance", "allele", "segment"]),
                         ("logan_runs.tsv", runs, list(runs[0]))):
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
for r in runs:
    print(r)
    if r["deletion"] and r["intact"]:
        print(f"WARNING: {r['run']} has contigs with both alleles")
