"""Context for HTRA4 in humans: tissue expression, tolerance of loss-of-function variants, and the RefSeq orangutan model.

Writes results/context.tsv with
  - the five tissues with the highest Human Protein Atlas v26 consensus RNA expression (nTPM),
  - gnomAD v4.1 loss-of-function observed and expected counts, observed/expected ratio, and LOEUF (upper bound of its
    90% confidence interval) for the Ensembl MANE Select transcript,
  - whether NCBI flags the Bornean orangutan RefSeq model XP_054353714.2 as low quality, and how many indels and
    internal stops its annotation corrected.
"""
import csv
import io
import re
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "htra4_placentals" / "dl"
RES = HERE / "results"
out = []

with zipfile.ZipFile(DL / "hpa" / "rna_tissue_consensus.tsv.zip") as z:
    name = [n for n in z.namelist() if n.endswith(".tsv")][0]
    rd = csv.DictReader(io.TextIOWrapper(z.open(name)), delimiter="\t")
    hp = [(r["Tissue"], float(r["nTPM"])) for r in rd if r["Gene name"] == "HTRA4"]
if not hp:
    raise SystemExit("HTRA4 not found in the HPA table")
for t, v in sorted(hp, key=lambda x: -x[1])[:5]:
    out.append(("hpa_consensus_ntpm", t, v))

g = [r for r in csv.DictReader(open(PUBLIC / "data" / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv"), delimiter="\t")
     if r["gene"] == "HTRA4" and r["mane_select"] == "true" and r["transcript"].startswith("ENST")]
if len(g) != 1:
    raise SystemExit(f"expected one Ensembl MANE Select HTRA4 row in gnomAD, found {len(g)}")
for k in ("transcript", "lof.obs", "lof.exp", "lof.oe", "lof.oe_ci.upper"):
    out.append(("gnomad_v4.1", k, g[0][k]))

gp = open(DL / "refseq" / "XP_054353714.2.gp").read()
if "XP_054353714" not in gp:
    raise SystemExit("RefSeq record XP_054353714.2 not found")
out.append(("refseq_XP_054353714.2", "low_quality", int("LOW QUALITY PROTEIN" in gp)))
for key, pat in (("corrected_indels", r"frameshifts\s+::\s+corrected (\d+)"), ("corrected_stops", r"internal stop\s+codons\s+::\s+corrected (\d+)")):
    m = re.search(pat, gp)
    out.append(("refseq_XP_054353714.2", key, int(m.group(1)) if m else 0))
m = re.search(r"LOCUS\s+\S+\s+(\d+) aa", gp)
out.append(("refseq_XP_054353714.2", "length_aa", int(m.group(1))))

with open(RES / "context.tsv", "w") as fo:
    fo.write("source\tkey\tvalue\n")
    for r in out:
        fo.write("\t".join(map(str, r)) + "\n")
for r in out:
    print(*r, sep="\t")
