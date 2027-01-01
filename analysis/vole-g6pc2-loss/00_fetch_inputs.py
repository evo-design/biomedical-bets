"""Download the six query proteins in queries.tsv (UniProt REST for the human proteins, NCBI E-utilities for mouse
G6pc2) and write DATA/vole-g6pc2-loss/queries.faa. Existing output is kept."""
import csv
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "vole-g6pc2-loss" / "queries.faa"
EXPECTED_LEN = {"G6PC2": 355, "Mmus_G6PC2": 355, "G6PC1": 357, "G6PC3": 346, "SPC25": 224, "ABCB11": 1321}


def get(url):
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except Exception as e:  # retry transient network errors, then fail loudly
            print(f"retry {attempt + 1} {url}: {e}", file=sys.stderr)
            time.sleep(10 * (attempt + 1))
    raise SystemExit(f"failed: {url}")


def fasta_seq(text):
    lines = text.strip().splitlines()
    if not lines or not lines[0].startswith(">"):
        raise SystemExit(f"not FASTA: {text[:200]}")
    return "".join(lines[1:])


if OUT.exists() and OUT.stat().st_size > 0:
    print(f"{OUT}: kept")
    sys.exit(0)
OUT.parent.mkdir(parents=True, exist_ok=True)
out = []
for q in csv.DictReader(open(HERE / "queries.tsv"), delimiter="\t"):
    if q["source"] == "uniprot":
        seq = fasta_seq(get(f"https://rest.uniprot.org/uniprotkb/{q['accession']}.fasta"))
    else:
        seq = fasta_seq(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta"
                            f"&retmode=text&id={q['accession']}"))
        time.sleep(0.4)
    if len(seq) != EXPECTED_LEN[q["name"]]:
        raise SystemExit(f"{q['name']} {q['accession']}: length {len(seq)}, expected {EXPECTED_LEN[q['name']]}")
    out.append(f">{q['name']}\n{seq}\n")
    print(q["name"], q["accession"], len(seq))
OUT.write_text("".join(out))
print(f"wrote {OUT}")
