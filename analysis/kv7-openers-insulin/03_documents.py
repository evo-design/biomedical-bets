"""Search the clinical documents of two Kv7 openers for glucose-related terms (writes results/document_terms.tsv).

Documents: the final US prescribing information for ezogabine (POTIGA, revised May 2016), the EU product information
for retigabine (Trobalt), and the full texts of the phase 2b and phase 3 (X-TOLE2) trials of azetukalner (XEN1101).
PDFs are converted with pdftotext (poppler); the trial XML files are stripped of tags. Terms are matched case-insensitively as word stems. Two terms
that every document should contain (dizziness, somnolence) serve as positive controls for the text extraction.
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
OUT = A / "results"
OUT.mkdir(exist_ok=True)
DOCS = DATA / "kv7-openers-insulin" / "dl" / "docs"
TERMS = {"glucose": r"glucose", "glycemia or glycaemia": r"glyc(a)?emi", "hyperglycemia": r"hyperglyc",
         "hypoglycemia": r"hypoglyc", "diabetes": r"diabet", "insulin": r"insulin",
         "dizziness (control)": r"dizziness", "somnolence (control)": r"somnolence"}
FILES = [("ezogabine US label (2016)", "potiga_label_2016.pdf"),
         ("retigabine EU product information", "trobalt_product_information.pdf"),
         ("azetukalner phase 2b trial", "xtole_PMC10562989.xml"),
         ("azetukalner phase 3 trial", "xtole2_PMC13749231.xml")]


def text(path):
    if path.suffix == ".pdf":
        if shutil.which("pdftotext") is None:
            raise SystemExit("pdftotext (poppler) is required")
        out = subprocess.run(["pdftotext", "-layout", str(path), "-"], check=True, capture_output=True, text=True).stdout
    else:
        out = re.sub(r"<[^>]+>", " ", path.read_text(errors="replace"))
    out = re.sub(r"\s+", " ", out)
    if len(out) < 10000:
        raise SystemExit(f"{path.name}: only {len(out)} characters of text")
    return out


rows = []
for name, fn in FILES:
    t = text(DOCS / fn)
    for term, pat in TERMS.items():
        rows.append(dict(document=name, file=fn, term=term, hits=len(re.findall(pat, t, flags=re.I)), characters=len(t)))
d = pd.DataFrame(rows)
for name, s in d.groupby("document"):
    if (s[s.term.str.contains("control")].hits == 0).any():
        raise SystemExit(f"{name}: a control term was not found; text extraction failed")
d.to_csv(OUT / "document_terms.tsv", sep="\t", index=False)
print(d.pivot(index="term", columns="document", values="hits"))
