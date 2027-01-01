"""Parse Table 1 of Lee et al. 2020 J Biol Chem (PMC7573272) from the article page.

Table 1 grades 56 human GPI-anchored proteins by their sensitivity to PGAP6 overexpression in HEK293 cells (High,
Medium, Low, Resistant). Output: results/lee2020_table1.tsv (no, protein, gene, sensitivity). Fails unless exactly 56
rows with one of the four grades are found."""
import html
import re
import sys

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

A = REPO / "analysis/pigc-gpi-proteins"
SRC = DATA / "pigc-gpi-proteins/dl/lee2020/PMC7573272.html"


def main():
    page = SRC.read_text(encoding="utf-8", errors="replace")
    rows = []
    for tab in re.findall(r"<table.*?</table>", page, flags=re.S):
        if "CRIPTO" not in tab:
            continue
        for tr in re.findall(r"<tr.*?</tr>", tab, flags=re.S):
            cells = [html.unescape(re.sub(r"<[^>]+>", "", c)).strip()
                     for c in re.findall(r"<t[dh].*?</t[dh]>", tr, flags=re.S)]
            if len(cells) == 4 and cells[0].isdigit():
                rows.append(cells)
    df = pd.DataFrame(rows, columns=["no", "protein", "gene", "sensitivity"])
    if len(df) != 56 or not df.sensitivity.isin(["High", "Medium", "Low", "Resistant"]).all():
        raise SystemExit(f"Table 1 parse failed: {len(df)} rows, grades {sorted(df.sensitivity.unique())}")
    (A / "results").mkdir(exist_ok=True)
    df.to_csv(A / "results/lee2020_table1.tsv", sep="\t", index=False)
    print("Lee 2020 Table 1:", df.sensitivity.value_counts().to_dict())


if __name__ == "__main__":
    main()
