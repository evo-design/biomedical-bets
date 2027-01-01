"""Step 01: US cancer deaths by site from the American Cancer Society's Cancer statistics 2026 and 2025, Table 1, and the
death-weighted ceiling of cancers arising in ablatable or replaceable lineages.

Reads the open full text (JATS XML from Europe PMC) of Siegel et al. 2026 (PMC12798275) and 2025 (PMC11745215).
Writes results/acs{2026,2025}_table1_deaths.tsv (estimated deaths, both sexes, by Table 1 row) and results/ceiling.tsv.
"""
import xml.etree.ElementTree as ET

import pandas as pd

from common import ACS_XML, RES, CARD_ROWS, SITES, B_SHARE, site_deaths, check_md5

HYPHENS = str.maketrans({"\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-", "\u2212": "-"})


def text(e):
    return " ".join("".join(e.itertext()).split()).translate(HYPHENS)


def table1(path):
    check_md5(path)
    root = ET.parse(path).getroot()
    tabs = [tw for tw in root.iter("table-wrap") if (tw.get("id") or "").endswith("0001")]
    assert len(tabs) == 1, f"expected one Table 1 in {path}"
    cap = text(tabs[0].find("caption"))
    assert "new cancer cases and deaths" in cap.lower(), cap
    rows = []
    for tr in tabs[0].iter("tr"):
        cells = [text(c) for c in tr if c.tag in ("td", "th")]
        if len(cells) == 7 and cells[4].replace(",", "").isdigit():
            rows.append((cells[0], int(cells[4].replace(",", ""))))
    t = pd.DataFrame(rows, columns=["site", "deaths"])
    dup = t["site"].duplicated()
    if dup.any():
        print(f"warning: {path.name}: repeated row names kept at first occurrence: {sorted(set(t.site[dup]))}")
    t = t[~dup]
    return t, cap


def main():
    RES.mkdir(exist_ok=True)
    tabs = {}
    for year, path in sorted(ACS_XML.items()):
        t, cap = table1(path)
        t.to_csv(RES / f"acs{year}_table1_deaths.tsv", sep="\t", index=False)
        tabs[year] = dict(zip(t["site"], t["deaths"]))
        print(year, cap[:90], "| rows", len(t), "| all sites", tabs[year]["All sites"])
    rows = []
    for year, D in sorted(tabs.items()):
        total = D["All sites"]
        # (1) the card's own list (all non-Hodgkin lymphoma, 0.75 of ALL, stomach included)
        card = sum(D[k] * f for k, f in CARD_ROWS.items())
        rows.append(dict(year=year, mapping="card_list", bshare=1.0, deaths=card, total=total))
        # (2) the census map: B-cell share of NHL, Hodgkin and uveal melanoma added, genital rows other than
        #     cervix not counted, stomach vital or replaceable
        for b in (0.80, B_SHARE, 0.90):
            for stom in (False, True):
                d = sum(site_deaths(D, row, b) for lab, row, lin, coh in SITES if lin != "stomach" or stom)
                rows.append(dict(year=year, mapping="census_map_stomach_" + ("replaceable" if stom else "vital"),
                                 bshare=b, deaths=d, total=total))
    out = pd.DataFrame(rows)
    out["share_pct"] = 100 * out["deaths"] / out["total"]
    out.to_csv(RES / "ceiling.tsv", sep="\t", index=False, float_format="%.6f")
    print(out.to_string())


if __name__ == "__main__":
    main()
