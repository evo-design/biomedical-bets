"""Step 3: Reactome pathway enrichment of the BTBD9-ARHGAP21 top-100 joint-neighbor lists.

For each panel (HAP1, discovery, held-out, all lines unadjusted) the universe is the set of genes that were ranked,
none on chromosomes 6 or 10: protein-coding genes measured in both datasets for the first three panels, and every
protein-coding gene measured in more than 98% of discovery lines for the unadjusted panel. Each Reactome pathway is
restricted to the universe; pathways with 5 to 1,000 members there are tested with a one-sided hypergeometric test,
and P values are adjusted by Benjamini-Hochberg within each panel.
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, depmap_genes, hgnc, load_tables, read_tsv, write_tsv  # noqa: E402

FOCUS = {"R-HSA-9013148": "CDC42 GTPase cycle", "R-HSA-8980692": "RHOA GTPase cycle",
         "R-HSA-9013149": "RAC1 GTPase cycle", "R-HSA-9012999": "RHO GTPase cycle",
         "R-HSA-2028269": "Signaling by Hippo"}


def reactome():
    with zipfile.ZipFile(DL / "reactome" / "ReactomePathways.gmt.zip") as z:
        text = z.read(z.namelist()[0]).decode()
    sets = {}
    for line in text.splitlines():
        name, ident, *genes = line.split("\t")
        sets[ident] = (name, set(genes))
    return sets


def main():
    m, x, _, k = load_tables()
    h, _ = hgnc()
    chrom = h["chr"]
    drop = [chrom["BTBD9"], chrom["ARHGAP21"]]

    def off(genes):
        return set(genes[~chrom.reindex(genes).isin(drop).to_numpy()])

    universes = {"HAP1": off(k), "discovery": off(k), "holdout": off(k), "raw_all": off(depmap_genes(m, x))}
    jl = read_tsv("joint_top100.tsv")
    sets = reactome()
    for ident, name in FOCUS.items():
        assert sets[ident][0] == name, (ident, sets[ident][0])
    rows = []
    for tag, grp in jl.groupby("panel", sort=False):
        universe = universes[tag]
        top = set(grp.gene)
        assert top <= universe and len(top) == 100, tag
        N, n = len(universe), len(top)
        for ident, (name, genes) in sets.items():
            g = genes & universe
            if not 5 <= len(g) <= 1000:
                continue
            hit = sorted(g & top)
            p = stats.hypergeom.sf(len(hit) - 1, N, len(g), n) if hit else 1.0
            rows.append(dict(panel=tag, id=ident, name=name, size=len(g), hits=len(hit), expected=n * len(g) / N,
                             p=p, genes=";".join(hit)))
    out = pd.DataFrame(rows)
    out["q"] = out.groupby("panel").p.transform(lambda s: stats.false_discovery_control(s.to_numpy()))
    out["universe"] = out.panel.map({t: len(v) for t, v in universes.items()})
    write_tsv(out.sort_values(["panel", "p"]), "reactome.tsv", float_format="%.4g")
    f = out[out.id.isin(FOCUS)].copy()
    write_tsv(f, "reactome_focus.tsv", float_format="%.4g")
    pd.set_option("display.width", 250)
    print(f[["panel", "name", "size", "hits", "expected", "p", "q", "genes"]].round(5).to_string(index=False))
    for tag, grp in out.groupby("panel", sort=False):
        print(tag, "tested", len(grp), "q<0.05:", int((grp.q < 0.05).sum()))
        print(grp.sort_values("p").head(8)[["name", "size", "hits", "p", "q"]].round(6).to_string(index=False))


if __name__ == "__main__":
    np.seterr(all="raise")
    main()
