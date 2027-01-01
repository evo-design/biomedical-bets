#!/usr/bin/env python3
"""Read the atlas rows used by the page and write small per-population and per-window tables.

Reads (memory-mapped) only the rows of: the SLC7A11-proximal element, the paired FAT3 element, the promoter window of
each control gene (window containing the GENCODE v44 canonical transcript start), and every ENCODE candidate element
within 300 kb of the SLC7A11-proximal element. Light enough for one core (about 1 GB of memory, a minute or two of
reading).

Writes results/windows.tsv, results/populations.tsv (raw insertions of the named windows in every population used),
results/locus.tsv (summary statistics of each window in the locus), results/locus_genes.tsv and
results/family_totals.tsv (per source study:
populations, insertions and raw insertions at the two elements and at the candidate elements on either side of the
SLC7A11-proximal element, for the study-wide zero check).
"""
import gzip
import re

import numpy as np
import pandas as pd

import groups as G


def canonical_tss(genes):
    gtf = G.PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
    rows = []
    pat = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if f[2] != "transcript" or "Ensembl_canonical" not in f[8]:
                continue
            g = pat.search(f[8]).group(1)
            if g in genes:
                tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
                tss = int(f[3]) if f[6] == "+" else int(f[4])
                rows.append({"gene": g, "chrom": f[0], "strand": f[6], "tss": tss, "transcript": tid})
    out = pd.DataFrame(rows)
    missing = set(genes) - set(out["gene"])
    if missing or out["gene"].duplicated().any():
        raise SystemExit(f"canonical TSS problem: missing {missing}, duplicated {out['gene'][out['gene'].duplicated()].tolist()}")
    return out.set_index("gene")


def main():
    G.RESULTS.mkdir(parents=True, exist_ok=True)
    obs = G.load_obs()
    lab = G.group_labels(obs)
    m = G.masks(obs)
    reg = pd.read_csv(G.ATLAS_V2 / "regions.tsv.gz", sep="\t",
                      usecols=["region_id", "chrom", "start", "end", "source_id", "region_class", "origin"])
    M = np.load(G.ATLAS_V2 / "matrix.npy", mmap_mode="r")
    if M.shape != (len(reg), len(obs)):
        raise SystemExit(f"matrix {M.shape} does not match regions {len(reg)} x observations {len(obs)}")
    rid = pd.Series(np.arange(len(reg)), index=reg["region_id"].values)
    screen = (reg["origin"] == "encode_ccre").values

    # named windows
    tss = canonical_tss(G.CONTROL_GENES)
    named = [("element", int(rid[G.ELEMENT]), "SLC7A11"), ("fat3_element", int(rid[G.FAT3_ELEMENT]), "FAT3")]
    for g in G.CONTROL_GENES:
        t = tss.loc[g]
        hit = np.where(screen & (reg["chrom"].values == t["chrom"]) & (reg["start"].values < t["tss"])
                       & (reg["end"].values >= t["tss"]))[0]
        if len(hit) == 0:  # nearest candidate element within 2 kb
            same = np.where(screen & (reg["chrom"].values == t["chrom"]))[0]
            centre = (reg["start"].values[same] + reg["end"].values[same]) / 2
            j = int(np.argmin(np.abs(centre - t["tss"])))
            if abs(centre[j] - t["tss"]) > 2000:
                raise SystemExit(f"{g}: no candidate element within 2 kb of the TSS")
            hit = same[[j]]
        named.append((f"promoter_{g}", int(hit[0]), g))
    gtss = canonical_tss(["SLC7A11", "FAT3"])
    win = []
    for name, i, gene in named:
        t = tss.loc[gene] if gene in tss.index else gtss.loc[gene]
        centre = (reg["start"].iat[i] + reg["end"].iat[i]) / 2
        # signed distance upstream (+) of the transcript start, in the gene's orientation
        up = (t["tss"] - centre) if t["strand"] == "+" else (centre - t["tss"])
        win.append({"name": name, "row": i, "region_id": reg["region_id"].iat[i], "chrom": reg["chrom"].iat[i],
                    "start": int(reg["start"].iat[i]), "end": int(reg["end"].iat[i]),
                    "source_id": reg["source_id"].iat[i], "region_class": reg["region_class"].iat[i], "gene": gene,
                    "transcript": t["transcript"], "strand": t["strand"], "tss": int(t["tss"]),
                    "centre_upstream_of_tss": float(up)})
    win = pd.DataFrame(win)
    win.to_csv(G.RESULTS / "windows.tsv", sep="\t", index=False)
    print(win[["name", "region_id", "source_id", "region_class", "centre_upstream_of_tss"]].to_string())

    # per-population table for the named windows
    rows_named = win["row"].to_numpy()
    X = np.array(M[np.sort(rows_named), :], dtype=np.int64)
    X = X[np.argsort(np.argsort(rows_named))]  # back to the order of win
    keep = lab != ""
    pop = obs.loc[keep, ["family", "study_id", "tissue", "cell_type", "disease", "role", "scope", "insertions",
                         "n_cells", "donor_key"]].copy()
    pop.insert(0, "group", lab[keep])
    pop.insert(0, "column", np.where(keep)[0])
    for k in ["deep", "liver", "nerve", "myeloid"]:
        pop[k] = m[k][keep]
    for j, name in enumerate(win["name"]):
        pop[name] = X[j, keep]
    pop = pop.sort_values("column").reset_index(drop=True)
    pop.to_csv(G.RESULTS / "populations.tsv", sep="\t", index=False)
    print(pop["group"].value_counts().sort_index().to_string())

    # study-wide totals (every population of the atlas, not only the groups used)
    fam = obs["family"].astype(str).values
    ins = obs["insertions"].astype(float).values
    # the nearest candidate elements on either side of the element, to tell a study-wide gap from a closed window
    e = int(rid[G.ELEMENT])
    left = max(i for i in range(e - 1, e - 50, -1) if screen[i] and reg["chrom"].iat[i] == reg["chrom"].iat[e])
    right = min(i for i in range(e + 1, e + 50) if screen[i] and reg["chrom"].iat[i] == reg["chrom"].iat[e])
    NB = np.array(M[[left, right], :], dtype=np.int64)
    ft = pd.DataFrame({"family": fam, "insertions": ins, "element": X[0], "fat3_element": X[1],
                       "element_left": NB[0], "element_right": NB[1],
                       "periph": m["periph"], "periph_deep": m["periph"] & m["deep"], "liver": m["liver"]})
    ft = ft.groupby("family").agg(populations=("insertions", "size"), insertions=("insertions", "sum"),
                                  element_raw=("element", "sum"), fat3_raw=("fat3_element", "sum"),
                                  element_left_raw=("element_left", "sum"), element_right_raw=("element_right", "sum"),
                                  periph=("periph", "sum"), periph_deep=("periph_deep", "sum"),
                                  liver=("liver", "sum")).reset_index().sort_values("family")
    ft.to_csv(G.RESULTS / "family_totals.tsv", sep="\t", index=False)

    # locus view: every candidate element within LOCUS_FLANK of the SLC7A11-proximal element
    e = rid[G.ELEMENT]
    lo, hi = reg["start"].iat[e] - G.LOCUS_FLANK, reg["end"].iat[e] + G.LOCUS_FLANK
    loc = np.where(screen & (reg["chrom"].values == "chr4") & (reg["start"].values >= lo) & (reg["end"].values <= hi))[0]
    L = np.array(M[loc.min():loc.max() + 1, :], dtype=np.float64)[loc - loc.min()]
    cpm = L / np.maximum(ins, 1)[None, :] * 1e6
    deep = m["deep"]
    sel = {k: lab == k for k in ["astro_healthy_big", "astro_healthy_other"]}
    P = m["periph"] & deep
    rows = []
    for k, i in enumerate(loc):
        c = cpm[k]
        rows.append({"region_id": reg["region_id"].iat[i], "start": int(reg["start"].iat[i]),
                     "end": int(reg["end"].iat[i]), "source_id": reg["source_id"].iat[i],
                     "region_class": reg["region_class"].iat[i],
                     "astro_big_median": float(np.median(c[sel["astro_healthy_big"]])),
                     "astro_other_median": float(np.median(c[sel["astro_healthy_other"]])),
                     "brain_other_deep_p95": float(np.percentile(c[(lab == "brain_other_healthy") & deep], 95)),
                     "periph_deep_max": float(c[P].max()), "periph_deep_p995": float(np.percentile(c[P], 99.5)),
                     "periph_deep_median": float(np.median(c[P])),
                     "liver_deep_max": float(c[m["liver"] & deep].max()),
                     "periph_deep_n_on": int((c[P] >= G.ON).sum())})
    pd.DataFrame(rows).to_csv(G.RESULTS / "locus.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"locus windows: {len(loc)}")
    locus_genes(lo, hi)


def locus_genes(lo, hi):
    """Protein-coding genes overlapping the locus view (GENCODE v44), for the figure's gene track."""
    rows = []
    with gzip.open(G.PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("chr4\t"):
                continue
            f = line.split("\t", 8)
            if f[2] != "gene" or 'gene_type "protein_coding"' not in f[8]:
                continue
            a, b = int(f[3]), int(f[4])
            if b >= lo and a <= hi:
                rows.append({"gene": re.search(r'gene_name "([^"]+)"', f[8]).group(1), "start": a, "end": b,
                             "strand": f[6]})
    pd.DataFrame(rows).sort_values("start").to_csv(G.RESULTS / "locus_genes.tsv", sep="\t", index=False)
    print("locus genes:", [r["gene"] for r in rows])


if __name__ == "__main__":
    main()
