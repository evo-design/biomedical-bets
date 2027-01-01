"""Trans-pQTL hotspots of the UKB-PPP Olink reanalysis and the membrane topology of their targets.

Curated associations (GWAS Catalog release of December 8, 2026) of the Loya et al. 2025 protein studies at
P <= 5e-8 on autosomes are split into one row per target symbol (the trait text, split on "_", "/", ";", ",", and
spaces). A row is cis when the variant lies within 1 Mb of the target gene (MANE Select v1.5 coordinates, through HGNC
previous and alias symbols when needed), trans when it lies on another chromosome or more than 5 Mb away, and is
dropped when 1-5 Mb away or the gene has no coordinates.

Hotspots: on each chromosome, the trans row whose +-250 kb window holds the most distinct targets is taken as a peak
(greedy), rows within 500 kb of it are removed, and the search repeats while a window holds at least 10 targets. The
major histocompatibility complex (chr6:28-34 Mb) is flagged and left out of the ranking.

Topology (UniProtKB/Swiss-Prot 2026_04, common.uniprot_classes): the share of each hotspot's targets that are
single-pass type I (or type II) membrane proteins, and one-sided Fisher tests of the TSPAN14 targets against every
measured protein found in Swiss-Prot.

Outputs: results/hotspots.tsv, results/window_targets.tsv, results/topology_tests.tsv, results/composition.tsv,
results/overlap.tsv, results/catalog_window.tsv, results/background.tsv, results/panel.tsv
"""
import csv
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CHROM, GENE, GWASCAT_STUDIES, GWASCAT_ZIP, HGNC, LOYA_PMID, MANE, PEAK, REF_LOCI, TARGETS,  # noqa: E402
                    TOPO, WINDOW, topo_class, uniprot_classes, write_tsv)

KEEP = ["PUBMEDID", "FIRST AUTHOR", "STUDY ACCESSION", "DISEASE/TRAIT", "CHR_ID", "CHR_POS", "SNPS", "MAPPED_GENE",
        "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "OR or BETA", "95% CI (TEXT)"]

# --- measured panel: Loya protein studies and their symbols
st = pd.read_csv(GWASCAT_STUDIES, sep="\t", dtype=str, usecols=["PUBMED ID", "STUDY ACCESSION", "DISEASE/TRAIT"])
st = st[(st["PUBMED ID"] == LOYA_PMID) & st["DISEASE/TRAIT"].str.endswith(" protein levels", na=False)].copy()
st["syms"] = st["DISEASE/TRAIT"].str.replace(" protein levels", "", regex=False).map(
    lambda x: [t for t in re.split(r"[_;,/ ]+", x) if t])
acc2syms = dict(zip(st["STUDY ACCESSION"], st["syms"]))
measured = sorted({s for v in acc2syms.values() for s in v})
print(f"Loya protein studies {len(st)}, distinct symbols {len(measured)}")
if len(st) < 2900:
    raise RuntimeError("fewer Loya protein studies than expected")
write_tsv(pd.DataFrame({"n_studies": [len(st)], "n_symbols": [len(measured)]}), "panel.tsv")

# --- stream the association table
csv.field_size_limit(10 ** 8)
loya, win, n = [], [], 0
with zipfile.ZipFile(GWASCAT_ZIP) as z:
    names = [x for x in z.namelist() if x.endswith(".tsv")]
    if len(names) != 1:
        raise RuntimeError(f"expected one table in {GWASCAT_ZIP}, found {names}")
    with z.open(names[0]) as fh:
        rd = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""), delimiter="\t")
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        ip, ic, ipos = head.index("PUBMEDID"), head.index("CHR_ID"), head.index("CHR_POS")
        for r in rd:
            n += 1
            if r[ip] == LOYA_PMID:
                loya.append([r[i] for i in idx])
            if r[ic] == CHROM:
                try:
                    p = int(float(r[ipos]))
                except ValueError:
                    continue
                if abs(p - PEAK) <= WINDOW:
                    win.append([r[i] for i in idx])
print(f"read {n} association rows; Loya rows {len(loya)}; rows near the peak {len(win)}")
if n < 1_000_000:
    raise RuntimeError(f"only {n} rows read from the GWAS Catalog table")

W = pd.DataFrame(win, columns=KEEP)
W["P"] = pd.to_numeric(W["P-VALUE"], errors="coerce")
W["pos"] = pd.to_numeric(W["CHR_POS"], errors="coerce").astype(int)
W = W[(W.P <= 5e-8) & (W.PUBMEDID != LOYA_PMID)].sort_values(["P", "STUDY ACCESSION", "SNPS"])
write_tsv(W[["FIRST AUTHOR", "PUBMEDID", "STUDY ACCESSION", "DISEASE/TRAIT", "SNPS", "pos", "MAPPED_GENE",
             "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P", "OR or BETA", "95% CI (TEXT)"]],
          "catalog_window.tsv")

a = pd.DataFrame(loya, columns=KEEP)
a["p"] = pd.to_numeric(a["P-VALUE"], errors="coerce")
a["pos"] = pd.to_numeric(a["CHR_POS"], errors="coerce")
a = a[a.pos.notna() & a.CHR_ID.str.fullmatch(r"\d+") & (a.p <= 5e-8)].copy()
a["pos"] = a.pos.astype(int)
print(f"Loya curated rows (single position, autosomal, P <= 5e-8): {len(a)}")

# --- gene coordinates (MANE Select v1.5) and HGNC aliases
M = pd.read_csv(MANE, sep="\t", dtype=str)
M = M[M["MANE_status"] == "MANE Select"]
chrmap = {f"NC_0000{i:02d}": str(i) for i in range(1, 23)}
chrmap.update({"NC_000023": "X", "NC_000024": "Y"})
M["chrom"] = M["GRCh38_chr"].str.split(".").str[0].map(chrmap)
coord = {s: (c, int(x), int(y)) for s, c, x, y in zip(M["symbol"], M["chrom"], M["chr_start"], M["chr_end"])}
H = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "prev_symbol", "alias_symbol"]).fillna("")
for sym, prev, ali in zip(H["symbol"], H["prev_symbol"], H["alias_symbol"]):
    for x in (prev + "|" + ali).split("|"):
        x = x.strip().strip('"')
        if x and x not in coord and sym in coord:
            coord[x] = coord[sym]

rows = []
for acc, c, pos, snp, ra, raf, p, beta in zip(a["STUDY ACCESSION"], a.CHR_ID, a.pos, a.SNPS,
                                               a["STRONGEST SNP-RISK ALLELE"], a["RISK ALLELE FREQUENCY"], a.p,
                                               a["OR or BETA"]):
    for s in acc2syms.get(acc, []):
        g = coord.get(s)
        if g is None:
            cls = "nocoord"
        elif g[0] != c:
            cls = "trans"
        else:
            d = max(g[1] - pos, pos - g[2], 0)
            cls = "cis" if d <= 1_000_000 else ("trans" if d > 5_000_000 else "ambiguous")
        rows.append((s, acc, c, pos, snp, ra, raf, p, beta, cls))
h = pd.DataFrame(rows, columns=["target", "accession", "chr", "pos", "snp", "risk_allele", "raf", "p", "beta", "cls"])
print(h.cls.value_counts().to_dict())
T = h[h.cls == "trans"].copy()

# --- topology
U, S = uniprot_classes()
bg = [g for g in measured if g in U.index]
print(f"measured symbols found in Swiss-Prot: {len(bg)}")
write_tsv(pd.DataFrame({"symbol": bg, "class": [topo_class(g, S) for g in bg]}), "background.tsv")


def fisher(targets, F):
    tb = [g for g in targets if g in U.index]
    k, nn = sum(g in F for g in tb), len(tb)
    K, N = sum(g in F for g in bg), len(bg)
    o, p = fisher_exact([[k, nn - k], [K - k, N - nn - (K - k)]], alternative="greater")
    return k, nn, K, N, o, p


def window(c, peak):
    return T[(T.chr == c) & T.pos.between(peak - WINDOW, peak + WINDOW)]


loci = {GENE: (CHROM, PEAK)}
loci.update(REF_LOCI)
sets, res = {}, []
for lab, (c, pk) in loci.items():
    w = window(c, pk)
    tg = sorted(set(w.target))
    sets[lab] = tg
    for f in ("typeI", "typeI_ft", "typeII", "signal_anchor", "typeII_ft"):
        k, nn, K, N, o, p = fisher(tg, S[f])
        res.append({"locus": lab, "feature": f, "k": k, "n": nn, "n_targets": len(tg), "K_bg": K, "N_bg": N,
                    "OR": o, "p": p, "in": ";".join(g for g in tg if g in S[f]),
                    "out": ";".join(g for g in tg if g not in S[f])})
R = pd.DataFrame(res)
write_tsv(R, "topology_tests.tsv")
print(R.drop(columns=["in", "out"]).to_string(index=False))
if sets[GENE] != sorted(TARGETS):
    raise RuntimeError(f"rebuilt {GENE} targets differ from common.TARGETS: {sets[GENE]}")

w = window(CHROM, PEAK).sort_values(["target", "p", "pos"])
best = w.drop_duplicates("target").copy()
best["n_rows"] = best.target.map(w.groupby("target").size())
best["class"] = best.target.map(lambda g: topo_class(g, S))
write_tsv(best[["target", "class", "accession", "snp", "pos", "risk_allele", "raf", "p", "beta", "n_rows"]]
          .sort_values("p"), "window_targets.tsv")

comp = []
for grp, members in (("targets", sets[GENE]), ("measured", bg)):
    cl = pd.Series([topo_class(g, S) for g in members if g in U.index]).value_counts()
    for k, v in cl.items():
        comp.append({"group": grp, "class": k, "n": int(v), "frac": v / cl.sum()})
write_tsv(pd.DataFrame(comp), "composition.tsv")

# --- overlap with the clearance-receptor hotspots
tg = set(sets[GENE])
ref = set(sets["ASGR1"]) | set(sets["MRC1"])
unshared = sorted(tg - ref)
k_u = sum(g in S[TOPO] for g in unshared)
k_r = sum(g in S[TOPO] for g in ref if g in U.index)
n_r = sum(g in U.index for g in ref)
o, p = fisher_exact([[k_u, len(unshared) - k_u], [k_r, n_r - k_r]], alternative="greater")
ov = pd.DataFrame([{"n_targets": len(tg), "n_ASGR1": len(sets["ASGR1"]), "n_MRC1": len(sets["MRC1"]),
                    "shared_ASGR1": len(tg & set(sets["ASGR1"])), "shared_MRC1": len(tg & set(sets["MRC1"])),
                    "shared_either": len(tg & ref), "unshared": ";".join(unshared), "n_unshared": len(unshared),
                    "unshared_topo": k_u, "ref_union_n": n_r, "ref_union_topo": k_r, "fisher_p": p,
                    "ASGR1_topo_share": sum(g in S[TOPO] for g in sets["ASGR1"]) / sum(g in U.index for g in sets["ASGR1"]),
                    "MRC1_topo_share": sum(g in S[TOPO] for g in sets["MRC1"]) / sum(g in U.index for g in sets["MRC1"]),
                    "shared_ASGR1_list": ";".join(sorted(tg & set(sets["ASGR1"]))),
                    "shared_MRC1_list": ";".join(sorted(tg & set(sets["MRC1"])))}])
write_tsv(ov, "overlap.tsv")
print(ov.T.to_string())

# --- genome-wide hotspots (greedy peaks of distinct trans targets in +-250 kb)
Td = T.drop_duplicates(["target", "chr", "pos"])
hot = []
for c, g in Td.groupby("chr"):
    g = g.sort_values(["pos", "target"])
    pos, tgt = g.pos.values, g.target.values
    alive = np.ones(len(g), bool)
    while alive.any():
        bestn, bi = -1, -1
        for i in np.where(alive)[0]:
            m = alive & (np.abs(pos - pos[i]) <= WINDOW)
            k = len(set(tgt[m]))
            if k > bestn:
                bestn, bi = k, i
        if bestn < 10:
            break
        m = alive & (np.abs(pos - pos[bi]) <= WINDOW)
        hot.append({"chr": c, "peak": int(pos[bi]), "n": bestn, "targets": ";".join(sorted(set(tgt[m])))})
        alive &= ~(np.abs(pos - pos[bi]) <= 2 * WINDOW)
Hs = pd.DataFrame(hot)


def share(ts, F):
    tb = [x for x in ts.split(";") if x in U.index]
    return sum(x in F for x in tb) / len(tb) if tb else np.nan


for f in ("typeI", "typeII", "signal_anchor"):
    Hs[f] = Hs.targets.map(lambda s, F=S[f]: share(s, F))
Hs["mhc"] = (Hs.chr == "6") & Hs.peak.between(28_000_000, 34_000_000)
Hs["locus"] = ""
for lab, (c, pk) in loci.items():
    hh = Hs[Hs.chr == c]
    i = (hh.peak - pk).abs().idxmin()
    if abs(Hs.loc[i, "peak"] - pk) <= WINDOW:
        Hs.loc[i, "locus"] = lab
Hs = Hs.sort_values(["chr", "peak"]).reset_index(drop=True)
write_tsv(Hs, "hotspots.tsv")
nm = Hs[~Hs.mhc]
me = Hs[Hs.locus == GENE].iloc[0]
print(f"hotspots with >= 10 targets: {len(Hs)}; non-MHC {len(nm)}; {GENE} peak {me.peak}, n {me.n}, "
      f"{TOPO} share {me[TOPO]:.3f}, rank {int((nm[TOPO] > me[TOPO]).sum()) + 1}")
print(nm.sort_values(TOPO, ascending=False).head(8)[["chr", "peak", "n", TOPO, "locus"]].to_string(index=False))
