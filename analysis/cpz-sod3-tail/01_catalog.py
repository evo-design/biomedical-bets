"""Specificity of the CPZ locus among curated plasma protein associations (GWAS Catalog release of December 8, 2026).

Loya et al. 2025 reanalysed the UKB-PPP Olink data (47,745 people) and deposited one GWAS Catalog study per protein.
Curated associations (P <= 5e-8) of studies whose trait ends in "protein levels" are kept; the target symbol is read
from the trait (split on "_" and "/"), mapped to MANE Select v1.5 coordinates directly or through HGNC previous and
alias symbols. A hit is cis when the variant lies within 1 Mb of the target gene, trans otherwise.

Outputs
  results/catalog_window.tsv   every curated association (any study) within 250 kb of rs3796735
  results/loya_window.tsv      the curated Loya protein hits in that window
  results/null_counts.tsv      distinct proteins with a curated Loya hit within 250 kb of 1,000 random trans leads
  results/null_loci_counts.tsv the same count at one random lead position of each independent trans locus
  results/specificity.tsv      the count at the CPZ lead and the null summary, also over independent loci (trans lead
                               positions merged when within 500 kb, one position drawn per locus)
"""
import csv
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CHROM, GWASCAT_STUDIES, GWASCAT_ZIP, HGNC, LEAD, LOYA_PMID, MANE, WINDOW, write_tsv  # noqa: E402

KEEP = ["PUBMEDID", "FIRST AUTHOR", "STUDY ACCESSION", "DISEASE/TRAIT", "CHR_ID", "CHR_POS", "SNPS", "MAPPED_GENE",
        "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "OR or BETA", "95% CI (TEXT)"]

# --- Loya protein studies (the measured panel)
st = pd.read_csv(GWASCAT_STUDIES, sep="\t", dtype=str, usecols=["PUBMED ID", "STUDY ACCESSION", "DISEASE/TRAIT"])
st = st[(st["PUBMED ID"] == LOYA_PMID) & st["DISEASE/TRAIT"].str.endswith(" protein levels", na=False)]
print(f"Loya protein studies: {len(st)}")
if len(st) < 2900:
    raise RuntimeError("fewer Loya protein studies than expected")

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
        idx = {k: head.index(k) for k in KEEP}
        ip, ic, ipos = idx["PUBMEDID"], idx["CHR_ID"], idx["CHR_POS"]
        for r in rd:
            n += 1
            if r[ip] == LOYA_PMID:
                loya.append([r[i] for i in idx.values()])
            if r[ic] == CHROM:
                try:
                    p = int(float(r[ipos]))
                except ValueError:
                    continue
                if abs(p - LEAD) <= WINDOW:
                    win.append([r[i] for i in idx.values()])
print(f"read {n} association rows; Loya rows {len(loya)}; rows near the lead {len(win)}")
if n < 1_000_000:
    raise RuntimeError(f"only {n} rows read from the GWAS Catalog table")

W = pd.DataFrame(win, columns=KEEP)
W["P"] = pd.to_numeric(W["P-VALUE"], errors="coerce")
W["pos"] = pd.to_numeric(W["CHR_POS"], errors="coerce").astype(int)
W = W[W.P <= 5e-8].sort_values(["P", "STUDY ACCESSION", "SNPS"]).reset_index(drop=True)
write_tsv(W[["FIRST AUTHOR", "PUBMEDID", "STUDY ACCESSION", "DISEASE/TRAIT", "SNPS", "pos", "MAPPED_GENE",
             "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P", "OR or BETA", "95% CI (TEXT)"]],
          "catalog_window.tsv")

L = pd.DataFrame(loya, columns=KEEP)
L = L[L["DISEASE/TRAIT"].str.endswith(" protein levels", na=False)].copy()
L["P"] = pd.to_numeric(L["P-VALUE"], errors="coerce")
L = L[L.P <= 5e-8].copy()
L["pos"] = pd.to_numeric(L["CHR_POS"], errors="coerce")
L = L[L.pos.notna() & L.CHR_ID.str.fullmatch(r"\d+|X")].copy()
L["pos"] = L.pos.astype(int)
L["assay"] = L["DISEASE/TRAIT"].str.replace(" protein levels", "", regex=False).str.strip()
print(f"Loya curated protein hits (P <= 5e-8, single position): {len(L)}; assays {L.assay.nunique()}")

# --- gene coordinates (MANE Select v1.5) and symbol aliases (HGNC)
M = pd.read_csv(MANE, sep="\t", dtype=str)
M = M[M["MANE_status"] == "MANE Select"]
chrmap = {f"NC_0000{i:02d}": str(i) for i in range(1, 23)}
chrmap.update({"NC_000023": "X", "NC_000024": "Y"})
M["chrom"] = M["GRCh38_chr"].str.split(".").str[0].map(chrmap)
coord = {s: (c, int(a), int(b)) for s, c, a, b in zip(M["symbol"], M["chrom"], M["chr_start"], M["chr_end"])}
H = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "prev_symbol", "alias_symbol"]).fillna("")
alias = {}
for sym, prev, ali in zip(H["symbol"], H["prev_symbol"], H["alias_symbol"]):
    for a in (prev + "|" + ali).split("|"):
        a = a.strip().strip('"')
        if a and a not in coord and sym in coord:
            alias.setdefault(a, sym)


def targets(assay):
    out = []
    for s in re.split(r"[_/]", assay):
        s = s.strip()
        if s in coord:
            out.append(s)
        elif s in alias:
            out.append(alias[s])
    return out


L["targets"] = L.assay.map(targets)


def cistrans(r):
    if not r.targets:
        return "unknown"
    for t in r.targets:
        c, a, b = coord[t]
        if c == r.CHR_ID and a - 1_000_000 <= r.pos <= b + 1_000_000:
            return "cis"
    return "trans"


L["cistrans"] = L.apply(cistrans, axis=1)
print(L.cistrans.value_counts().to_dict())

by_chr = {c: g for c, g in L.groupby("CHR_ID")}
lw = by_chr[CHROM][(by_chr[CHROM].pos - LEAD).abs() <= WINDOW].copy()
lw["dist"] = lw.pos - LEAD
lw = lw.sort_values(["P", "assay", "SNPS"])
write_tsv(lw[["assay", "STUDY ACCESSION", "SNPS", "pos", "dist", "MAPPED_GENE", "STRONGEST SNP-RISK ALLELE",
              "RISK ALLELE FREQUENCY", "P", "OR or BETA", "95% CI (TEXT)", "cistrans"]], "loya_window.tsv")
n_lead = lw.assay.nunique()

# --- null: random curated trans leads (unique positions), seed 2026
T = L[L.cistrans == "trans"].drop_duplicates(["CHR_ID", "pos"]).sort_values(["CHR_ID", "pos"]).reset_index(drop=True)
samp = T.sample(1000, random_state=2026)
null = np.array([by_chr[c][(by_chr[c].pos - p).abs() <= WINDOW].assay.nunique() for c, p in zip(samp.CHR_ID, samp.pos)])
write_tsv(pd.DataFrame({"chrom": samp.CHR_ID.values, "pos": samp.pos.values, "n_proteins": null}), "null_counts.tsv")
# --- the same count over independent loci: trans lead positions within 500 kb (twice the window) of the previous one
# on a chromosome are merged into one locus and one position per locus is drawn (seed 2026), so that hotspots with
# many leads count once
T2 = T.copy()
T2["locus"] = (T2.groupby("CHR_ID").pos.diff().fillna(np.inf) > 2 * WINDOW).cumsum()
reps = T2.groupby("locus").sample(1, random_state=2026)
null_loc = np.array([by_chr[c][(by_chr[c].pos - p).abs() <= WINDOW].assay.nunique() for c, p in zip(reps.CHR_ID, reps.pos)])
write_tsv(pd.DataFrame({"chrom": reps.CHR_ID.values, "pos": reps.pos.values, "n_proteins": null_loc}),
          "null_loci_counts.tsv")
S = pd.DataFrame([{
    "lead": "rs3796735", "n_proteins_window": n_lead, "proteins": ";".join(sorted(lw.assay.unique())),
    "n_loya_protein_studies": len(st), "n_loya_hits": len(L), "n_trans_lead_positions": len(T),
    "null_n": len(null), "null_median": float(np.median(null)), "null_frac_eq1": float((null == 1).mean()),
    "null_frac_le_lead": float((null <= n_lead).mean()), "null_frac_ge5": float((null >= 5).mean()),
    "null_loci_n": len(null_loc), "null_loci_median": float(np.median(null_loc)),
    "null_loci_frac_eq1": float((null_loc == 1).mean()), "null_loci_frac_ge5": float((null_loc >= 5).mean()),
}])
write_tsv(S, "specificity.tsv")
print(S.T.to_string())
