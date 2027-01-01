#!/usr/bin/env python3
"""Step 02: functional scores of p.His214Gln and the other substitutions at residue 214, ClinVar classifications of
VCV 140943, and tumor counts at residue 214 in cancerhotspots v2.

MaveDB sets are read at the protein level (scores of codons encoding the same change are averaged), except the
Funk et al. 2025 screen, which is read per nucleotide change at codon 214 (c.640-642). Orientation of each set is
set by the hotspot mutants R175H, R248Q, and R273H relative to synonymous variants. For the figure, loss-of-function
scores are rescaled so that the median synonymous variant is 0 and the median nonsense variant is 1 (yeast
transactivation, given as percent of wild type, is rescaled as 1 - activity/100).
Writes results/mavedb_res214.tsv, mavedb_summary.tsv, funk_codon214.tsv, clinvar_140943.tsv, hotspots_214.tsv,
numbers_02.json.
"""
import collections
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DL = Path(os.environ.get("BB_DATA", HERE.parents[1] / "data")) / "tp53-h214q"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
OUT = {}
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
SETS = {  # urn: (label, kind)
    "00000068-b-1": ("Giacomelli, p53-null, nutlin-3", "lof"),
    "00000068-c-1": ("Giacomelli, p53-null, etoposide", "lof"),
    "00000068-a-1": ("Giacomelli, p53 wild type, nutlin-3", "dn"),
    "00001235-a-1": ("Boettcher, K562, nutlin-3a", "dn"),
    "00001234-0-1": ("Yeast transactivation (Kato)", "yeast"),
}
pat = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)$")

rows, summ = [], []
for urn, (label, kind) in SETS.items():
    df = pd.read_csv(DL / "mavedb" / f"scores_{urn}.csv", low_memory=False)
    df = df[df["score"].notna()]
    recs = []
    for hp, s in zip(df["hgvs_pro"].astype(str), df["score"]):
        m = pat.match(hp)
        if m:
            recs.append((AA3.get(m.group(1), "?"), int(m.group(2)),
                         "=" if m.group(3) == "=" else AA3.get(m.group(3), "?"), float(s)))
    if not recs:
        raise SystemExit(f"{urn}: no protein-level scores parsed")
    t = pd.DataFrame(recs, columns=["ref", "pos", "alt", "score"]).groupby(["ref", "pos", "alt"], as_index=False)[
        "score"].mean()
    syn, non = t[t.alt == "="].score, t[t.alt == "*"].score
    g = lambda p, a: float(t[(t.pos == p) & (t.alt == a)].score.iloc[0])
    hot = float(np.median([g(175, "H"), g(248, "Q"), g(273, "H")]))
    ref = float(syn.median()) if len(syn) else float(t.score.median())
    high_is_lof = hot > ref
    sub = t[(t.pos == 214) & ~t.alt.isin(["=", "*", "H"])].copy()
    hq = float(sub[sub.alt == "Q"].score.iloc[0])
    oth = sub[sub.alt != "Q"].score
    more_wt = int((oth < hq).sum()) if high_is_lof else int((oth > hq).sum())
    if kind == "yeast":
        sub["scaled"] = 1 - sub.score / 100
    elif kind == "lof":
        sub["scaled"] = (sub.score - syn.median()) / (non.median() - syn.median())
    else:
        sub["scaled"] = np.nan
    sub["urn"], sub["assay"], sub["kind"] = urn, label, kind
    rows.append(sub)
    summ.append(dict(urn=urn, assay=label, kind=kind, n_sub=len(sub), H214Q=hq, median_other=float(oth.median()),
                     n_other_more_wt_like=more_wt, rank_H214Q=more_wt + 1, H214R=g(214, "R"),
                     syn_median=float(syn.median()) if len(syn) else np.nan, n_syn=len(syn),
                     nonsense_median=float(non.median()) if len(non) else np.nan, high_is_lof=high_is_lof))
M = pd.concat(rows).sort_values(["urn", "alt"]).reset_index(drop=True)
M.to_csv(RES / "mavedb_res214.tsv", sep="\t", index=False, float_format="%.6g")
S = pd.DataFrame(summ)
S.to_csv(RES / "mavedb_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(S.to_string(), flush=True)
key = {"00000068-b-1": "gia_null_nutlin", "00000068-c-1": "gia_null_etoposide", "00000068-a-1": "gia_wt_nutlin",
       "00001235-a-1": "boettcher", "00001234-0-1": "kato"}
for _, r in S.iterrows():
    k = key[r.urn]
    for c in ("n_sub", "H214Q", "median_other", "rank_H214Q", "H214R", "syn_median", "nonsense_median"):
        OUT[f"{k}_{c}"] = r[c] if not isinstance(r[c], (np.integer,)) else int(r[c])
kt = M[(M.urn == "00001234-0-1")].sort_values("score", ascending=False)
OUT["kato_top_alt"] = kt.alt.iloc[0]
OUT["kato_top_score"] = float(kt.score.iloc[0])

# ---------------------------------------------------------------- Funk et al. 2025 (endogenous locus), codon 214
f = pd.read_csv(DL / "mavedb" / "scores_00001213-a-1.csv", low_memory=False)
cdna, prot = f["HGVS(cDNA)"].astype(str), f["HGVS(protein)"].astype(str)
syn = f[prot.str.match(r"^NP_000537\.3:p\.[A-Z][a-z]{2}\d+=$")].score
non = f[prot.str.match(r"^NP_000537\.3:p\.[A-Z][a-z]{2}\d+Ter$")].score
c214 = f[prot.str.match(r"^NP_000537\.3:p\.His214([A-Z][a-z]{2}|=)$")].copy()
c214["change"] = c214["HGVS(cDNA)"].str.split(":").str[1]
c214["alt"] = c214["HGVS(protein)"].str.extract(r"His214([A-Z][a-z]{2}|=)$")[0].map(lambda a: "=" if a == "=" else AA3[a])
c214["scaled"] = (c214.score - syn.median()) / (non.median() - syn.median())
c214 = c214[["change", "alt", "score", "scaled"]].sort_values(["alt", "change"]).reset_index(drop=True)
c214.to_csv(RES / "funk_codon214.tsv", sep="\t", index=False, float_format="%.6g")
print(c214.to_string(), flush=True)
OUT["funk_syn_median"] = float(syn.median())
OUT["funk_n_syn"] = int(len(syn))
OUT["funk_nonsense_median"] = float(non.median())
OUT["funk_n_nonsense"] = int(len(non))
gq = c214[c214.change == "c.642T>G"].score.iloc[0]
OUT["funk_c642TG"] = float(gq)
OUT["funk_c642TA"] = float(c214[c214.change == "c.642T>A"].score.iloc[0])
OUT["funk_c642TC_syn"] = float(c214[c214.change == "c.642T>C"].score.iloc[0])
mis = c214[~c214.alt.isin(["Q", "=", "*"])]
OUT["funk_n_other_aa"] = int(mis.alt.nunique())
OUT["funk_n_other_rows"] = int(len(mis))
OUT["funk_other_min"] = float(mis.score.min())
OUT["funk_other_min_alt"] = mis.sort_values("score").alt.iloc[0]
OUT["funk_other_median"] = float(mis.score.median())
OUT["funk_H214R"] = float(c214[c214.alt == "R"].score.iloc[0])
OUT["funk_n_other_more_wt_like"] = int((mis.score < gq).sum())
# the deposit that accompanies the paper gives the same score for c.642T>G
g2 = pd.read_csv(DL / "mavedb" / "scores_00001277-a-1.csv", low_memory=False)
v2 = float(g2[g2.hgvs_nt == "NM_000546.6:c.642T>G"].score.iloc[0])
if abs(v2 - gq) > 1e-6:
    raise SystemExit(f"Funk deposits disagree for c.642T>G: {gq} vs {v2}")
OUT["funk_c642TG_paper_deposit"] = v2

# ---------------------------------------------------------------- ClinVar VCV 140943
x = open(DL / "clinvar" / "vcv_140943.xml").read()
hdr = re.search(r'Accession="(VCV\d+)" Version="(\d+)"', x)
OUT["clinvar_accession"], OUT["clinvar_version"] = hdr.group(1), int(hdr.group(2))
cas = re.findall(r"<ClinicalAssertion .*?</ClinicalAssertion>", x, re.S)
cnt = collections.Counter()
for ca in cas:
    c = re.findall(r"<GermlineClassification>(.*?)</GermlineClassification>", ca, re.S)
    lab = re.sub(r"<[^>]+>", "", c[0]).strip().lower() if c else "none"
    cnt[lab] += 1
pd.DataFrame(sorted(cnt.items()), columns=["classification", "n"]).to_csv(RES / "clinvar_140943.tsv", sep="\t",
                                                                         index=False)
print("ClinVar", OUT["clinvar_version"], dict(cnt), flush=True)
OUT["clinvar_n_submissions"] = int(len(cas))
OUT["clinvar_n_likely_benign"] = int(cnt.get("likely benign", 0))
OUT["clinvar_n_vus"] = int(cnt.get("uncertain significance", 0))
agg = re.search(r"<Classifications>\s*<GermlineClassification[^>]*>.*?<Description>(.*?)</Description>", x, re.S)
OUT["clinvar_aggregate"] = agg.group(1) if agg else ""

# ---------------------------------------------------------------- cancerhotspots v2, residue 214
xl = pd.read_excel(DL / "hotspots" / "hotspots_v2.xls", sheet_name="SNV-hotspots", engine="xlrd")
sel = xl[(xl.Hugo_Symbol == "TP53") & (xl.Amino_Acid_Position.astype(str) == "214")]
if len(sel) == 0 or sel.Mutation_Count.nunique() != 1:
    raise SystemExit(f"unexpected TP53 214 rows: {len(sel)}")
alleles = {}
for v in sel.Variant_Amino_Acid.astype(str):  # one row per variant amino acid, "R:35"
    a, n = v.split(":")
    alleles[a] = int(n)
codons = dict((c.rsplit(":", 1)[0], int(c.rsplit(":", 1)[1])) for c in str(sel.Codon_Change.iloc[0]).split("|"))
hs = pd.DataFrame(sorted(alleles.items(), key=lambda t: (-t[1], t[0])), columns=["alt", "n"])
hs.to_csv(RES / "hotspots_214.tsv", sep="\t", index=False)
print("hotspots 214", sel.Reference_Amino_Acid.iloc[0], sel.Mutation_Count.iloc[0], alleles, codons, flush=True)
OUT["hotspots_214_total"] = int(sel.Mutation_Count.iloc[0])
if sum(alleles.values()) != OUT["hotspots_214_total"]:
    raise SystemExit("allele counts do not add up to Mutation_Count")
for a, n in alleles.items():
    OUT[f"hotspots_214_{a}"] = n
OUT["hotspots_214_caT_caG"] = codons.get("caT/caG", 0)
OUT["hotspots_tp53_total_mutations"] = int(sel.Total_Mutations_in_Gene.iloc[0])

(RES / "numbers_02.json").write_text(json.dumps(OUT, indent=1, sort_keys=True, default=float) + "\n")
print(json.dumps(OUT, indent=1, default=float))
