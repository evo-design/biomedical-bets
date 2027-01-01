"""Step 02b: curated GWAS Catalog associations in the rs12080335 window (+-300 kb), release of 2026-12-08.

- Ethylmalonate associations already curated at the locus (the association is public as data): rows, studies,
  publications, and what the curators recorded as the reported gene.
- Waist-to-hip ratio associations (LYPLAL1 is a known fat-distribution locus), and CLSA ethylmalonate at the strongest
  of them, to test whether the ethylmalonate signal is the adiposity signal.

Writes results/gwascat_ethylmalonate_rows.tsv, results/gwascat_whr_leads.tsv and results/numbers_02b.json.
Reads the association table (755 MB unzipped; the zip is 74 MB) in chunks (about 3 GB of memory); run through SLURM.
"""
import json
import zipfile

import numpy as np
import pandas as pd

from common import DL, POS, RESULTS, WINDOW, dump, load_gwas

ZIP = DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip"
COLS = ["CHR_ID", "CHR_POS", "DISEASE/TRAIT", "MAPPED_TRAIT", "P-VALUE", "SNPS", "STRONGEST SNP-RISK ALLELE",
        "REPORTED GENE(S)", "MAPPED_GENE", "PUBMEDID", "FIRST AUTHOR", "DATE", "STUDY ACCESSION"]
zf = zipfile.ZipFile(ZIP)
name = [n for n in zf.namelist() if n.endswith(".tsv")]
if len(name) != 1:
    raise SystemExit(f"expected one TSV in {ZIP}, found {name}")
keep = []
n_rows = 0
with zf.open(name[0]) as f:
    for ch in pd.read_csv(f, sep="\t", dtype=str, usecols=COLS, chunksize=200_000, on_bad_lines="warn"):
        n_rows += len(ch)
        ch = ch[ch.CHR_ID == "1"].copy()
        ch["pos"] = pd.to_numeric(ch.CHR_POS, errors="coerce")
        keep.append(ch[(ch.pos >= WINDOW[0]) & (ch.pos <= WINDOW[1])])
a = pd.concat(keep)
if n_rows < 500_000:
    raise SystemExit(f"only {n_rows} association rows read; the file looks truncated")
a["p"] = pd.to_numeric(a["P-VALUE"], errors="coerce")
num = {"gwascat_rows_total": int(n_rows), "gwascat_rows_window": int(len(a))}

# ---------------------------------------------------------------- curated ethylmalonate rows
em = a[a["DISEASE/TRAIT"].str.contains("ethylmalon", case=False, na=False)
       & ~a["DISEASE/TRAIT"].str.contains("methylmalon", case=False, na=False)].copy()
em = em.sort_values(["p", "STUDY ACCESSION"])
em[["STUDY ACCESSION", "PUBMEDID", "FIRST AUTHOR", "DATE", "DISEASE/TRAIT", "SNPS", "pos", "P-VALUE",
    "REPORTED GENE(S)", "MAPPED_GENE"]].to_csv(RESULTS / "gwascat_ethylmalonate_rows.tsv", sep="\t", index=False)
num["gwascat_em_rows"] = int(len(em))
num["gwascat_em_pubmed_ids"] = sorted(em.PUBMEDID.dropna().unique().tolist())
num["gwascat_em_n_publications"] = int(em.PUBMEDID.nunique())
rg = em["REPORTED GENE(S)"].fillna("").str.strip()
num["gwascat_em_n_rows_reported_gene_named"] = int((~rg.isin(["", "NR", "None", "Intergenic"])).sum())
num["gwascat_em_reported_gene_values"] = sorted(rg.unique().tolist())
num["gwascat_em_min_p"] = float(f"{em.p.min():.2g}")

# ---------------------------------------------------------------- waist-to-hip ratio rows and ethylmalonate at their SNPs
w = a[a["DISEASE/TRAIT"].str.contains(r"waist.*hip|hip.*waist|WHR", case=False, na=False, regex=True)].copy()
w = w.sort_values(["p", "SNPS"])
num["gwascat_whr_rows"] = int(len(w))
num["gwascat_whr_n_snps"] = int(w.SNPS.nunique())
clsa = load_gwas("clsa_ethylmalonate")
idx = clsa[clsa.pos == POS]
lead_whr = []
for snp, grp in w.groupby("SNPS", sort=False):
    r = grp.iloc[0]
    m = clsa[clsa.rsid == snp]
    lead_whr.append({"snp": snp, "pos": int(r.pos), "whr_p": r.p, "whr_trait": r["DISEASE/TRAIT"],
                     "whr_pubmed": r.PUBMEDID, "n_whr_rows": len(grp),
                     "clsa_em_z": float(m.z.iloc[0]) if len(m) == 1 else np.nan,
                     "clsa_em_p": float(m.p.iloc[0]) if len(m) == 1 else np.nan})
lead_whr = pd.DataFrame(lead_whr).sort_values(["whr_p", "snp"])
lead_whr.to_csv(RESULTS / "gwascat_whr_leads.tsv", sep="\t", index=False, float_format="%.4g")
top = lead_whr.iloc[0]
num["whr_lead_snp"] = top.snp
num["whr_lead_p"] = float(f"{top.whr_p:.2g}")
num["whr_lead_kb_from_index"] = int(round((top.pos - POS) / 1000))
num["whr_lead_clsa_em_abs_z"] = round(abs(top.clsa_em_z), 2)
num["whr_lead_clsa_em_p"] = round(top.clsa_em_p, 2)
top5 = lead_whr.head(5)
num["whr_top5_clsa_em_p_min"] = float(f"{top5.clsa_em_p.min():.2g}")
num["whr_top5_clsa_em_p_max"] = float(f"{top5.clsa_em_p.max():.2g}")
num["whr_top5_n_found_in_clsa"] = int(top5.clsa_em_z.notna().sum())
# waist-to-hip ratio associations inside the CLSA ethylmalonate p < 1e-8 block (from step 01)
L1 = json.load(open(RESULTS / "numbers_01.json"))
inb = lead_whr[(lead_whr.pos >= L1["clsa_block_start"]) & (lead_whr.pos <= L1["clsa_block_end"])]
num["whr_in_block_n_snps"] = int(len(inb))
num["whr_in_block_n_found_in_clsa"] = int(inb.clsa_em_z.notna().sum())
num["whr_in_block_max_abs_em_z"] = round(float(inb.clsa_em_z.abs().max()), 2)
num["whr_in_block_min_whr_p"] = float(f"{inb.whr_p.min():.2g}")

dump(num, "numbers_02b.json")
print(em[["STUDY ACCESSION", "PUBMEDID", "FIRST AUTHOR", "SNPS", "P-VALUE", "REPORTED GENE(S)", "MAPPED_GENE"]].to_string())
print(lead_whr.head(10).to_string(index=False))
