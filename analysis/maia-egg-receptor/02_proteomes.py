"""Step 2: FCRL3 and reference proteins in public proteomes of human oocytes, follicular fluid, and granulosa cells,
and a detectability control (FCRL3 in CCLE cell-line proteomes).

Each supplementary table is searched row by row for the UniProt accession, the gene symbol (word-bounded), and the
protein name of each target. Oocyte proteomes count as informative when they detect JUNO (the established egg
receptor for sperm IZUMO1). Outputs (results/): proteome_presence.tsv (one row per table and target: matching rows),
proteome_tables.tsv (proteins per table and the JUNO, CD9, and ZP2 peptide counts where given), ccle_fcrl3.tsv.
"""
import io
import zipfile

import pandas as pd

from common import DL, write_tsv

SUP = DL / "supp"
PAT = {
    "FCRL3": r"Q96P31|\bFCRL3\b|\bFCRH3\b|\bIRTA3\b|Fc receptor-like protein 3\b",
    "JUNO": r"A6ND01|\bIZUMO1R\b|\bFOLR4\b|Sperm-egg fusion protein Juno",
    "CD9": r"P21926|\bCD9\b",
    "ZP2": r"Q05996|\bZP2\b",
    "any other FCRL": r"Q96LA6|Q96LA5|Q96PJ5|Q96RD9|Q6DN72|\bFCRL[12456AB]\b|Fc receptor-like protein [12456]\b",
    "Fc gamma receptor": r"P12314|P12318|P31994|P08637|O75015|\bFCGR(?:1A|2A|2B|3A|3B)\b",
}


def xlsx(path_or_bytes, sheet, header=None):
    return pd.read_excel(path_or_bytes, sheet_name=sheet, header=header, dtype=str)


def blob(df):
    return df.fillna("").astype(str).agg(" | ".join, axis=1)


def scan(label, kind, df, n_proteins):
    b = blob(df)
    rows = []
    for k, p in PAT.items():
        rows.append({"table": label, "kind": kind, "n_proteins": n_proteins, "target": k,
                     "matching_rows": int(b.str.contains("(?:" + p + ")", regex=True).sum())})
    return rows


rows, tables = [], []
hro = zipfile.ZipFile(SUP / "PMC13037814_hoag021_supplementary_data.zip").read("R3_Supplementary_Tables_EO.xlsx")

# Single rescue-IVM MII oocytes (n = 10), all identified proteins (Table S7)
s7 = xlsx(io.BytesIO(hro), "Supplementary Table S7", header=2).dropna(subset=["protein_Id"])
pep = pd.to_numeric(s7.nrPeptides)
acc = dict(zip(s7.protein_Id, pep))
rows += scan("single MII oocytes (2026)", "oocyte", s7, len(s7))
tables.append({"table": "single MII oocytes (2026)", "kind": "oocyte", "n_proteins": len(s7),
               "median_peptides": float(pep.median()), "JUNO_peptides": acc.get("A6ND01"),
               "CD9_peptides": acc.get("P21926"), "ZP2_peptides": acc.get("Q05996")})

# Follicular-fluid extracellular vesicles from single follicles (Table S2)
s2 = xlsx(io.BytesIO(hro), "Supplementary Table S2", header=3).dropna(subset=["protein_Id"])
rows += scan("follicular-fluid vesicles (2026)", "follicular fluid", s2, len(s2))
tables.append({"table": "follicular-fluid vesicles (2026)", "kind": "follicular fluid", "n_proteins": len(s2)})

# Single GV, in vitro matured, and in vivo matured oocytes (2022), proteins and peptides
mp = xlsx(SUP / "PMC9396076_mmc3.xlsx", "Proteins", header=1)
mq = mp[mp.Quantified == "Yes"]
cells = [c for c in mp.columns if c.split(".")[0] in ("GV", "IVM", "IVO")]
rows += scan("single GV, IVM, and IVO oocytes (2022)", "oocyte", mp, len(mq))
jr = mp[mp.Uniprot == "A6ND01"].iloc[0]
tables.append({"table": "single GV, IVM, and IVO oocytes (2022)", "kind": "oocyte", "n_proteins": len(mq),
               "n_listed": len(mp), "n_oocytes": len(cells), "JUNO_peptides": int(jr["Unique.Peptides"]),
               "JUNO_oocytes_quantified": int(pd.to_numeric(jr[cells], errors="coerce").notna().sum()),
               "ZP2_peptides": int(mp[mp.Uniprot == "Q05996"].iloc[0]["Unique.Peptides"])})
peps = xlsx(SUP / "PMC9396076_mmc3.xlsx", "Peptides", header=1)
rows += scan("single-oocyte peptides (2022)", "oocyte peptides", peps, len(peps))

# Small antral follicular fluid (2021), Table S1
ff1 = xlsx(SUP / "PMC7891813_deaa335_supplementary_table_s1.xlsx", 0, header=1).dropna(subset=["Accession "])
n_ff1 = len(ff1)
rows += scan("small antral follicular fluid (2021)", "follicular fluid", ff1, n_ff1)
tables.append({"table": "small antral follicular fluid (2021)", "kind": "follicular fluid", "n_proteins": n_ff1})

# Small antral follicular fluid, polycystic and normal ovaries (2022), Table S1: valid values per group
lz = zipfile.ZipFile(SUP / "PMC8954146_life-12-00391-s001.zip")
name = next(n for n in lz.namelist() if n.endswith(".xlsx"))
ff2 = xlsx(io.BytesIO(lz.read(name)), "Table S1", header=1).dropna(subset=["Accession"])
ff2.columns = ["No", "Accession", "Gene symbol", "Description", "valid_nonPCOS", "valid_PCOS"]
rows += scan("small antral follicular fluid (2022)", "follicular fluid", ff2, len(ff2))
f3row = ff2[ff2.Accession == "Q96P31"]
tables.append({"table": "small antral follicular fluid (2022)", "kind": "follicular fluid", "n_proteins": len(ff2),
               "FCRL3_valid_nonPCOS": int(f3row.valid_nonPCOS.iloc[0]), "FCRL3_valid_PCOS": int(f3row.valid_PCOS.iloc[0]),
               "max_valid_nonPCOS": int(pd.to_numeric(ff2.valid_nonPCOS).max()),
               "max_valid_PCOS": int(pd.to_numeric(ff2.valid_PCOS).max())})

# Follicular fluid (2026), three supplementary tables
for f in sorted(SUP.glob("PMC13022172_*.xlsx")):
    for sh, df in pd.read_excel(f, sheet_name=None, header=None, dtype=str).items():
        rows += scan(f"follicular fluid (2026) {f.name.split('_')[-2]}", "follicular fluid", df, len(df))

# Human granulosa cells (2021), MaxQuant proteinGroups
gr = pd.read_excel(SUP / "PMC8604824_418_2021_2019_MOESM1_ESM.xlsx", sheet_name=0, header=1, dtype=str)
gr = gr[gr["Protein IDs"].notna() & ~gr["Protein IDs"].str.contains("REV__|CON__", na=False)]
rows += scan("granulosa cells (2021)", "granulosa", gr, len(gr))
tables.append({"table": "granulosa cells (2021)", "kind": "granulosa", "n_proteins": len(gr)})

write_tsv(pd.DataFrame(rows), "proteome_presence.tsv")
write_tsv(pd.DataFrame(tables), "proteome_tables.tsv")

# detectability control: FCRL3 in CCLE proteomics (Nusinow et al. 2020)
c = pd.read_csv(DL / "ccle" / "protein_quant_current_normalized.csv.gz", low_memory=False)
lines = [x for x in c.columns if "_TenPx" in x]
r = c[(c.Gene_Symbol == "FCRL3") | c.Uniprot_Acc.astype(str).str.contains("Q96P31")]
if len(r) != 1:
    raise SystemExit(f"expected one FCRL3 row in CCLE proteomics, found {len(r)}")
v = pd.to_numeric(r.iloc[0][lines], errors="coerce").dropna().sort_values(ascending=False)
cl = pd.DataFrame({"cell_line": [x.split("_TenPx")[0] for x in v.index], "value": v.values})
cl["n_lines_total"] = len({x.split("_TenPx")[0] for x in lines})
write_tsv(cl, "ccle_fcrl3.tsv")

# the curated UniProt entry for FCRL3 (statements about eggs, as cached)
from common import load_json  # noqa: E402

u = load_json(DL / "api" / "uniprot_Q96P31.json")
st = []
for cmt in u["comments"]:
    if cmt["commentType"] in ("FUNCTION", "TISSUE SPECIFICITY"):
        for t in cmt.get("texts", []):
            for sent in t["value"].split(". "):
                if "oocyte" in sent.lower() or "JUNO" in sent:
                    st.append({"entry": "Q96P31", "entry_version": u["entryAudit"]["entryVersion"],
                               "last_annotation_update": u["entryAudit"]["lastAnnotationUpdateDate"],
                               "comment": cmt["commentType"], "sentence": sent.strip()})
write_tsv(pd.DataFrame(st), "uniprot_fcrl3_egg_statements.tsv")
