"""Step 2: where does TMTC3 rank among the proteins whose abundance tracks MANBAL, in cell-line and tumor proteomes?

For each dataset, MANBAL protein is correlated with every other protein across samples, and TMTC3's rank among the
partners is recorded (1 = the protein that tracks MANBAL most closely). The reverse rank (MANBAL among TMTC3's
partners) is recorded too.
  - CCLE (Nusinow et al. 2020) and ProCan (Goncalves et al. 2022): Pearson r, pairwise complete, partners with at
    least 90 (CCLE) or 150 (ProCan) shared cell lines; duplicate gene symbols averaged.
  - CPTAC pan-cancer freeze (harmonized BCM proteome): Pearson r within each cohort, tumors and adjacent normal tissue
    separately; partners quantified in at least 60% of the samples, with at least 25 pairs.
  - Three tumor proteomes outside CPTAC (Stewart 2019 lung squamous, Johansson 2019 breast, Liu 2021 esophageal
    squamous, tumors and adjacent tissue): Spearman rho, partners quantified in at least 60% of samples, at least 30
    pairs; the dataset counts only if the positive control (RPN2 among the top 1% of RPN1's partners) passes.
Outputs: results/coabundance_ranks.tsv, results/ccle_pair.tsv, results/procan_pair.tsv, results/ccle_partners.tsv,
         results/ccle_no_blood.tsv (CCLE without haematopoietic and lymphoid lines)
"""
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CPTAC_NORMAL, CPTAC_TUMOR, DL, MANBAL_ENSG, TMTC3_ENSG, pearson_vs, rank_of,  # noqa: E402
                    spearman_vs, write_tsv)

rows = []


def both_ways(X, ids, a, b, fn, min_n):
    """Rank of b among a's partners and of a among b's partners; X is features x samples."""
    ia, ib = list(ids).index(a), list(ids).index(b)
    ra, na = fn(X, X[ia], min_n)
    rb, _ = fn(X, X[ib], min_n)
    rank, ncand, r = rank_of(ra, ids, b, a)
    rev, _, _ = rank_of(rb, ids, a, b)
    top = pd.Series(ra, index=ids).drop(a).dropna().sort_values(ascending=False)
    return dict(r=r, n_pairs=int(na[ib]), tmtc3_rank=rank, n_candidates=ncand, manbal_rank_for_tmtc3=rev,
                top_partner=top.index[0], top_r=float(top.iloc[0]),
                next_partner=top.drop(b).index[0], next_r=float(top.drop(b).iloc[0])), ra


# ------------------------------------------------------------------ CCLE
c = pd.read_csv(DL / "ccle" / "protein_quant_current_normalized.csv.gz", low_memory=False)
samp = [k for k in c.columns if re.search(r"_TenPx\d+$", k)]
c = c[c.Gene_Symbol.notna()]
acc2sym = c.drop_duplicates("Uniprot_Acc").set_index("Uniprot_Acc")["Gene_Symbol"].to_dict()
M = c.groupby("Gene_Symbol")[samp].mean()
res, r_ccle = both_ways(M.to_numpy(float), M.index, "MANBAL", "TMTC3", pearson_vs, 90)
rows.append(dict(dataset="CCLE", group="cell_lines", kind="cell lines", method="pearson", n_samples=len(samp), **res))
pair = M.loc[["MANBAL", "TMTC3"]].T.dropna()
pair.index.name = "sample"
write_tsv(pair.reset_index().sort_values("sample"), "ccle_pair.tsv")
part = pd.DataFrame({"gene": M.index, "r": r_ccle}).dropna()
part = part[part.gene != "MANBAL"].sort_values(["r", "gene"], ascending=[False, True])
write_tsv(part, "ccle_partners.tsv")
# lineage check: the same ranking without haematopoietic and lymphoid lines, which sit low on both proteins
heme = [k for k in samp if "HAEMATOPOIETIC_AND_LYMPHOID" in k]
Mn = M[[k for k in samp if k not in heme]]
res_nb, _ = both_ways(Mn.to_numpy(float), Mn.index, "MANBAL", "TMTC3", pearson_vs, 90)
write_tsv(pd.DataFrame([dict(dataset="CCLE", subset="without haematopoietic and lymphoid lines",
                             n_blood_samples_with_both=int(pair.index.isin(heme).sum()), **res_nb)]), "ccle_no_blood.tsv")

# ------------------------------------------------------------------ ProCan
p = pd.read_csv(DL / "procan" / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt", sep="\t", index_col=0)
names = [acc2sym.get(k.split(";")[0], k.split(";")[1].replace("_HUMAN", "")) if ";" in k else k for k in p.columns]
p.columns = names
P = p.T.groupby(level=0).mean()
res, _ = both_ways(P.to_numpy(float), P.index, "MANBAL", "TMTC3", pearson_vs, 150)
rows.append(dict(dataset="ProCan", group="cell_lines", kind="cell lines", method="pearson", n_samples=p.shape[0], **res))
pp = P.loc[["MANBAL", "TMTC3"]].T.dropna()
pp.index.name = "sample"
write_tsv(pp.reset_index().sort_values("sample"), "procan_pair.tsv")

# ------------------------------------------------------------------ CPTAC
for arm, cohorts in [("Tumor", CPTAC_TUMOR), ("Normal", CPTAC_NORMAL)]:
    for coh in cohorts:
        f = DL / "cptac" / coh / f"{coh}_proteomics_gene_abundance_log2_reference_intensity_normalized_{arm}.txt"
        d = pd.read_csv(f, sep="\t", na_values=["NA"], low_memory=False)
        d["gid"] = d["idx"].str.split(".").str[0]
        d = d.drop_duplicates("gid").set_index("gid").drop(columns=["idx"])
        X = d.to_numpy(float)
        pres = (~np.isnan(X)).mean(1)
        keep = pres >= 0.6
        row = dict(dataset=f"CPTAC {coh}", group="cptac_tumor" if arm == "Tumor" else "cptac_adjacent",
                   kind="tumor" if arm == "Tumor" else "adjacent", method="pearson", n_samples=X.shape[1])
        ids = d.index[keep]
        if X.shape[1] < 25 or MANBAL_ENSG not in ids or TMTC3_ENSG not in ids:
            row["note"] = "fewer than 25 samples" if X.shape[1] < 25 else "MANBAL or TMTC3 below 60% presence"
            rows.append(row)
            continue
        res, _ = both_ways(X[keep], ids, MANBAL_ENSG, TMTC3_ENSG, pearson_vs, 25)
        rs, _ = both_ways(X[keep], ids, MANBAL_ENSG, TMTC3_ENSG, spearman_vs, 25)
        res["spearman"] = rs["r"]
        res["tmtc3_rank_spearman"] = rs["tmtc3_rank"]
        rows.append({**row, **res})
        print(rows[-1]["dataset"], arm, res["tmtc3_rank"], round(res["r"], 3), flush=True)


# ------------------------------------------------------------------ tumor proteomes outside CPTAC
def read_sheet(path, sheet, header_row):
    wb = openpyxl.load_workbook(path, read_only=True)
    rws = list(wb[sheet].iter_rows(values_only=True))
    hdr = [str(x) if x is not None else "" for x in rws[header_row]]
    return pd.DataFrame(rws[header_row + 1:], columns=hdr)


def to_matrix(df, gene_col, cols):
    X = df[cols].apply(pd.to_numeric, errors="coerce")
    X.index = df[gene_col].astype(str).str.strip()
    X = X[~X.index.isin(["", "None", "nan", "NA"])]
    X = X.assign(_n=X.notna().sum(1)).sort_values("_n", ascending=False, kind="mergesort")
    return X[~X.index.duplicated()].drop(columns="_n")     # duplicate symbols: keep the best-covered row


def outside(name, X, kind):
    pres = X.notna().mean(1)
    E = X[pres >= 0.6]
    row = dict(dataset=name, group="other_tumor" if kind == "tumor" else "other_adjacent", kind=kind,
               method="spearman", n_samples=X.shape[1])
    ids = E.index
    Xe = E.to_numpy(float)
    rc, _ = spearman_vs(Xe, Xe[list(ids).index("RPN1")], 30)
    crank, cn, _ = rank_of(rc, ids, "RPN2", "RPN1")
    row.update(control_rank=crank, control_n=cn, control_pass=crank <= max(1, int(np.floor(0.01 * cn))))
    if "MANBAL" not in ids or "TMTC3" not in ids:
        row["note"] = "MANBAL or TMTC3 below 60% presence"
        rows.append(row)
        return
    res, _ = both_ways(Xe, ids, "MANBAL", "TMTC3", spearman_vs, 30)
    rows.append({**row, **res})
    print(name, res["tmtc3_rank"], res["n_candidates"], round(res["r"], 3), "control", crank, flush=True)


D = DL / "cohorts"
df = read_sheet(D / "41467_2019_11452_MOESM6_ESM.xlsx", "TMT Expression", 0)
outside("Stewart 2019 lung squamous", to_matrix(df, "Symbol", [c for c in df.columns if re.match(r"^SCC\d+$", c)]),
        "tumor")

f = D / "41467_2019_9018_MOESM3_ESM.xlsx"
df = read_sheet(f, "1 Prot FDR 9995 quant", 2)
ann = read_sheet(f, "Tumor annotations", 0)
A9 = ann.iloc[:, [9, 10, 11]].dropna()
A9 = A9[A9.iloc[:, 0].astype(str).str.startswith("OSL")]
cols = []
for tid, st, tag in A9.itertuples(index=False):
    col = "Set %d TMT10Tag_%s" % (int(float(st)), str(tag).strip())
    assert col in df.columns, col
    cols.append(col)
X = to_matrix(df, "Gene Symbol", cols)
if np.nanmin(X.to_numpy()) >= 0:     # ratios: log-transform (ranks are unchanged, but zeros become missing)
    X = np.log2(X.where(X > 0))
outside("Johansson 2019 breast", X, "tumor")

df = read_sheet(D / "41467_2021_25202_MOESM3_ESM.xlsx", "b. 9,300 proteins", 0)
outside("Liu 2021 esophageal squamous", to_matrix(df, "Gene symbol", [c for c in df.columns if re.match(r"^\d+T$", c)]),
        "tumor")
outside("Liu 2021 esophageal adjacent", to_matrix(df, "Gene symbol", [c for c in df.columns if re.match(r"^\d+N$", c)]),
        "adjacent")

T = pd.DataFrame(rows)
T["pct"] = 100.0 * T.tmtc3_rank / T.n_candidates
write_tsv(T, "coabundance_ranks.tsv")
pd.set_option("display.width", 250)
print(T[["dataset", "kind", "n_samples", "n_pairs", "r", "tmtc3_rank", "n_candidates", "pct",
         "manbal_rank_for_tmtc3"]].to_string(index=False))
