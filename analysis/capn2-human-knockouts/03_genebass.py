"""Step 3: CAPN2 loss-of-function burden in UK Biobank exomes (Genebass), beside LDLR as a known coronary gene.

Coronary and vascular phenotypes are UK Biobank first-occurrence fields: I20 angina (131296), I21 acute myocardial
infarction (131298), I25 chronic ischemic heart disease (131306), I70 atherosclerosis (131380), I50 heart failure
(131354), and I63 cerebral infarction (131366). The burden z is signed by the burden beta.
Outputs (results/): genebass_selected.tsv, genebass_summary.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy.stats import norm  # noqa: E402
from common import load, write_tsv  # noqa: E402

FIELDS = {"131296": "angina (I20)", "131298": "acute myocardial infarction (I21)",
          "131306": "chronic ischemic heart disease (I25)", "131380": "atherosclerosis (I70)",
          "131354": "heart failure (I50)", "131366": "cerebral infarction (I63)"}
rows, summ = [], []
for gene, fn in (("CAPN2", "genebass_capn2_plof.json"), ("LDLR", "genebass_ldlr_plof.json")):
    G = pd.DataFrame(load(fn)["phewas"])
    if set(G.gene_symbol) != {gene}:
        raise SystemExit(f"unexpected Genebass answer in {fn}")
    b = G.dropna(subset=["Pvalue_Burden"])
    summ.append(dict(gene=gene, n_tests=len(b), n_variants=int(G.total_variants.iloc[0]),
                     min_p_burden=float(b.Pvalue_Burden.min()), n_p_below_2_5e6=int((b.Pvalue_Burden < 2.5e-6).sum())))
    sel = b[(b.trait_type == "icd_first_occurrence") & b.phenocode.isin(FIELDS)].copy()
    if len(sel) != len(FIELDS):
        raise SystemExit(f"{gene}: selected phenotypes missing")
    sel["gene"] = gene
    sel["label"] = sel.phenocode.map(FIELDS)
    sel["z_signed"] = norm.isf(sel.Pvalue_Burden / 2) * sel.BETA_Burden.apply(lambda x: 1 if x > 0 else -1)
    rows.append(sel[["gene", "phenocode", "label", "BETA_Burden", "Pvalue_Burden", "z_signed", "total_variants"]])
S = pd.concat(rows).reset_index(drop=True)
S["order"] = S.phenocode.map({k: i for i, k in enumerate(FIELDS)})
S = S.sort_values(["gene", "order"]).drop(columns="order").reset_index(drop=True)
print(S.to_string(), flush=True)
write_tsv(S, "genebass_selected.tsv")
write_tsv(pd.DataFrame(summ), "genebass_summary.tsv")
