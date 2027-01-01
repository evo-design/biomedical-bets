#!/usr/bin/env python3
"""Step 01: build per-line complex I calls and covariates, and extract the dependency matrices.

Reads the raw public files (DepMap 24Q4, CCLE and ProCan proteomics, DEMETER2) and writes to DATA/gpi-complex-i/extract/:
  lines.tsv            one row per DepMap model with RNA, copy number and mutation data ("omics models"): annotation,
                       growth rate, protein-low calls for NDUFS4/NDUFS7/NDUFV2 and for any complex I subunit, the genetic
                       routes, per-line counts of protein-low calls, and mean complex I subunit z scores per dataset
  gene_effect.parquet  Chronos gene effect for the omics models that were CRISPR-screened
  d2.parquet           DEMETER2 combined RNAi scores for omics models
  genetic_calls.tsv    every genetic loss call for complex I genes (model, gene, route)
  common_essentials.txt

Definitions:
  - protein z: per protein, across omics models measured in that dataset, for proteins measured in at least 80% of
    those models; a call is z < -2.5
  - loss-of-function: DepMap LikelyLoF with allele fraction >= 0.6, or LoH >= 0.5 at the gene, or two or more such hits;
    variants with a benign ClinVar classification (VEP ClinVar field) are not counted, which removes common mtDNA
    start-codon polymorphisms such as MT-ND1 m.3308T>C and MT-ND5 m.12338T>C
  - deep deletion: relative copy number < 0.25 (OmicsCNGene is the untransformed relative copy ratio in 24Q4)
  - RNA null: log2(TPM+1) < 1 for a gene whose median across models is >= 3
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DM = PUBLIC / "data" / "depmap_24q4"
DL = DATA / "gpi-complex-i" / "dl"
OUT = DATA / "gpi-complex-i" / "extract"
OUT.mkdir(parents=True, exist_ok=True)

UNIT = ["NDUFS4", "NDUFS7", "NDUFV2"]   # CORUM "respiratory chain complex I (intermediate II)" members
Z_CUT = -2.5
MIN_COVER = 0.8


def sym(c):
    return re.sub(r" \(\d+\)$", "", c)


# The 37 nuclear-encoded complex I subunits (HGNC NDUF symbols). Excluded: assembly factors (NDUFAF*), NDUFA4 and
# NDUFA4L2 (cytochrome c oxidase, complex IV), and pseudogenes, antisense, divergent and readthrough transcripts
# (NDUF*P*, *-AS1, *-DT, NDUFC2-KCTD14) that share the prefix in the copy-number table.
CI_NUCLEAR = re.compile(r"NDUF(A([1-9]|1[0-3])|AB1|B([1-9]|1[01])|C[12]|S[1-8]|V[1-3])")


def is_nduf(g):
    return bool(CI_NUCLEAR.fullmatch(g)) and g != "NDUFA4"


def read_matrix(path, keep=None):
    """DepMap model x gene CSV; columns renamed to symbols. keep: function on the symbol to select columns."""
    head = pd.read_csv(path, nrows=0).columns
    if keep is None:
        x = pd.read_csv(path, index_col=0)
    else:
        use = [0] + [i for i, c in enumerate(head) if i > 0 and keep(sym(c))]
        x = pd.read_csv(path, index_col=0, usecols=use)
    x.columns = [sym(c) for c in x.columns]
    if x.columns.duplicated().any():
        dup = sorted(set(x.columns[x.columns.duplicated()]))
        print(f"warning: {path.name}: {len(dup)} duplicated symbols, first kept: {dup[:5]}", flush=True)
        x = x.loc[:, ~x.columns.duplicated()]
    x.index = x.index.astype(str)
    return x


mt = pd.read_csv(DM / "Model.csv", low_memory=False).set_index("ModelID")
ge = read_matrix(DM / "CRISPRGeneEffect.csv")
ex = read_matrix(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
cn_head = [sym(c) for c in pd.read_csv(DM / "OmicsCNGene.csv", nrows=0).columns[1:]]
CI_GENES = lambda g: is_nduf(g) or g.startswith("MT-ND")  # noqa: E731
cn = read_matrix(DM / "OmicsCNGene.csv", keep=CI_GENES)
loh = read_matrix(DL / "depmap_24q4" / "OmicsLoH.csv", keep=CI_GENES)
mut = pd.read_csv(DM / "OmicsSomaticMutations.csv", usecols=["ModelID", "HugoSymbol", "LikelyLoF", "AF", "VepClinSig"],
                  low_memory=False)
print("shapes: gene effect", ge.shape, "expression", ex.shape, "CN (complex I genes)", cn.shape,
      "mutations", mut.shape, flush=True)

# omics models: expression + copy number + any mutation record + annotation; analysis cells: also CRISPR-screened
mut_models = set(mut["ModelID"].astype(str))
omics = [m for m in ex.index if m in cn.index and m in mut_models and m in mt.index]
oset = set(omics)
cells = [m for m in ge.index if m in oset]
print(f"omics models {len(omics)}; CRISPR-screened omics models {len(cells)}", flush=True)


# ---------------------------------------------------------------- proteomics
def ccle_prot():
    d = pd.read_csv(DL / "ccle_prot" / "protein_quant_current_normalized.csv.gz", low_memory=False)
    sc = [c for c in d.columns if "_TenPx" in c and not c.endswith("_Peptides")]
    d = d[d["Gene_Symbol"].notna()]
    # one row per symbol: the row with the fewest missing values (stable sort keeps file order among ties)
    d = d.assign(nn=d[sc].isna().sum(axis=1)).sort_values("nn", kind="mergesort").drop_duplicates("Gene_Symbol")
    x = d.set_index("Gene_Symbol")[sc].T
    x.index = x.index.str.replace(r"_TenPx\d+$", "", regex=True)
    name2id = {n: i for i, n in mt["CCLEName"].dropna().items()}
    x = x[x.index.isin(list(name2id))]
    x.index = [name2id[n] for n in x.index]
    return x.groupby(level=0).mean()   # replicate profiles of a line averaged


def procan_prot():
    x = pd.read_csv(DL / "procan" / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt", sep="\t", index_col=0,
                    low_memory=False)
    gt = pd.read_csv(DL / "depmap_24q4" / "Gene.csv", low_memory=False)
    u2s = {}
    for s, u in zip(gt["symbol"], gt["uniprot_ids"].fillna("")):
        for k in str(u).split("|"):
            if k:
                u2s.setdefault(k, s)
    syms = [u2s.get(str(c).split(";")[0]) for c in x.columns]
    keep = [i for i, s in enumerate(syms) if s is not None]
    x = x.iloc[:, keep]
    x.columns = [syms[i] for i in keep]
    x = x.T.groupby(level=0).mean().T
    s2id = {s: i for i, s in mt["SangerModelID"].dropna().items()}
    ids = [s2id.get(str(i).split(";")[0]) for i in x.index]
    ok = np.array([i is not None for i in ids])
    x = x.loc[ok]
    x.index = [i for i in ids if i is not None]
    return x.groupby(level=0).mean()


lines = pd.DataFrame(index=pd.Index(omics, name="ModelID"))
lines["screened"] = [m in set(cells) for m in omics]
for col in ("StrippedCellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "PatientID",
            "EngineeredModel", "CulturedResistanceDrug"):
    lines[col] = mt.loc[omics, col].values
gr = pd.read_csv(DL / "depmap_24q4" / "CRISPRInferredModelGrowthRate.csv").set_index("ModelID")
lines["growth_raw"] = gr.apply(pd.to_numeric, errors="coerce").mean(axis=1).reindex(omics).values

lines["unit_prot_low"] = False
lines["any_nduf_low"] = False
lines["unit_routes"] = ""
nduf_union = set()
prot_summary = {}
for name, loader in (("ccle", ccle_prot), ("procan", procan_prot)):
    P = loader()
    P = P.loc[[m for m in P.index if m in oset]]
    P = P.loc[:, P.notna().mean() >= MIN_COVER]
    Z = (P - P.mean()) / P.std()
    L = Z < Z_CUT
    nd = sorted(c for c in Z.columns if is_nduf(c))
    nduf_union |= set(nd)
    other = [c for c in nd if c not in UNIT]
    print(f"{name}: {P.shape[0]} omics models x {P.shape[1]} proteins (>= {MIN_COVER:.0%} coverage); "
          f"{int(L.values.sum())} low calls; NDUF subunits {len(nd)}; unit members kept {[g for g in UNIT if g in Z.columns]}",
          flush=True)
    prot_summary[name] = {"n_models": int(P.shape[0]), "n_proteins": int(P.shape[1]), "n_low_calls": int(L.values.sum()),
                          "nduf_subunits": nd}
    lines[f"in_{name}"] = lines.index.isin(P.index)
    lines[f"nlow_{name}"] = L.sum(axis=1).reindex(omics).fillna(0).astype(int).values
    lines[f"n_nduf_{name}"] = len(nd)
    lines[f"ndufz_{name}"] = Z[nd].mean(axis=1).reindex(omics).values
    lines[f"ndufz_other_{name}"] = Z[other].mean(axis=1).reindex(omics).values
    for g in UNIT:
        if g in Z.columns:
            lines[f"z_{g}_{name}"] = Z[g].reindex(omics).values
            hit = L[g].reindex(omics).fillna(False).astype(bool).values
            lines["unit_prot_low"] |= hit
            lines.loc[hit, "unit_routes"] += f"{g}:{name};"
    lines["any_nduf_low"] |= L[nd].any(axis=1).reindex(omics).fillna(False).astype(bool).values
print("NDUF subunits measured in either dataset:", len(nduf_union), flush=True)
prot_summary["nduf_union"] = sorted(nduf_union)
(OUT / "proteomics_summary.json").write_text(json.dumps(prot_summary, indent=1, sort_keys=True) + "\n")

# ---------------------------------------------------------------- genetic routes
genes_all = sorted(set(ex.columns) | set(cn_head))
nuc = [g for g in genes_all if is_nduf(g)]
mtnd = [g for g in genes_all if g.startswith("MT-ND")]
lofm = mut[mut["LikelyLoF"].astype(str).str.lower().isin(["true", "1", "1.0"])
           & mut["ModelID"].isin(oset) & mut["HugoSymbol"].isin(set(nuc) | set(mtnd))].copy()
# a benign ClinVar classification (e.g. the common start-codon polymorphisms MT-ND1 m.3308T>C and MT-ND5 m.12338T>C,
# which VEP labels start_lost) does not count as a loss-of-function variant
benign = lofm["VepClinSig"].fillna("").astype(str).str.contains("benign", case=False)
print(f"LikelyLoF complex I variants: {len(lofm)}; with a benign ClinVar classification, not counted: {int(benign.sum())} "
      f"({lofm.loc[benign, 'ModelID'].nunique()} models; genes {sorted(set(lofm.loc[benign, 'HugoSymbol']))})", flush=True)
lofm = lofm[~benign]
lofm["AF"] = pd.to_numeric(lofm["AF"], errors="coerce")
ag = lofm.groupby(["ModelID", "HugoSymbol"]).agg(n=("AF", "size"), af=("AF", "max")).reset_index()
ag["loh"] = [loh.at[m, g] if (m in loh.index and g in loh.columns) else np.nan for m, g in zip(ag["ModelID"], ag["HugoSymbol"])]
ag = ag[(ag["af"] >= 0.6) | (ag["loh"] >= 0.5) | (ag["n"] >= 2)]
calls = [(m, g, "lof") for m, g in zip(ag["ModelID"], ag["HugoSymbol"])]
R = cn.reindex(index=omics, columns=[g for g in nuc if g in cn.columns])
for g in R.columns:
    for m in R.index[(R[g] < 0.25).values]:
        calls.append((m, g, "deep_deletion"))
E = ex.reindex(index=omics)[UNIT]
med = ex[UNIT].median()
for g in UNIT:
    if med[g] >= 3.0:
        for m in E.index[(E[g] < 1.0).values]:
            calls.append((m, g, "rna_null"))
gc = pd.DataFrame(calls, columns=["ModelID", "gene", "route"]).sort_values(["ModelID", "gene", "route"])
gc.to_csv(OUT / "genetic_calls.tsv", sep="\t", index=False)
unit_gen = set(gc.loc[gc["gene"].isin(UNIT), "ModelID"])
nuc_gen = set(gc.loc[gc["gene"].isin(nuc) & gc["route"].isin(["lof", "deep_deletion"]), "ModelID"])
mt_gen = set(gc.loc[gc["gene"].isin(mtnd) & (gc["route"] == "lof"), "ModelID"])
lines["unit_genetic"] = lines.index.isin(unit_gen)
lines["nuclear_nduf_loss"] = lines.index.isin(nuc_gen)
lines["mtnd_loss"] = lines.index.isin(mt_gen)
lines["unit_low"] = lines["unit_prot_low"] | lines["unit_genetic"]
print(f"genetic calls: unit members {len(unit_gen)} lines; nuclear NDUF LoF or deep deletion {len(nuc_gen)} lines; "
      f"MT-ND LoF {len(mt_gen)} lines (genes: {len(nuc)} nuclear NDUF, {len(mtnd)} MT-ND)", flush=True)
lines.to_csv(OUT / "lines.tsv", sep="\t")

# ---------------------------------------------------------------- dependency matrices
ge.loc[cells].to_parquet(OUT / "gene_effect.parquet")
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
d2.index = d2.index.str.split(" ").str[0]
d2 = d2.loc[~d2.index.duplicated()]
name2id = {n: i for i, n in mt["CCLEName"].dropna().items()}
d2 = d2.T
d2.index = [name2id.get(c) for c in d2.index]
d2 = d2.loc[[i is not None for i in d2.index]]
d2 = d2.groupby(level=0).mean()
d2 = d2.loc[sorted(m for m in d2.index if m in oset)]
d2.to_parquet(OUT / "d2.parquet")
ce = pd.read_csv(DL / "depmap_24q4" / "CRISPRInferredCommonEssentials.csv")
ce_genes = sorted({sym(s) for s in ce.iloc[:, 0].astype(str)})
(OUT / "common_essentials.txt").write_text("\n".join(ce_genes) + "\n")
print(f"DEMETER2: {d2.shape[0]} omics models x {d2.shape[1]} genes; common essentials {len(ce_genes)}", flush=True)
print("done", flush=True)
