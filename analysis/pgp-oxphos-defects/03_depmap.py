"""Step 03. Is PGP more essential in cancer cell lines with low complex I protein? (DepMap 24Q4, ProCan proteomics)

Complex I score: for each line in the ProCan-DepMapSanger averaged protein matrix, the mean z score (z per protein
across lines) of the MitoCarta3.0 complex I subunits it measures (at least 10), centred within lineage (lineages with
at least 5 lines; others pooled). Lines with CRISPR data whose centred score is in the lowest 15% are complex I-low.
Gene effects (Chronos) are ranked across lines and the ranks centred within lineage; complex I-low lines are compared
with the rest by one-sided Mann-Whitney tests.
- Positive control: complex I genes (mean gene effect) should be less essential in complex I-low lines.
- Calibrator: GOT1, a published sensitiser to respiratory-chain block, should be more essential.
- Base rate: the fraction of all genes with one-sided p < 0.05 in the more-essential direction.

Output: results/depmap.json, results/depmap_pgp.tsv (PGP, GOT1 and PFKP gene effects per line with the complex I call).
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from common import DEPMAP, GENES, HGNC, PROCAN, RES, dump, mitopathways

LOW_Q, MIN_PROT, MIN_LIN = 0.15, 10, 5

model = pd.read_csv(DEPMAP / "Model.csv", usecols=["ModelID", "SangerModelID", "OncotreeLineage"])
sid2mid = dict(zip(model.SangerModelID.dropna(), model.ModelID[model.SangerModelID.notna()]))
lin = model.set_index("ModelID").OncotreeLineage

# ProCan matrix: rows "SIDM...;name", columns "UniProt;ENTRY_HUMAN"; map to DepMap ModelID and HGNC symbol
pc = pd.read_csv(PROCAN, sep="\t", index_col=0)
pc.index = [sid2mid.get(str(i).split(";")[0]) for i in pc.index]
pc = pc[pd.notna(pc.index)]
pc = pc[~pd.Index(pc.index).duplicated()]
hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "uniprot_ids"])
u2s = {}
for s, u in zip(hg.symbol, hg.uniprot_ids.fillna("")):
    for uu in u.split("|"):
        if uu:
            u2s[uu] = s
pc.columns = [u2s.get(c.split(";")[0], c) for c in pc.columns]
pc = pc.loc[:, ~pd.Index(pc.columns).duplicated()]
CIsym = mitopathways()["CI_subunits"]
CIp = [s for s in CIsym if s in pc.columns]
z = (pc[CIp] - pc[CIp].mean()) / pc[CIp].std()
sc = z.mean(axis=1)[z.notna().sum(axis=1) >= MIN_PROT]


def lingroups(ix):
    lab = lin.reindex(ix).fillna("NA")
    vc = lab.value_counts()
    return lab.where(lab.map(vc) >= MIN_LIN, "other")


sc = sc - sc.groupby(lingroups(sc.index)).transform("mean")

ge = pd.read_csv(DEPMAP / "CRISPRGeneEffect.csv", index_col=0)
sym = {c: c.split(" (")[0] for c in ge.columns}
col = {g: f"{g} ({e})" for g, e in GENES.items()}
for g, c in col.items():
    if c not in ge.columns:
        raise RuntimeError(f"{c} not in CRISPRGeneEffect")
common = sc.index.intersection(ge.index).sort_values()
sc = sc.loc[common]
low = sc <= sc.quantile(LOW_Q)


def rres(v):
    v = v.dropna()
    r = v.rank()
    return r - r.groupby(lingroups(v.index)).transform("mean")


out = {"n_lines": int(len(common)), "n_low": int(low.sum()), "n_ci_proteins": len(CIp), "low_quantile": LOW_Q}
CIg = [c for c in ge.columns if sym[c] in set(CIsym)]
out["n_ci_genes_crispr"] = len(CIg)
v = rres(ge.loc[common, CIg].mean(axis=1))
out["control_ci_less_essential_p"] = float(mannwhitneyu(v[low.reindex(v.index)], v[~low.reindex(v.index)],
                                                        alternative="greater").pvalue)
for g in ("PGP", "GOT1", "PFKP", "PC"):
    v = rres(ge.loc[common, col[g]])
    lw = low.reindex(v.index)
    raw = ge.loc[common, col[g]]
    out[g] = {"p_more_essential_in_low": float(mannwhitneyu(v[lw], v[~lw], alternative="less").pvalue),
              "p_less_essential_in_low": float(mannwhitneyu(v[lw], v[~lw], alternative="greater").pvalue),
              "raw_mean_low": float(raw[low].mean()), "raw_mean_rest": float(raw[~low].mean()),
              "raw_median_low": float(raw[low].median()), "raw_median_rest": float(raw[~low].median())}
# base rate over all genes (ranks across lines, centred within lineage; NaN omitted)
R = ge.loc[common]
Rr = R.rank()
Rr = Rr - Rr.groupby(lingroups(R.index)).transform("mean")
L = low.reindex(Rr.index).values
p_lo = mannwhitneyu(Rr.values[L], Rr.values[~L], alternative="less", axis=0, nan_policy="omit").pvalue
out["baserate_p_more_essential_lt_0.05"] = float(np.nanmean(p_lo < 0.05))
out["n_genes_baserate"] = int(np.isfinite(p_lo).sum())
pgp_p = out["PGP"]["p_more_essential_in_low"]
out["PGP"]["rank_among_genes"] = int((p_lo < pgp_p).sum() + 1)
dump(out, "depmap.json")
pd.DataFrame({"ModelID": common, "lineage": lin.reindex(common).values, "ci_score_centred": sc.values,
              "ci_low": low.values, "PGP_gene_effect": ge.loc[common, col["PGP"]].values,
              "GOT1_gene_effect": ge.loc[common, col["GOT1"]].values,
              "PFKP_gene_effect": ge.loc[common, col["PFKP"]].values}).to_csv(
    RES / "depmap_pgp.tsv", sep="\t", index=False, float_format="%.5g")
print({k: v for k, v in out.items()})
print("done")
