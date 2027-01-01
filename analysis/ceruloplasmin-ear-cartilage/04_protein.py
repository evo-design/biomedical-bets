"""Step 04. CP protein in ear-punch wound tissue of Acomys and Mus (McCabe et al. 2025, Table S2, sample totals).

Change = mean log2 intensity at week w minus mean log2 intensity in uninjured ear, per species; interaction = Acomys
change minus Mus change. Normalizations: raw; per-sample median of all detected proteins; per-sample median of nine
plasma proteins (ALB, APOA1, ITIH1, AHSG, C3, PLG, FGA, FGB, FGG); and the same without ALB, because the table's ALB
row is bovine serum albumin (ALBU_BOVIN) and cannot report mouse plasma.
Leave-one-animal-out ranges drop each sample of the four groups in turn. Plasma proteins themselves are scored on the
median-of-all normalization as a blood-leakage check.

Writes results/protein_cp_by_week.tsv, results/protein_cp_samples.tsv, results/protein_plasma_w2.tsv,
results/protein_summary.tsv.
"""
import numpy as np
import pandas as pd

from common import DL, RES

df = pd.read_excel(DL / "mccabe_tableS2.xlsx", sheet_name="Table S2 - Sample Totals")
cols = [c for c in df.columns if str(c).endswith("_Total Intensity")]
meta = pd.DataFrame({"c": cols})
meta["sp"] = meta.c.str.extract(r"^(Aco|Mus)_")[0]
meta["tp"] = meta.c.str.extract(r"^(?:Aco|Mus)_(Uninj|W\d)_")[0]
assert meta.sp.notna().all() and meta.tp.notna().all()
G = df["Gene"].astype(str).str.upper()


def row(g):
    h = df[G == g]
    assert len(h) == 1, (g, len(h))
    return h


PLASMA = ["ALB", "APOA1", "ITIH1", "AHSG", "C3", "PLG", "FGA", "FGB", "FGG"]
cp_row = row("CP")
x = cp_row[cols].iloc[0].astype(float)
assert (x > 0).all()
P = pd.DataFrame({g: row(g)[cols].iloc[0].astype(float) for g in PLASMA})
alb_entry = row("ALB")["Entry Name - Mus DB"].iloc[0]
full = df[cols].astype(float)
med_all = np.log2(full.replace(0, np.nan)).median()
norms = {"raw": pd.Series(0.0, index=cols), "median_all": med_all, "plasma9": np.log2(P).median(axis=1),
         "plasma8_no_alb": np.log2(P.drop(columns="ALB")).median(axis=1)}


def groups(w):
    return {(sp, tp): meta[(meta.sp == sp) & (meta.tp == tp)].c.tolist() for sp in ("Aco", "Mus") for tp in ("Uninj", w)}


def interaction(y, w, drop=None):
    g = groups(w)
    mean = {k: y[[c for c in v if c != drop]].mean() for k, v in g.items()}
    aco = mean[("Aco", w)] - mean[("Aco", "Uninj")]
    mus = mean[("Mus", w)] - mean[("Mus", "Uninj")]
    return aco - mus, aco, mus


ly = np.log2(x)
rows = []
for name, nv in norms.items():
    y = ly - nv
    for w in ["W1", "W2", "W3", "W4"]:
        it, aco, mus = interaction(y, w)
        allc = sum(groups(w).values(), [])
        loo = [interaction(y, w, d)[0] for d in allc]
        n = {k: len(v) for k, v in groups(w).items()}
        rows.append(dict(norm=name, week=w, n_aco_uninj=n[("Aco", "Uninj")], n_aco_w=n[("Aco", w)],
                         n_mus_uninj=n[("Mus", "Uninj")], n_mus_w=n[("Mus", w)], aco_change=aco, mus_change=mus,
                         interaction=it, loo_min=min(loo), loo_max=max(loo)))
pd.DataFrame(rows).to_csv(RES / "protein_cp_by_week.tsv", sep="\t", index=False, float_format="%.10g")

# per-sample values (plasma-normalized log2 CP relative to the species' uninjured mean) for plotting
y = ly - norms["plasma9"]
s = meta.copy()
s["log2_cp_plasma9"] = y.values
s["log2_cp_raw"] = ly.values
s["rel_uninj_plasma9"] = s.groupby("sp")["log2_cp_plasma9"].transform(
    lambda v: v - v[s.loc[v.index, "tp"] == "Uninj"].mean())
s["intensity"] = x.values
s.rename(columns={"c": "sample", "sp": "species", "tp": "time"}).to_csv(
    RES / "protein_cp_samples.tsv", sep="\t", index=False, float_format="%.10g")

# plasma proteins as leakage controls (median-of-all normalization) and CP against each single plasma reference
prow = []
for g in PLASMA + ["HPX"]:
    v = np.log2(row(g)[cols].iloc[0].astype(float).replace(0, np.nan))
    it, aco, mus = interaction(v - med_all, "W2")
    single = interaction(ly - np.log2(row(g)[cols].iloc[0].astype(float)), "W2")[0] if g in PLASMA else np.nan
    prow.append(dict(protein=g, entry_mus_db=row(g)["Entry Name - Mus DB"].iloc[0], w2_interaction_median_all=it,
                     aco_change=aco, mus_change=mus, cp_w2_interaction_single_ref=single))
prow.append(dict(protein="CP", entry_mus_db=cp_row["Entry Name - Mus DB"].iloc[0],
                 w2_interaction_median_all=interaction(ly - med_all, "W2")[0],
                 aco_change=interaction(ly - med_all, "W2")[1], mus_change=interaction(ly - med_all, "W2")[2],
                 cp_w2_interaction_single_ref=np.nan))
pd.DataFrame(prow).to_csv(RES / "protein_plasma_w2.tsv", sep="\t", index=False, float_format="%.10g")

# baseline abundance and rank of the week-2 CP interaction among proteins detected in every sample
ok = (full > 0).all(axis=1)
L = np.log2(full[ok])
Lp = L.sub(norms["plasma9"], axis=1)


def inter_all(Y):
    g = groups("W2")
    a = Y[g[("Aco", "W2")]].mean(axis=1) - Y[g[("Aco", "Uninj")]].mean(axis=1)
    m = Y[g[("Mus", "W2")]].mean(axis=1) - Y[g[("Mus", "Uninj")]].mean(axis=1)
    return a - m


summ = dict(cp_entry_acomys=cp_row["Entry Name - Acomys DB"].iloc[0], cp_entry_mus=cp_row["Entry Name - Mus DB"].iloc[0],
            alb_entry=alb_entry, n_samples=len(cols), n_proteins_all_samples=int(ok.sum()),
            cp_w2_rank_raw=int(inter_all(L).rank(ascending=False)[cp_row.index[0]]),
            cp_w2_rank_plasma9=int(inter_all(Lp).rank(ascending=False)[cp_row.index[0]]))
for sp in ("Aco", "Mus"):
    for tp in ("Uninj", "W2"):
        summ[f"cp_median_intensity_{sp}_{tp}"] = float(x[meta[(meta.sp == sp) & (meta.tp == tp)].c].median())
pd.Series(summ).to_csv(RES / "protein_summary.tsv", sep="\t", header=["value"])
print(pd.DataFrame(rows).round(3).to_string())
print(pd.DataFrame(prow).round(3).to_string())
print(summ)
