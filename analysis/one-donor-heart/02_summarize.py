#!/usr/bin/env python3
"""Summarise the per-cell extracts into the small results tables behind numbers.json and the figures.

Reads DATA/one-donor-heart/extract/ (01_extract.py) and the GTEx v8 gene median TPM file; writes analysis/one-donor-
heart/results/*.tsv. A cell is positive for a gene with at least one raw count. CP10K is a cell's count divided by
its total count, times 10,000; group values are means over cells. Intervals are Clopper-Pearson 95%.

    python 02_summarize.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
EX = DATA / "one-donor-heart" / "extract"
GTEX = DATA / "one-donor-heart" / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
RES = HERE / "results"
CM_PAT = r"cardiac muscle|cardiomyocyte|cardiac myocyte"
TARGETS = ["CLDN6", "AFP", "SALL4", "DLL3", "GPC2"]
CTA = ["MAGEA1", "MAGEA4", "MAGEC2", "CTAG1B", "CT83", "PRAME"]
MIN_CM = 50            # donors (or stages) need at least this many cardiomyocytes
# Transcripts of secreted liver proteins among the 50 source genes of the ambient test (an exploratory, hand-chosen
# grouping; see README).
HEP = ["FGG", "RBP4", "AHSG", "APOA2", "FGB", "SERPINA1", "AFP", "AMBP", "TTR", "APOC3", "SPINK1", "SERPINA5",
       "APOA1", "DLK1", "VTN"]
sys.path.insert(0, str(HERE))
from importlib import import_module  # noqa: E402
adult = import_module("01_extract").adult


def cp(k, n, a=0.05):
    lo = beta.ppf(a / 2, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


def load(key):
    d = pd.read_parquet(EX / f"{key}_cells.parquet")
    d["is_cm"] = d.cell_type.str.contains(CM_PAT, case=False, regex=True)
    d["primary"] = d.is_primary_data.str.lower().isin(["true", "1"])
    d["tenx"] = d.assay.str.startswith("10x")
    return d


def cp10k(d, g):
    return float((d[g] / d.total * 1e4).mean())


def summarise(d, by):
    """Per group: n, CLDN6+ with interval, target fractions, TNNI1/TNNI3 CP10K ratio."""
    rows = []
    for key, x in d.groupby(by, sort=True):
        key = key if isinstance(key, tuple) else (key,)
        k, n = int((x.CLDN6 > 0).sum()), len(x)
        lo, hi = cp(k, n)
        r = dict(zip(by, key), n_cm=n, cldn6_pos=k, cldn6_frac=k / n, ci_lo=lo, ci_hi=hi)
        for g in TARGETS[1:]:
            r[f"{g}_frac"] = float((x[g] > 0).mean())
        r["TNNI1_cp10k"], r["TNNI3_cp10k"] = cp10k(x, "TNNI1"), cp10k(x, "TNNI3")
        r["TNNI1_over_TNNI3"] = r["TNNI1_cp10k"] / r["TNNI3_cp10k"] if r["TNNI3_cp10k"] > 0 else np.nan
        r["median_total"] = float(x.total.median())
        rows.append(r)
    return pd.DataFrame(rows)


def write(df, name):
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


RES.mkdir(exist_ok=True)

# ------------------------------------------------------------------ current Tabula Sapiens heart release
T = load("ts_current")
cm = T[T.is_cm].copy()
cm["assay_group"] = np.where(cm.tenx, "10x", "Smart-seq2")
write(summarise(cm, ["donor_id", "assay_group"]), "ts_current_cm_by_donor_assay.tsv")
write(summarise(cm, ["donor_id"]), "ts_current_cm_by_donor.tsv")
cells = T.groupby(["donor_id", "tissue"]).agg(n_cells=("total", "size"), n_cm=("is_cm", "sum"),
                                              cldn6_pos_cells=("CLDN6", lambda v: int((v > 0).sum()))).reset_index()
write(cells, "ts_current_cells_by_donor_tissue.tsv")
write(T.groupby(["donor_id", "cell_type"]).size().rename("n_cells").reset_index(), "ts_current_celltypes.tsv")
t12 = cm[(cm.donor_id == "TSP12") & cm.tenx]
mk = {g: float((t12[g] > 0).mean()) for g in ["TNNI1", "TNNI3", "TNNT2", "MYL7", "NPPA", "MYH1", "MYOD1", "LIN28A",
                                               "LIN28B", "XIST", "DDX3Y", "KRT18", "KRT19", "MDK"] + TARGETS}
mk.update({f"{g}_npos": int((t12[g] > 0).sum()) for g in CTA + ["MYH1", "MYOD1"]})
mk["n_cm10x"] = len(t12)
mk["cldn6_counts_median_pos"] = float(t12.loc[t12.CLDN6 > 0, "CLDN6"].median())
write(pd.DataFrame([mk]), "ts_current_tsp12_cm10x_markers.tsv")

# ------------------------------------------------------------------ four adult heart reference datasets
REF = {"lit": "Litvinukova 2020", "kan": "Kanemaru 2023", "reich": "Reichart 2022", "eras": "Eraslan 2022"}
ref_rows, pooled_rows = [], []
for key, name in REF.items():
    d = load(key)
    d["adult"] = d.development_stage.map(adult).astype(bool)
    keep = d.is_cm & d.primary & d.adult & (d.disease == "normal")
    if key == "eras":
        keep &= d.tissue.str.contains("heart|ventric|atri|cardiac", case=False)
    x = d[keep]
    s = summarise(x, ["donor_id"])
    s.insert(0, "dataset", name)
    ref_rows.append(s)
    k, n = int((x.CLDN6 > 0).sum()), len(x)
    pooled_rows.append(dict(dataset=name, n_cm=n, cldn6_pos=k, cldn6_frac=k / n, n_donors=x.donor_id.nunique(),
                            n_donors_ge50=int((s.n_cm >= MIN_CM).sum()),
                            suspension="|".join(sorted(x.suspension_type.unique()))))
    if key == "kan":
        wc = d[d.is_cm & (d.suspension_type == "cell")]
        wcp = wc[wc.primary]
        write(pd.DataFrame([dict(n_wholecell_cm=len(wc), cldn6_pos=int((wc.CLDN6 > 0).sum()),
                                 n_wholecell_cm_primary=len(wcp), cldn6_pos_primary=int((wcp.CLDN6 > 0).sum()),
                                 n_donors_primary=wcp.donor_id.nunique())]), "kanemaru_wholecell.tsv")
    if key == "reich":
        r = d[d.is_cm & d.primary]   # donors of every age (the adult flag excludes infant, child, and adolescent stages)
        rs = summarise(r, ["disease", "donor_id"])
        rs["adult"] = rs.donor_id.map(r.groupby("donor_id").adult.all()).astype(bool)
        write(rs[rs.n_cm >= MIN_CM], "reichart_troponin_by_disease_donor.tsv")
R = pd.concat(ref_rows, ignore_index=True)
# Litvinukova 2020 and Kanemaru 2023 are two releases of the Heart Cell Atlas and share donors (same donor IDs); other
# datasets' donor IDs are only unique within the dataset. `person` identifies a donor across datasets so that each
# donor counts once.
HCA = ["Litvinukova 2020", "Kanemaru 2023"]
R["person"] = np.where(R.dataset.isin(HCA), "Heart Cell Atlas " + R.donor_id.astype(str),
                       R.dataset + " " + R.donor_id.astype(str))
write(R, "reference_cm_by_donor.tsv")
write(pd.DataFrame(pooled_rows), "reference_cm_pooled.tsv")

# ------------------------------------------------------------------ fetal positive control (whole cells)
F = load("integ")
f = F[F.is_cm & (F.suspension_type == "cell") & F.development_stage.str.contains("post-fertilization")]
fs = summarise(f, ["development_stage"])
fs["week"] = fs.development_stage.str.extract(r"^(\d+)").astype(int)
write(fs[fs.n_cm >= MIN_CM].sort_values("week"), "fetal_cm_by_stage.tsv")

# ------------------------------------------------------------------ Tabula Sapiens release 1, donor TSP12
V = load("ts_v1")
V["library"] = V["_index"].str.extract(r"(TSP12_Heart_[A-Za-z]+_(?:10X_\d+_\d+|SS2_B\d+_B\d+))", expand=False)
V["is_fe"] = V.free_annotation == "Hepatocyte"
v1 = dict(n_cells=len(V), tissues="|".join(sorted(V.tissue.unique())), n_fe=int(V.is_fe.sum()),
          n_cm=int(V.is_cm.sum()), cldn6_pos_cm=int((V[V.is_cm].CLDN6 > 0).sum()))
c10 = V[V.is_cm & V.tenx]
v1["n_cm10x"] = len(c10)
for g in TARGETS:
    v1[f"{g}_frac_cm10x"] = float((c10[g] > 0).mean())
ss2 = V[~V.tenx]
ss2_cm, ss2_other = ss2[ss2.is_cm], ss2[~ss2.is_cm & ~ss2.is_fe]
v1.update(ss2_n=len(ss2), ss2_cm_n=len(ss2_cm), ss2_cm_cldn6=int((ss2_cm.CLDN6 > 0).sum()),
          ss2_other_n=len(ss2_other), ss2_other_cldn6=int((ss2_other.CLDN6 > 0).sum()),
          ss2_other_afp=int((ss2_other.AFP > 0).sum()), ss2_fe_n=int(ss2.is_fe.sum()),
          ss2_fe_cldn6=int((ss2[ss2.is_fe].CLDN6 > 0).sum()))
for lib, x in c10.groupby("library"):
    tag = "atria" if "Atria" in lib else "ventricle"
    v1[f"cm10x_{tag}_n"] = len(x)
    v1[f"cm10x_{tag}_cldn6_frac"] = float((x.CLDN6 > 0).mean())
write(pd.DataFrame([v1]), "ts_v1_tsp12_summary.tsv")

# ambient test: genes rare in adult reference cardiomyocytes, ranked by level in the hepatocyte-like cells
G = pd.read_parquet(EX / "ts_v1_genewide.parquet")
for key in ("lit", "kan"):
    g = pd.read_parquet(EX / f"{key}_genewide.parquet")[["ensembl", "frac_adult_normal_cm"]]
    G = G.merge(g.rename(columns={"frac_adult_normal_cm": f"frac_{key}_cm"}), on="ensembl", how="left")
elig = G[(G.frac_lit_cm < 0.02) & (G.frac_kan_cm < 0.02) & (G.cp10k_fe10x > 0)]
elig = elig.sort_values(["cp10k_fe10x", "ensembl"], ascending=[False, True])
src = elig.head(50).copy()
src["r_cm"] = src.cp10k_cm10x / src.cp10k_fe10x
src["r_endo"] = src.cp10k_endo10x / src.cp10k_fe10x
src["class"] = np.where(src.symbol == "CLDN6", "CLDN6", np.where(src.symbol.isin(HEP), "hepatic", "other"))
write(src[["symbol", "ensembl", "class", "cp10k_fe10x", "cp10k_cm10x", "cp10k_endo10x", "frac_fe10x", "frac_cm10x",
           "frac_lit_cm", "frac_kan_cm", "r_cm", "r_endo"]], "ambient_source_genes.tsv")
s = src[src.symbol != "CLDN6"]
rho = spearmanr(np.log1p(s.cp10k_fe10x), np.log1p(s.cp10k_cm10x)).correlation
cl = G[G.symbol == "CLDN6"].iloc[0]
hep = src[src["class"] == "hepatic"]
amb = dict(n_source=len(src), n_hepatic=len(hep), missing_hepatic="|".join(sorted(set(HEP) - set(hep.symbol))),
           cldn6_in_source=bool((src.symbol == "CLDN6").any()),
           n_fe10x=int(G.n_fe10x.iloc[0]), n_cm10x=int(G.n_cm10x.iloc[0]), n_endo10x=int(G.n_endo10x.iloc[0]),
           rho_source_cm=rho, hep_r_cm_min=hep.r_cm.min(), hep_r_cm_max=hep.r_cm.max(),
           hep_r_endo_min=hep.r_endo.min(), hep_r_endo_max=hep.r_endo.max(),
           cldn6_r_cm=cl.cp10k_cm10x / cl.cp10k_fe10x, cldn6_r_endo=cl.cp10k_endo10x / cl.cp10k_fe10x)
amb["cldn6_over_hep_max"] = amb["cldn6_r_cm"] / amb["hep_r_cm_max"]
write(pd.DataFrame([amb]), "ambient_summary.tsv")

# ------------------------------------------------------------------ GTEx v8 bulk heart, with matched calibration genes
gt = pd.read_csv(GTEX, sep="\t", skiprows=2)
gt["ensembl"] = gt.Name.str.replace(r"\.\d+$", "", regex=True)
gt = gt.drop_duplicates("ensembl", keep=False).set_index("ensembl")
LV, AA = "Heart - Left Ventricle", "Heart - Atrial Appendage"


def calibrate(path, grp):
    """Target and its 10 calibration genes: nearest detection fraction in the group, mean CP10K within 0.5-2x the
    target's, a gene symbol (not an Ensembl ID or clone name) that is unique and present in GTEx."""
    W = pd.read_parquet(path).rename(columns={f"frac_{grp}": "frac", f"cp10k_{grp}": "cp10k"})
    W = W[W.ensembl.isin(gt.index) & W.symbol.str.match(r"^[A-Z][A-Z0-9-]+$")
          & ~W.symbol.str.match(r"^ENS[A-Z]*G\d+$") & ~W.symbol.duplicated(keep=False)]   # symbols, not Ensembl IDs
    rows = []
    for t in TARGETS:
        x = W[W.symbol == t].iloc[0]
        c = W[(W.symbol != t) & (W.cp10k >= 0.5 * x.cp10k) & (W.cp10k <= 2 * x.cp10k)].copy()
        c["d"] = (c.frac - x.frac).abs()
        c = c.sort_values(["d", "ensembl"]).head(10)
        rows.append(dict(target=t, role="target", symbol=t, ensembl=x.ensembl, frac=x.frac, cp10k=x.cp10k,
                         tpm_lv=gt.loc[x.ensembl, LV], tpm_aa=gt.loc[x.ensembl, AA]))
        for _, y in c.iterrows():
            rows.append(dict(target=t, role="calibration", symbol=y.symbol, ensembl=y.ensembl, frac=y.frac,
                             cp10k=y.cp10k, tpm_lv=gt.loc[y.ensembl, LV], tpm_aa=gt.loc[y.ensembl, AA]))
    return pd.DataFrame(rows)


# main: release 1 TSP12 10x cardiomyocytes; sensitivity: the
# same donor's 10x cardiomyocytes in the current release
C = calibrate(EX / "ts_v1_genewide.parquet", "cm10x")
write(C, "gtex_calibration.tsv")
C2 = calibrate(EX / "ts_current_genewide.parquet", "tsp12_cm10x")
write(C2, "gtex_calibration_current.tsv")
tgt_rows = []

# ------------------------------------------------------------------ the five targets side by side
ts_cur = cm[(cm.donor_id == "TSP12") & cm.tenx]
Rg = R[R.n_cm >= MIN_CM]
for t in TARGETS:
    col = "cldn6_frac" if t == "CLDN6" else f"{t}_frac"
    cc = C[(C.target == t) & (C.role == "calibration")]
    tg = C[(C.target == t) & (C.role == "target")].iloc[0]
    tgt_rows.append(dict(target=t, tsp12_cm10x_frac_current=float((ts_cur[t] > 0).mean()),
                         tsp12_cm10x_frac_v1=v1[f"{t}_frac_cm10x"], ref_max_donor_frac=Rg[col].max(),
                         ref_max_donor=Rg.loc[Rg[col].idxmax(), "donor_id"], ref_n_donors=Rg.person.nunique(),
                         ref_n_profiles=len(Rg),
                         gtex_lv=tg.tpm_lv, gtex_aa=tg.tpm_aa,
                         n_calib_ge1tpm=int((cc[["tpm_lv", "tpm_aa"]].max(axis=1) >= 1).sum()),
                         calib_min_tpm=cc[["tpm_lv", "tpm_aa"]].max(axis=1).min(),
                         calib_max_tpm=cc[["tpm_lv", "tpm_aa"]].max(axis=1).max(),
                         n_calib_ge1tpm_current=int((C2[(C2.target == t) & (C2.role == "calibration")][
                             ["tpm_lv", "tpm_aa"]].max(axis=1) >= 1).sum())))
write(pd.DataFrame(tgt_rows), "targets.tsv")
print("02_summarize.py: wrote", sorted(p.name for p in RES.glob("*.tsv")))
