"""NTRK2 alpha/beta/delta ordering in human and mouse islets, the background rate of such reversals among 1:1
orthologs, the sorted-cell checks, and every number shown on the page.

    python 02_numbers.py

Inputs: DATA/ntrk2-islet-reversal/pb/ (01_pseudobulk.py), DATA/ntrk2-islet-reversal/census/ (00_census_pull.py), and
the sorted-cell and MGI files in DATA/ntrk2-islet-reversal/dl/. Writes numbers.json and results/*.tsv(.gz).

Definitions
  pooled CPM        summed NTRK2 counts of all cells of a type / summed counts of all genes of those cells x 1e6
  detected          fraction of cells of the type with at least one NTRK2 count
  donor comparison  donors (Baron: samples) with at least 30 alpha and 30 beta cells; alpha > beta by donor CPM
  donors            human donors without diabetes: Baron samples marked "type 2 diabetes mellitus: Yes" in the GEO
                    series matrix are left out, HPAP keeps its "Control" donors (no diabetes or islet autoantibodies),
                    and Census datasets keep disease "normal"
  log2 ratio        log2((alpha CPM + 1) / (beta CPM + 1)), pooled
  reversal score    for a 1:1 ortholog, min(human log2 ratio, -mouse log2 ratio) over the datasets compared
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
D = DATA / "ntrk2-islet-reversal"
GZ = {"method": "gzip", "mtime": 0}
CT = {"pancreatic A cell": "alpha", "type B pancreatic cell": "beta", "pancreatic D cell": "delta"}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


# ---------------------------------------------------------------- MGI 1:1 orthologs
h = pd.read_csv(D / "dl" / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t")
h = h[h["NCBI Taxon ID"].isin([9606, 10090])]
c = h.groupby(["DB Class Key", "NCBI Taxon ID"]).size().unstack(fill_value=0)
ok = c[(c[9606] == 1) & (c[10090] == 1)].index
hh = h[h["DB Class Key"].isin(ok)]
orth = (hh[hh["NCBI Taxon ID"] == 9606].set_index("DB Class Key")["Symbol"].to_frame("human")
        .join(hh[hh["NCBI Taxon ID"] == 10090].set_index("DB Class Key")["Symbol"].rename("mouse")))
print("MGI 1:1 orthologs", len(orth))

# ---------------------------------------------------------------- load pseudobulks into one long table of groups
SETS = {}   # name -> (groups DataFrame with columns donor, ct, cells, umi; genes array; S; N; species)


def add(name, species, g, genes, S, N):
    g = g.reset_index(drop=True)
    keep = g.ct.isin(["alpha", "beta", "delta"]).values
    SETS[name] = (g[keep].reset_index(drop=True), np.asarray(genes).astype(str), S[keep], N[keep], species)


# Baron human donors with type 2 diabetes, from the GEO series matrix (GSE84133, GPL16791); they are left out.
mx = gzip.open(D / "dl" / "geo" / "GSE84133-GPL16791_series_matrix.txt.gz", "rt").read().splitlines()
supp = next(x for x in mx if x.startswith("!Sample_supplementary_file_1")).split("\t")[1:]
t2d = next(x for x in mx if x.startswith("!Sample_characteristics_ch1") and "type 2 diabetes" in x).split("\t")[1:]
if len(supp) != 4 or len(t2d) != 4:
    raise SystemExit("GSE84133 series matrix: expected four human samples")
BARON_T2D = sorted(re.search(r"_(human\d+)_umifm", f).group(1) for f, t in zip(supp, t2d)
                   if t.strip('"').split(": ")[1] == "Yes")
print("Baron human donors with type 2 diabetes (left out):", BARON_T2D)

for sp in ["human", "mouse"]:
    g = pd.read_csv(D / "pb" / f"baron_{sp}_groups.tsv", sep="\t")
    genes = pd.read_csv(D / "pb" / f"baron_{sp}_genes.tsv", sep="\t", header=None)[0].values
    z = np.load(D / "pb" / f"baron_{sp}_pb.npz")
    g = g.rename(columns={"sample": "donor"}).assign(ct=g.cell_type)
    m = ~g.donor.isin(BARON_T2D).values
    add(f"baron_{sp}", sp, g[m], genes, z["S"].astype(float)[m], z["N"][m])

g = pd.read_csv(D / "pb" / "hpap_groups.tsv", sep="\t")
genes = pd.read_csv(D / "pb" / "hpap_genes.tsv", sep="\t", header=None)[0].values
z = np.load(D / "pb" / "hpap_pb.npz")
g["ct"] = g.cell_type.map(CT)
m = (g.status == "Control").values
add("hpap_control", "human", g[m], genes, z["S"][m], z["N"][m])

CENSUS = {
    "homo_sapiens": {"tritschler_human": "3294d050-6eeb-4a00-b24c-71aacc9b777f",
                     "muraro_human": "b07e5164-baf6-43d2-bdba-5a249d0da879",
                     "atlas48_nd_human": "e51bae9a-c747-4b64-904a-4da7cda218ab",
                     "hca_pancreas_human": "31f657dc-1875-4c4b-a5ca-ce63b3ef3a82",
                     "hpap_census_normal": "37b21763-7f0f-41ae-9001-60bad6e2841d"},
    "mus_musculus": {"tms_droplet_mouse": "48b37086-25f7-4ecd-be66-f5bb378e3aea",
                     "tms_facs_mouse": "98e5ea9f-16d6-47ec-a529-686e76515e39",
                     "cortada_mouse": "7b6bab5a-f9c4-4a56-9ed4-3b9079b14867",
                     "hrovatin_mouse": "49e4ffcc-5444-406d-bdee-577127404ba8"}}
for org, sets in CENSUS.items():
    g = pd.read_csv(D / "census" / f"{org}_groups.tsv", sep="\t")
    var = pd.read_csv(D / "census" / f"{org}_genes.tsv", sep="\t")
    z = np.load(D / "census" / f"{org}_pb.npz")
    S, N = z["S"], z["N"]
    if not (g.g.values == np.arange(len(g))).all():
        raise SystemExit(f"{org}: group rows out of order")
    g["ct"] = g.cell_type.map(CT)
    g["umi"] = S.sum(1)
    g = g.rename(columns={"donor_id": "donor"})
    # Hrovatin atlas: the three Fltp subpopulations sorted from one P16 islet preparation (GSE161966) count as one sample
    g.loc[g.donor.str.contains("__Fltp_P16__"), "donor"] = "mouse_pancreatic_islet_atlas_Hrovatin__Fltp_P16"
    print(org, "disease values", sorted(g.disease.unique()))
    for nm, ds in sets.items():
        m = ((g.dataset_id == ds) & (g.disease == "normal")).values
        if nm == "hrovatin_mouse":
            # leave out autoimmune-prone NOD mice, as the human sets leave out autoantibody-positive donors, and embryos
            m = m & ~g.donor.str.contains("__NOD|__embryo__").values
        if m.sum() == 0:
            raise SystemExit(f"{nm}: no normal groups")
        add(nm, "human" if org == "homo_sapiens" else "mouse", g[m], var.feature_name.values, S[m], N[m])

LABEL = {"baron_human": "Baron 2016", "hpap_control": "HPAP, controls", "tritschler_human": "Tritschler 2022",
         "muraro_human": "Muraro 2016", "atlas48_nd_human": "48-donor atlas, no diabetes",
         "hca_pancreas_human": "HCA pancreas (harmonized)", "hpap_census_normal": "HPAP, Census normal",
         "baron_mouse": "Baron 2016", "tms_droplet_mouse": "Tabula Muris Senis, droplet",
         "tms_facs_mouse": "Tabula Muris Senis, Smart-seq2", "cortada_mouse": "Cortada 2024",
         "hrovatin_mouse": "Hrovatin 2023 atlas"}


def gene_of(species):
    return "NTRK2" if species == "human" else "Ntrk2"


def pooled_table(name):
    g, genes, S, N, sp = SETS[name]
    out = {}
    for ct in ["alpha", "beta", "delta"]:
        idx = np.where(g.ct.values == ct)[0]
        out[ct] = pd.Series(S[idx].sum(0) / g.umi.values[idx].sum() * 1e6, index=genes)
    df = pd.DataFrame(out)
    return df[~df.index.duplicated()]


CPM = {nm: pooled_table(nm) for nm in SETS}

# ---------------------------------------------------------------- NTRK2 per dataset and per donor
rows, drows = [], []
det_exact = {}   # unrounded detection fractions, for the percentages quoted on the page
for nm, (g, genes, S, N, sp) in SETS.items():
    j = list(genes).index(gene_of(sp))
    r = dict(dataset=nm, label=LABEL[nm], species=sp)
    cpm = {}
    for ct in ["alpha", "beta", "delta"]:
        idx = np.where(g.ct.values == ct)[0]
        cells = int(g.cells.values[idx].sum())
        r[f"{ct}_cells"] = cells
        r[f"{ct}_counts"] = int(round(S[idx, j].sum()))
        cpm[ct] = S[idx, j].sum() / g.umi.values[idx].sum() * 1e6
        r[f"{ct}_cpm"] = round(cpm[ct], 2)
        r[f"{ct}_detected"] = round(N[idx, j].sum() / cells, 4)
        det_exact[(nm, ct)] = N[idx, j].sum() / cells
    r["log2_alpha_beta"] = round(np.log2((cpm["alpha"] + 1) / (cpm["beta"] + 1)), 2)
    r["log2_delta_beta"] = round(np.log2((cpm["delta"] + 1) / (cpm["beta"] + 1)), 2)
    gd = g.assign(x=S[:, j]).groupby(["donor", "ct"])[["x", "umi", "cells"]].sum().unstack("ct")
    n_el = n_up = n_up_cell = 0
    for d in gd.index:
        row = dict(dataset=nm, species=sp, donor=d)
        for ct in ["alpha", "beta", "delta"]:
            cells = gd.loc[d, ("cells", ct)] if ("cells", ct) in gd.columns else np.nan
            row[f"{ct}_cells"] = 0 if pd.isna(cells) else int(cells)
            row[f"{ct}_cpm"] = (round(gd.loc[d, ("x", ct)] / gd.loc[d, ("umi", ct)] * 1e6, 2)
                                if row[f"{ct}_cells"] > 0 else np.nan)
            row[f"{ct}_per_cell"] = (gd.loc[d, ("x", ct)] / cells) if row[f"{ct}_cells"] > 0 else np.nan
        row["eligible"] = row["alpha_cells"] >= 30 and row["beta_cells"] >= 30
        if row["eligible"]:
            n_el += 1
            n_up += row["alpha_cpm"] > row["beta_cpm"]
            n_up_cell += row["alpha_per_cell"] > row["beta_per_cell"]
        drows.append(row)
    r.update(donors_eligible=n_el, donors_alpha_gt_beta=int(n_up), donors_alpha_gt_beta_per_cell=int(n_up_cell))
    rows.append(r)
nt = pd.DataFrame(rows)
dn = pd.DataFrame(drows)
nt.to_csv(R / "ntrk2_by_dataset.tsv", sep="\t", index=False)
dn.drop(columns=["alpha_per_cell", "beta_per_cell", "delta_per_cell"]).to_csv(R / "ntrk2_by_donor.tsv", sep="\t", index=False)
print(nt[["dataset", "alpha_cpm", "beta_cpm", "delta_cpm", "log2_alpha_beta", "donors_alpha_gt_beta",
          "donors_eligible", "alpha_detected", "beta_detected", "delta_detected"]].to_string(index=False))

# ---------------------------------------------------------------- background: Baron human vs Baron mouse
def lfc(nm, sym):
    df = CPM[nm].reindex(sym)
    return np.log2((df.alpha + 1) / (df.beta + 1)).values, np.maximum(df.alpha, df.beta).values


i_ntrk2 = int(np.where(orth.human.values == "NTRK2")[0][0])
hb, hx = lfc("baron_human", orth.human.values)
mb, mx = lfc("baron_mouse", orth.mouse.values)
v = (hx >= 5) & (mx >= 5) & ~np.isnan(hb) & ~np.isnan(mb)
bias = v & (np.abs(hb) >= 1) & (np.abs(mb) >= 1)
opp = bias & (np.sign(hb) != np.sign(mb))
s = np.minimum(hb, -mb)
s[~v] = np.nan
top_pct = (np.nan_to_num(s, nan=-99) >= s[i_ntrk2]).sum() / v.sum() * 100
baron_rank = int((np.nan_to_num(s, nan=-99) > s[i_ntrk2]).sum()) + 1
bo = pd.DataFrame({"human": orth.human.values, "mouse": orth.mouse.values, "human_log2_alpha_beta": hb,
                   "mouse_log2_alpha_beta": mb, "biased_both": bias, "opposite": opp, "score": s})[v]
bo.round(4).to_csv(R / "baron_orthologs.tsv.gz", sep="\t", index=False, compression=GZ)
print(f"Baron-only: valid {v.sum()}, biased {bias.sum()}, opposite {opp.sum()} ({opp.sum() / bias.sum():.3f}); "
      f"NTRK2 {hb[i_ntrk2]:.2f} / {mb[i_ntrk2]:.2f}, top {top_pct:.2f}%, rank {baron_rank}")

# ---------------------------------------------------------------- background: four human x four mouse datasets
HUM = ["baron_human", "tritschler_human", "muraro_human", "atlas48_nd_human"]
MOU = ["baron_mouse", "tms_droplet_mouse", "tms_facs_mouse", "cortada_mouse"]
H = np.array([lfc(n, orth.human.values)[0] for n in HUM])
Hx = np.array([lfc(n, orth.human.values)[1] for n in HUM])
M = np.array([lfc(n, orth.mouse.values)[0] for n in MOU])
Mx = np.array([lfc(n, orth.mouse.values)[1] for n in MOU])
multi = {}
for thr_cpm in [2.0, 5.0]:
    present = ~np.isnan(H).any(0) & ~np.isnan(M).any(0)
    valid = present & (np.nan_to_num(Hx, nan=0).min(0) >= thr_cpm) & (np.nan_to_num(Mx, nan=0).min(0) >= thr_cpm)
    ha, hbb = (H >= 1).all(0), (H <= -1).all(0)
    ma, mbb = (M >= 1).all(0), (M <= -1).all(0)
    both = valid & (ha | hbb) & (ma | mbb)
    rev1, rev2 = valid & ha & mbb, valid & hbb & ma
    score = np.minimum(H.min(0), (-M).min(0))
    score[~valid] = np.nan
    order = np.argsort(-np.nan_to_num(score, nan=-99), kind="stable")
    rank = int(np.where(order == i_ntrk2)[0][0]) + 1 if valid[i_ntrk2] else None
    multi[thr_cpm] = dict(valid=int(valid.sum()), biased_both=int(both.sum()),
                          concordant=int((valid & ((ha & ma) | (hbb & mbb))).sum()),
                          rev_human_alpha_mouse_beta=int(rev1.sum()), rev_human_beta_mouse_alpha=int(rev2.sum()),
                          reversed=int(rev1.sum() + rev2.sum()),
                          reversed_frac=round((rev1.sum() + rev2.sum()) / both.sum(), 3),
                          ntrk2_valid=bool(valid[i_ntrk2]), ntrk2_rank=rank,
                          ntrk2_score=round(float(score[i_ntrk2]), 2) if valid[i_ntrk2] else None)
    print("multi-dataset, CPM >=", thr_cpm, multi[thr_cpm])
    if thr_cpm == 2.0:
        top = pd.DataFrame({"rank": np.arange(1, 26), "human": orth.human.values[order[:25]],
                            "mouse": orth.mouse.values[order[:25]], "score": np.round(score[order[:25]], 2)})
        for k, n in enumerate(HUM):
            top[n] = np.round(H[k, order[:25]], 2)
        for k, n in enumerate(MOU):
            top[n] = np.round(M[k, order[:25]], 2)
        top.to_csv(R / "multi_reversal_top25.tsv", sep="\t", index=False)
        print(top.head(10).to_string(index=False))

# ---------------------------------------------------------------- sorted cells
x = pd.read_excel(D / "dl" / "geo" / "GSE67543_rna.seq.tpm.xlsx").set_index("GeneName")
aa = [c for c in x.columns if c.startswith("Adult Alpha")]
ab = [c for c in x.columns if c.startswith("Adult Beta")]
mm = pd.read_csv(D / "dl" / "geo" / "GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz", sep="\t",
                 index_col=0)
yfp = [c for c in mm.columns if "YFP" in c]
chy = [c for c in mm.columns if "Chy" in c]
# The YFP-positive samples are alpha or delta cells (two reporter lines); label each by its larger hormone RNA.
ma_ = [c for c in yfp if mm.loc["Gcg", c] > mm.loc["Sst", c]]
md_ = [c for c in yfp if mm.loc["Gcg", c] <= mm.loc["Sst", c]]
srows = ([dict(species="human", cell="alpha", sample=c, value=float(x.loc["NTRK2", c]), unit="TPM") for c in aa]
         + [dict(species="human", cell="beta", sample=c, value=float(x.loc["NTRK2", c]), unit="TPM") for c in ab]
         + [dict(species="mouse", cell="alpha", sample=c, value=float(mm.loc["Ntrk2", c]), unit="RPKM") for c in ma_]
         + [dict(species="mouse", cell="beta", sample=c, value=float(mm.loc["Ntrk2", c]), unit="RPKM") for c in chy]
         + [dict(species="mouse", cell="delta", sample=c, value=float(mm.loc["Ntrk2", c]), unit="RPKM") for c in md_])
so = pd.DataFrame(srows)
so.round(4).to_csv(R / "sorted_ntrk2.tsv", sep="\t", index=False)


def rng(sp, cell):
    v_ = so[(so.species == sp) & (so.cell == cell)].value
    return dict(n=len(v_), min=round(v_.min(), 2), max=round(v_.max(), 2), median=round(v_.median(), 2))


sorted_ = {f"{sp}_{cell}": rng(sp, cell) for sp, cell in
           [("human", "alpha"), ("human", "beta"), ("mouse", "alpha"), ("mouse", "beta"), ("mouse", "delta")]}
print("sorted", sorted_)

# ---------------------------------------------------------------- numbers.json
def ds(nm):
    r = nt.set_index("dataset").loc[nm]
    return {k: r[k] for k in ["alpha_cpm", "beta_cpm", "delta_cpm", "alpha_counts", "beta_counts", "delta_counts",
                              "alpha_cells", "beta_cells", "delta_cells", "alpha_detected", "beta_detected",
                              "delta_detected", "log2_alpha_beta", "log2_delta_beta", "donors_eligible",
                              "donors_alpha_gt_beta", "donors_alpha_gt_beta_per_cell"]}


baron_samples = dn[dn.dataset.isin(["baron_human", "baron_mouse"])][
    ["dataset", "donor", "alpha_cells", "beta_cells", "alpha_cpm", "beta_cpm", "delta_cpm"]]
hum_sets = ["baron_human", "hpap_control", "tritschler_human", "muraro_human", "atlas48_nd_human"]
mou_sets = ["baron_mouse", "tms_droplet_mouse", "tms_facs_mouse", "cortada_mouse", "hrovatin_mouse"]
det = nt.set_index("dataset")
numbers = dict(
    baron_human_t2d_excluded=len(BARON_T2D),
    datasets={nm: ds(nm) for nm in SETS},
    baron_samples={r["donor"]: {k: r[k] for k in ["alpha_cells", "beta_cells", "alpha_cpm", "beta_cpm", "delta_cpm"]}
                   for _, r in baron_samples.iterrows()},
    human_sets_alpha_gt_beta=int((det.loc[hum_sets].alpha_cpm > det.loc[hum_sets].beta_cpm).sum()),
    human_sets_delta_gt_beta=int((det.loc[hum_sets].delta_cpm > det.loc[hum_sets].beta_cpm).sum()),
    mouse_sets_beta_gt_alpha=int((det.loc[mou_sets].beta_cpm > det.loc[mou_sets].alpha_cpm).sum()),
    mouse_sets_beta_gt_delta=int((det.loc[mou_sets].beta_cpm > det.loc[mou_sets].delta_cpm).sum()),
    human_donors_total=int(det.loc[hum_sets].donors_eligible.sum()),
    human_donors_alpha_gt_beta=int(det.loc[hum_sets].donors_alpha_gt_beta.sum()),
    mouse_donors_total=int(det.loc[mou_sets].donors_eligible.sum()),
    mouse_donors_alpha_gt_beta=int(det.loc[mou_sets].donors_alpha_gt_beta.sum()),
    # the same donor comparison with NTRK2 counts per cell instead of per million counts, so that totals dominated by
    # hormone transcripts do not enter the comparison
    human_donors_alpha_gt_beta_per_cell=int(det.loc[hum_sets].donors_alpha_gt_beta_per_cell.sum()),
    mouse_donors_alpha_gt_beta_per_cell=int(det.loc[mou_sets].donors_alpha_gt_beta_per_cell.sum()),
    human_alpha_detected_range=[float(det.loc[hum_sets].alpha_detected.min()), float(det.loc[hum_sets].alpha_detected.max())],
    human_delta_detected_range=[float(det.loc[hum_sets].delta_detected.min()), float(det.loc[hum_sets].delta_detected.max())],
    human_beta_detected_range=[float(det.loc[hum_sets].beta_detected.min()), float(det.loc[hum_sets].beta_detected.max())],
    mouse_beta_detected_range=[float(det.loc[mou_sets].beta_detected.min()), float(det.loc[mou_sets].beta_detected.max())],
    detected_pct={f"{sp}_{ct}": [round(100 * float(min(det_exact[(nm, ct)] for nm in sets)), 1),
                                  round(100 * float(max(det_exact[(nm, ct)] for nm in sets)), 1)]
                  for sp, sets in [("human", hum_sets), ("mouse", mou_sets)] for ct in ["alpha", "beta", "delta"]},
    sorted=sorted_,
    baron_background=dict(orthologs_1to1=len(orth), valid=int(v.sum()), biased_both=int(bias.sum()),
                          opposite=int(opp.sum()), opposite_frac=round(opp.sum() / bias.sum(), 3),
                          ntrk2_human_log2=round(hb[i_ntrk2], 2), ntrk2_mouse_log2=round(mb[i_ntrk2], 2),
                          ntrk2_top_pct=round(top_pct, 2), ntrk2_rank=baron_rank),
    multi_background={f"cpm{int(k)}": val for k, val in multi.items()},
    multi_top3=pd.read_csv(R / "multi_reversal_top25.tsv", sep="\t").head(3).human.tolist(),
)
(A / "numbers.json").write_text(json.dumps(clean(numbers), indent=1) + "\n")
print("wrote numbers.json")
