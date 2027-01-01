"""Every number shown on the page, from results/ (writes numbers.json and results/summary_*.tsv)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

A = Path(__file__).resolve().parent
R = A / "results"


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


# ---------------------------------------------------------------- bulk
bs = pd.read_csv(R / "bulk_summary.tsv", sep="\t")
bulk = {ds: {r.gene: dict(pairs=r.pairs, up=r.up, down=r.down, median=round(r.median_change, 2),
                          median_3=round(r.median_change, 3), p=r.wilcoxon_p)
             for r in x.itertuples()} for ds, x in bs.groupby("dataset")}
bg = pd.read_csv(R / "bulk_background.tsv", sep="\t")
background = {f"{r.dataset}_{r.gene}": dict(expressed=r.expressed_genes, percentile=round(r.percentile, 1),
                                            share_down=round(r.share_down_in_at_least_as_many, 1),
                                            share_up=round(r.share_up_in_at_least_as_many, 1))
              for r in bg.itertuples()}

# ---------------------------------------------------------------- single cell
con = pd.read_csv(R / "sc_contrasts.tsv", sep="\t")
sc = {}
srows = []
for (ds, cn, ct), x in con.groupby(["dataset", "contrast", "celltype"]):
    key = f"{ds}_{cn.split(' ')[0].split('_')[0]}_{ct}"
    d = dict(n=len(x), cells_ctrl=int(x.cells_ctrl.sum()), cells_trt=int(x.cells_trt.sum()))
    for g in ["SSTR2", "IRF1", "GCG", "INS"]:
        d[f"{g}_median"] = round(x[f"{g}_l2fc"].median(), 2)
        d[f"{g}_up"] = int((x[f"{g}_l2fc"] > 0).sum())
    d["GPR119_counts_max"] = int(max(x.GPR119_counts_ctrl.max(), x.GPR119_counts_trt.max()))
    d["GPR119_counts_min"] = int(min(x.GPR119_counts_ctrl.min(), x.GPR119_counts_trt.min()))
    sc[key] = d
    srows.append(dict(dataset=ds, contrast=cn, celltype=ct, **d))
pd.DataFrame(srows).to_csv(R / "summary_singlecell.tsv", sep="\t", index=False)
# GSE218316: two of its three donors contribute a 24-hour and a 72-hour library; per donor, the libraries are averaged
g2 = con[con.dataset == "GSE218316"].assign(donor=lambda x: x["sample"].str.split("_").str[0])
for ct, x in g2.groupby("celltype"):
    dv = x.groupby("donor").SSTR2_l2fc.mean()
    sc[f"GSE218316_IL1b+IFNg_{ct}"].update(SSTR2_donor_median=round(dv.median(), 2), SSTR2_donor_up=int((dv > 0).sum()),
                                           n_donors=int(len(dv)))

# ---------------------------------------------------------------- HPAP
h = pd.read_csv(R / "hpap_groups.tsv", sep="\t")
hp = {}
for (st, ct), x in h.groupby(["status", "ct"]):
    cpm = x.SSTR2 / x.umi * 1e6
    hp[f"{st}_{ct}"] = dict(donors=x.donor.nunique(), cells=int(x.cells.sum()),
                            sstr2_donor_median=round(float(cpm.median()), 2),
                            sstr2_pooled=round(float(x.SSTR2.sum() / x.umi.sum() * 1e6), 2),
                            gpr119_counts=int(x.GPR119.sum()),
                            gpr119_pooled=round(float(x.GPR119.sum() / x.umi.sum() * 1e6), 3))
pd.DataFrame([dict(group=k, **v) for k, v in hp.items()]).to_csv(R / "summary_hpap.tsv", sep="\t", index=False)
# donor-level two-sided Mann-Whitney test of alpha-cell SSTR2 CPM against donors without diabetes
ha = h[h.ct == "alpha"].assign(cpm=lambda x: x.SSTR2 / x.umi * 1e6)
for st in ["T1D", "AAB"]:
    hp[f"{st}_alpha"]["sstr2_vs_control_mannwhitney_p"] = float(
        stats.mannwhitneyu(ha[ha.status == st].cpm, ha[ha.status == "Control"].cpm, alternative="two-sided").pvalue)

# ---------------------------------------------------------------- nPOD
npd = pd.read_csv(R / "npod_within_donor.tsv", sep="\t").set_index("gene")
npod = {g: dict(donors=r.donors, median=round(r.median_change, 2), up=r.higher_in_infiltrated, p=r.wilcoxon_p)
        for g, r in npd.iterrows()}
ndc = pd.read_csv(R / "npod_donor_changes.tsv", sep="\t").drop_duplicates("donor")
npod_groups = {k: int(v) for k, v in ndc.group.value_counts().items()}
npod_groups["AAb"] = npod_groups.get("sAAb", 0) + npod_groups.get("mAAb", 0)
# per-donor spread, and whether the SSTR2 difference follows the interferon response (STAT1) across donors
nw = pd.read_csv(R / "npod_donor_changes.tsv", sep="\t").pivot(index="donor", columns="gene", values="change")
for g in npod:
    npod[g]["min"] = round(float(nw[g].min()), 2)
    npod[g]["max"] = round(float(nw[g].max()), 2)
    npod[g]["n_above_2"] = int((nw[g] > 2).sum())
rho = stats.spearmanr(nw.STAT1, nw.SSTR2)
strong = nw.STAT1 > 2
npod_stat1 = dict(spearman_sstr2_rho=round(float(rho.statistic), 2), spearman_sstr2_p=float(rho.pvalue),
                  strong_donors=int(strong.sum()),
                  strong_sstr2=sorted(round(float(v), 2) for v in nw.loc[strong, "SSTR2"]))
# the same donors' change in the delta-cell hormone SST (islet make-up), and whether SSTR2 follows SST across donors
rho_sst = stats.spearmanr(nw.SST, nw.SSTR2)
npod_stat1.update(strong_sst=sorted(round(float(v), 2) for v in nw.loc[strong, "SST"]),
                  strong_are_top_sst=bool(set(nw.SST.nlargest(int(strong.sum())).index) == set(nw.index[strong])),
                  spearman_sstr2_sst_rho=round(float(rho_sst.statistic), 2),
                  spearman_sstr2_sst_p=float(rho_sst.pvalue))

# ---------------------------------------------------------------- sorted cells
so = pd.read_csv(R / "sorted_gpr119.tsv", sep="\t")
srt = {f"{g}_{c}": dict(n=len(x), min=round(x.tpm.min(), 2), max=round(x.tpm.max(), 2), median=round(x.tpm.median(), 2))
       for (g, c), x in so.groupby(["gene", "cell"])}

numbers = dict(bulk=bulk, background=background, singlecell=sc, hpap=hp, npod=npod, npod_groups=npod_groups,
               npod_stat1=npod_stat1, sorted=srt,
               donors_bulk_total=int(bulk["GSE310965"]["GPR119"]["pairs"] + bulk["GSE251911"]["GPR119"]["pairs"]),
               gpr119_down_total=int(bulk["GSE310965"]["GPR119"]["down"] + bulk["GSE251911"]["GPR119"]["down"]),
               sstr2_up_total=int(bulk["GSE310965"]["SSTR2"]["up"] + bulk["GSE251911"]["SSTR2"]["up"]),
               gse218316_libraries=int(con[con.dataset == "GSE218316"]["sample"].nunique()),
               gse218316_donors=int(con[con.dataset == "GSE218316"]["sample"].str.split("_").str[0].nunique()))
(A / "numbers.json").write_text(json.dumps(clean(numbers), indent=1) + "\n")
print(json.dumps(clean(dict(sc=sc, hpap=hp)), indent=0)[:3000])
