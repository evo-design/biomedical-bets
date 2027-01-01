"""Bulk RNA-seq outside the developmental series: Merkin et al. (Expression Atlas), Tabula Muris Senis, rat BodyMap,
the GTEx portal and the Human Protein Atlas.

Writes results/bulk_values.tsv (liver and brain medians of SLC6A1 and the control genes per dataset),
results/bulk_ratios.tsv (liver-to-brain SLC6A1 within each dataset), results/merkin_groups.tsv (liver and brain
values per animal group in Merkin et al.), results/bodymap_liver_by_age.tsv (rat liver SLC6A1 per age),
results/hpa_cell_types.tsv (HPA single-cell type nCPM) and results/hpa_ihc.tsv (SLC6A1 staining in liver)."""
import re
import tarfile
import zipfile

import numpy as np
import pandas as pd

from common import GENES, IN, RES, check_nonempty, log

SYMS = list(GENES)
recs = []          # dataset, species, organ, gene, value, n, unit


def add(dataset, species, organ, values, n, unit):
    for g, v in values.items():
        recs.append((dataset, species, organ, g, float(v), int(n), unit))


# ---- Merkin et al. 2012 (GSE41637), reprocessed by Expression Atlas: TPM per animal group (middle of 5 quantiles) ----
EA = {"E-MTAB-2799": "macaque", "E-MTAB-2801": "mouse", "E-MTAB-2800": "rat", "E-MTAB-2798": "cow"}
merk = []
for exp, sp in EA.items():
    xml = open(IN / "expression_atlas" / f"{exp}-configuration.xml").read()
    groups = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', xml))
    t = pd.read_csv(IN / "expression_atlas" / f"{exp}-tpms.tsv", sep="\t", comment="#")
    t["sym"] = t["Gene Name"].astype(str).str.upper()
    for organ in ("liver", "brain"):
        gcols = sorted(g for g, lab in groups.items() if lab.split("; ")[-1] == organ)
        check_nonempty(gcols, f"{exp} {organ} groups")
        vals = {}
        for g in SYMS:
            sub = t[t.sym == g]
            if len(sub) != 1:
                log(f"note: {sp} {g}: {len(sub)} rows in {exp}; left out")
                continue
            per = [float(str(sub.iloc[0][c]).split(",")[2]) for c in gcols]   # middle of the five quantiles
            vals[g] = float(np.median(per))
            for c, v in zip(gcols, per):
                merk.append({"species": sp, "organ": organ, "group": groups[c], "gene": g, "tpm": v})
        add("Merkin", sp, organ, vals, len(gcols), "TPM")
pd.DataFrame(merk).sort_values(["gene", "species", "organ", "group"]).to_csv(RES / "merkin_groups.tsv", sep="\t",
                                                                             index=False, float_format="%.6g")

# ---- Tabula Muris Senis bulk (GSE132040): counts per million, liver and brain of mice aged 3 months or more ----
meta = pd.read_csv(IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].str.split("_").str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
cnt = pd.read_csv(IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
cpm = cnt / cnt.sum(axis=0) * 1e6
for organ, lab in (("Liver", "liver"), ("Brain", "brain")):
    ss = [s for s in meta[(meta.organ == organ) & (meta.age >= 3)]["Sample name"] if s in cpm.columns]
    check_nonempty(ss, f"TMS {organ} samples")
    vals = {g: float(cpm.loc[g.capitalize(), ss].median()) for g in SYMS if g.capitalize() in cpm.index}
    add("TMS", "mouse", lab, vals, len(ss), "CPM")

# ---- Rat BodyMap (GSE53960): FPKM rescaled to one million per sample, adult rats (6, 21 and 104 weeks) ----
ORG = {"Lvr": "liver", "Brn": "brain"}
rb = {o: [] for o in ORG.values()}
age_rows = []
with tarfile.open(IN / "rat_bodymap" / "GSE53960_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        x = re.search(r"SEQC_([A-Za-z]+)_([MF])_(\d+)_(\d+)\.txt\.gz$", m.name)
        if not x or x.group(1) not in ORG or int(x.group(3)) not in (6, 21, 104):
            continue
        d = pd.read_csv(tf.extractfile(m), sep="\t", compression="gzip", index_col=0).iloc[:, 0]
        d.index = d.index.astype(str).str.upper()
        d = d.groupby(level=0).sum()
        pm = d / d.sum() * 1e6
        rb[ORG[x.group(1)]].append(pm)
        if x.group(1) == "Lvr":
            age_rows.append({"age_weeks": int(x.group(3)), "sex": x.group(2), "slc6a1_fpkm": float(d.get("SLC6A1", np.nan)),
                             "slc6a1_per_million": float(pm.get("SLC6A1", np.nan))})
for organ, lst in rb.items():
    check_nonempty(lst, f"rat BodyMap {organ}")
    m = pd.concat(lst, axis=1)
    vals = {g: float(m.loc[g].median()) for g in SYMS if g in m.index}
    add("BodyMap", "rat", organ, vals, m.shape[1], "per million")
ages = pd.DataFrame(age_rows).groupby("age_weeks").agg(n=("sex", "size"), median_fpkm=("slc6a1_fpkm", "median"),
                                                       median_per_million=("slc6a1_per_million", "median"))
ages.to_csv(RES / "bodymap_liver_by_age.tsv", sep="\t", float_format="%.6g")


# ---- GTEx portal v8 medians ----
gt = pd.read_csv(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
gt = gt.drop_duplicates("Description").set_index("Description")
for organ, col in (("liver", "Liver"), ("brain", "Brain - Cortex")):
    add("GTEx_portal", "human", organ, {g: gt.loc[g, col] for g in SYMS if g in gt.index}, 1, "TPM")


# ---- Human Protein Atlas v26: HPA's own tissue samples, HPA's reprocessing of GTEx, and the consensus ----
def hpa(name):
    z = zipfile.ZipFile(IN / "hpa" / f"{name}.tsv.zip")
    return pd.read_csv(z.open(z.namelist()[0]), sep="\t")


for name, ds in (("rna_tissue_hpa", "HPA"), ("rna_tissue_gtex", "HPA_GTEx"), ("rna_tissue_consensus", "HPA_consensus")):
    t = hpa(name)
    for organ in ("liver", "brain"):
        d = t[(t.Tissue == organ) & t["Gene name"].isin(SYMS)].set_index("Gene name")["nTPM"]
        if organ == "brain" and len(d) == 0:     # HPA's own samples list brain regions; take the cerebral cortex
            d = t[(t.Tissue == "cerebral cortex") & t["Gene name"].isin(SYMS)].set_index("Gene name")["nTPM"]
        check_nonempty(d, f"{name} {organ}")
        add(ds, "human", organ, d.to_dict(), 1, "nTPM")

B = pd.DataFrame(recs, columns=["dataset", "species", "organ", "gene", "value", "n", "unit"])
B = B.sort_values(["dataset", "species", "organ", "gene"]).reset_index(drop=True)
B.to_csv(RES / "bulk_values.tsv", sep="\t", index=False, float_format="%.6g")

rat = []
for (ds, sp), d in B[B.gene == "SLC6A1"].groupby(["dataset", "species"], sort=True):
    v = d.set_index("organ")["value"]
    n = d.set_index("organ")["n"]
    rat.append({"dataset": ds, "species": sp, "liver": v["liver"], "brain": v["brain"],
                "liver_over_brain": v["liver"] / v["brain"] if v["brain"] > 0 else np.nan,
                "n_liver": int(n["liver"]), "n_brain": int(n["brain"])})
rat = pd.DataFrame(rat)
rat.to_csv(RES / "bulk_ratios.tsv", sep="\t", index=False, float_format="%.6g")
log(B[B.gene.isin(["SLC6A1", "SNAP25"])].round(3).to_string())
log(rat.round(5).to_string())
log(ages.round(3).to_string())

# ---- HPA single-cell types (nCPM) and immunohistochemistry ----
sc = hpa("rna_single_cell_type")
sc = sc[sc["Gene name"].isin(["SLC6A1", "SLC6A13", "SLC6A12"])]
check_nonempty(sc, "HPA single-cell types")
sc.sort_values(["Gene name", "nCPM"], ascending=[True, False]).to_csv(RES / "hpa_cell_types.tsv", sep="\t", index=False)
log(sc[sc["Gene name"] == "SLC6A1"].sort_values("nCPM", ascending=False).head(8).to_string())
ihc = hpa("normal_ihc_data")
ihc = ihc[(ihc["Gene name"] == "SLC6A1") & (ihc.Tissue == "Liver")]
ihc = check_nonempty(ihc, "HPA IHC SLC6A1 liver")[["Gene name", "Tissue", "Cell type", "Level", "Reliability"]]
ihc.sort_values("Cell type").to_csv(RES / "hpa_ihc.tsv", sep="\t", index=False)
log(ihc.to_string())
