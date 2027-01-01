"""Bulk RNA-seq outside the developmental series: Merkin et al. (Expression Atlas), Tabula Muris Senis, rat BodyMap,
the GTEx portal and the Human Protein Atlas.

Writes results/bulk_values.tsv (liver, heart and lung medians of ANO1 and the control genes per dataset),
results/bulk_ratios.tsv (liver-to-heart and liver-to-lung ANO1 within each dataset), results/bodymap_organs.tsv
(rat ANO1 per organ, raw FPKM and rescaled to one million per sample, with the per-sample FPKM totals),
results/gtex_tissues.tsv (GTEx portal ANO1 median per tissue), results/tms_tpm.tsv (Tabula Muris Senis liver TPM),
results/hpa_cell_types.tsv (HPA single-cell type nCPM) and results/hpa_ihc.tsv (ANO1 staining in liver)."""
import gzip
import re
import tarfile
import zipfile

import numpy as np
import pandas as pd

from common import GENES, IN, RES, check_nonempty, log

SYMS = list(GENES)
ORG3 = ("liver", "heart", "lung")
recs = []          # dataset, species, organ, gene, value, n, unit


def add(dataset, species, organ, values, n, unit):
    for g, v in values.items():
        recs.append((dataset, species, organ, g, float(v), int(n), unit))


# ---- Merkin et al. 2012 (GSE41637), reprocessed by Expression Atlas: TPM per animal group (middle of 5 quantiles) ----
EA = {"E-MTAB-2799": "macaque", "E-MTAB-2801": "mouse", "E-MTAB-2800": "rat", "E-MTAB-2798": "cow"}
for exp, sp in EA.items():
    xml = open(IN / "expression_atlas" / f"{exp}-configuration.xml").read()
    groups = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', xml))
    t = pd.read_csv(IN / "expression_atlas" / f"{exp}-tpms.tsv", sep="\t", comment="#")
    t["sym"] = t["Gene Name"].astype(str).str.upper()
    for organ in ORG3:
        gcols = sorted(g for g, lab in groups.items() if lab.split("; ")[-1] == organ)
        check_nonempty(gcols, f"{exp} {organ} groups")
        vals = {}
        for g in SYMS:
            sub = t[t.sym == g]
            if len(sub) != 1:
                log(f"note: {sp} {g}: {len(sub)} rows in {exp}; left out")
                continue
            vals[g] = float(np.median([float(str(sub.iloc[0][c]).split(",")[2]) for c in gcols]))
        add("Merkin", sp, organ, vals, len(gcols), "TPM")

# ---- Tabula Muris Senis bulk (GSE132040): counts per million and TPM, mice aged 3 months or more ----
meta = pd.read_csv(IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].str.split("_").str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
cnt = pd.read_csv(IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
cpm = cnt / cnt.sum(axis=0) * 1e6
for organ in ORG3:
    ss = [s for s in meta[(meta.organ == organ.capitalize()) & (meta.age >= 3)]["Sample name"] if s in cpm.columns]
    check_nonempty(ss, f"TMS {organ} samples")
    vals = {g: float(cpm.loc[g.capitalize(), ss].median()) for g in SYMS if g.capitalize() in cpm.index}
    add("TMS", "mouse", organ, vals, len(ss), "CPM")

# TPM for the liver: gene length = median exonic length of the gene's mm10 refGene transcripts
lens = {}
with gzip.open(IN / "ucsc" / "mm10.refGene.txt.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        st = [int(x) for x in f[9].strip(",").split(",")]
        en = [int(x) for x in f[10].strip(",").split(",")]
        lens.setdefault(f[12], []).append(sum(e - s for s, e in zip(st, en)))
glen = pd.Series({g: float(np.median(v)) for g, v in lens.items()})
ss = [s for s in meta[(meta.organ == "Liver") & (meta.age >= 3)]["Sample name"] if s in cnt.columns]
common = cnt.index.intersection(glen.index)
rpk = cnt.loc[common, ss].div(glen[common] / 1e3, axis=0)
tpm = rpk / rpk.sum(axis=0) * 1e6
tt = pd.DataFrame({"gene": [g.capitalize() for g in SYMS if g.capitalize() in tpm.index]})
tt["liver_tpm_median"] = [float(tpm.loc[g, ss].median()) for g in tt.gene]
tt["n"] = len(ss)
tt["n_genes_with_length"] = len(common)
tt.to_csv(RES / "tms_tpm.tsv", sep="\t", index=False, float_format="%.6g")
log(tt.to_string())

# ---- Rat BodyMap (GSE53960): every organ of adult rats (6, 21 and 104 weeks), raw FPKM and rescaled per million ----
ORG = {"Lvr": "liver", "Hrt": "heart", "Lng": "lung", "Brn": "brain", "Kdn": "kidney", "Adr": "adrenal",
       "Tst": "testis", "Utr": "uterus", "Msc": "muscle", "Spl": "spleen", "Thm": "thymus"}
raw = {o: [] for o in ORG.values()}
pm = {o: [] for o in ORG.values()}
tot = {o: [] for o in ORG.values()}
with tarfile.open(IN / "rat_bodymap" / "GSE53960_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        x = re.search(r"SEQC_([A-Za-z]+)_([MF])_(\d+)_(\d+)\.txt\.gz$", m.name)
        if not x or int(x.group(3)) not in (6, 21, 104):
            continue
        if x.group(1) not in ORG:
            raise SystemExit(f"unknown BodyMap organ code {x.group(1)} in {m.name}")
        d = pd.read_csv(tf.extractfile(m), sep="\t", compression="gzip", index_col=0).iloc[:, 0]
        d.index = d.index.astype(str).str.upper()
        d = d.groupby(level=0).sum().rename(index={"TMEM16A": "ANO1"})   # BodyMap uses the older symbol Tmem16a
        o = ORG[x.group(1)]
        raw[o].append(d)
        pm[o].append(d / d.sum() * 1e6)
        tot[o].append(float(d.sum()))
bm = []
for o in ORG.values():
    if not raw[o]:
        continue
    r = pd.concat(raw[o], axis=1)
    p = pd.concat(pm[o], axis=1)
    bm.append({"organ": o, "n": r.shape[1], "ano1_fpkm_median": float(r.loc["ANO1"].median()),
               "ano1_per_million_median": float(p.loc["ANO1"].median()), "fpkm_total_median": float(np.median(tot[o]))})
    if o in ORG3:
        add("BodyMap", "rat", o, {g: float(p.loc[g].median()) for g in SYMS if g in p.index}, p.shape[1], "per million")
bm = pd.DataFrame(bm).sort_values("ano1_per_million_median").reset_index(drop=True)
bm["rank_per_million_low_to_high"] = np.arange(1, len(bm) + 1)
bm.to_csv(RES / "bodymap_organs.tsv", sep="\t", index=False, float_format="%.6g")
log(bm.round(2).to_string())

# ---- GTEx portal v8 medians ----
gt = pd.read_csv(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
gt = gt.drop_duplicates("Description").set_index("Description").drop(columns="Name")
for organ, col in (("liver", "Liver"), ("heart", "Heart - Left Ventricle"), ("lung", "Lung")):
    add("GTEx_portal", "human", organ, {g: gt.loc[g, col] for g in SYMS if g in gt.index}, 1, "TPM")
gtt = gt.loc["ANO1"].sort_values(ascending=False).rename("ano1_tpm").reset_index().rename(columns={"index": "tissue"})
gtt["rank"] = np.arange(1, len(gtt) + 1)
gtt.to_csv(RES / "gtex_tissues.tsv", sep="\t", index=False, float_format="%.6g")


# ---- Human Protein Atlas v26 ----
def hpa(name):
    z = zipfile.ZipFile(IN / "hpa" / f"{name}.tsv.zip")
    return pd.read_csv(z.open(z.namelist()[0]), sep="\t")


for name, ds in (("rna_tissue_hpa", "HPA"), ("rna_tissue_gtex", "HPA_GTEx"), ("rna_tissue_consensus", "HPA_consensus")):
    t = hpa(name)
    for organ, tis in (("liver", "liver"), ("heart", "heart muscle"), ("lung", "lung")):
        d = t[(t.Tissue == tis) & t["Gene name"].isin(SYMS)].set_index("Gene name")["nTPM"]
        check_nonempty(d, f"{name} {organ}")
        add(ds, "human", organ, d.to_dict(), 1, "nTPM")

B = pd.DataFrame(recs, columns=["dataset", "species", "organ", "gene", "value", "n", "unit"])
B = B.sort_values(["dataset", "species", "organ", "gene"]).reset_index(drop=True)
B.to_csv(RES / "bulk_values.tsv", sep="\t", index=False, float_format="%.6g")
rat = []
for (ds, sp), d in B[B.gene == "ANO1"].groupby(["dataset", "species"], sort=True):
    v = d.set_index("organ")["value"]
    n = d.set_index("organ")["n"]
    rat.append({"dataset": ds, "species": sp, "liver": v["liver"], "heart": v["heart"], "lung": v["lung"],
                "liver_over_heart": v["liver"] / v["heart"], "liver_over_lung": v["liver"] / v["lung"],
                "n_liver": int(n["liver"])})
rat = pd.DataFrame(rat)
rat.to_csv(RES / "bulk_ratios.tsv", sep="\t", index=False, float_format="%.6g")
log(rat.round(4).to_string())

sc = hpa("rna_single_cell_type")
sc = sc[sc["Gene name"].isin(["ANO1", "CLCN2"])]
check_nonempty(sc, "HPA single-cell types")
sc.sort_values(["Gene name", "nCPM"], ascending=[True, False]).to_csv(RES / "hpa_cell_types.tsv", sep="\t", index=False)
log(sc[sc["Gene name"] == "ANO1"].sort_values("nCPM", ascending=False).head(6).to_string())
ihc = hpa("normal_ihc_data")
ihc = ihc[(ihc["Gene name"] == "ANO1") & (ihc.Tissue == "Liver")]
ihc = check_nonempty(ihc, "HPA IHC ANO1 liver")[["Gene name", "Tissue", "Cell type", "Level", "Reliability"]]
ihc.sort_values("Cell type").to_csv(RES / "hpa_ihc.tsv", sep="\t", index=False)
log(ihc.to_string())
