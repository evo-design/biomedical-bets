"""Bulk RNA-seq outside the developmental atlas: Merkin et al. (Expression Atlas), Tabula Muris Senis, rat BodyMap,
Human Protein Atlas and the GTEx portal.

Writes results/bulk_values.tsv (kidney and liver medians of CBS, CTH, ALB and the proximal-tubule markers per dataset),
results/bulk_ratios.tsv (kidney-to-liver CBS and kidney CBS relative to proximal-tubule markers per dataset),
results/gtex_vs_hpa.tsv (GTEx tissues processed by the GTEx portal, v8, and by the Human Protein Atlas, from GTEx v10),
results/merkin_kidney_cbs.tsv (kidney and liver CBS per animal group) and results/hpa_ihc.tsv (CBS staining)."""
import re
import tarfile
import zipfile

import numpy as np
import pandas as pd

from common import GENES, IN, PT, RES, check_nonempty, log, pt_scale

SYMS = list(GENES)
recs = []          # dataset, species, organ, gene, value, n, unit


def add(dataset, species, organ, values, n, unit):
    for g, v in values.items():
        recs.append((dataset, species, organ, g, float(v), int(n), unit))


# ---- Merkin et al. 2012 (GSE41637), reprocessed by Expression Atlas: TPM per animal group (median of 5 quantiles) ----
EA = {"E-MTAB-2799": "macaque", "E-MTAB-2801": "mouse", "E-MTAB-2800": "rat", "E-MTAB-2798": "cow"}
merk = []
for exp, sp in EA.items():
    xml = open(IN / "expression_atlas" / f"{exp}-configuration.xml").read()
    groups = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', xml))
    t = pd.read_csv(IN / "expression_atlas" / f"{exp}-tpms.tsv", sep="\t", comment="#")
    t["sym"] = t["Gene Name"].astype(str).str.upper()
    if sp == "macaque":   # the rhesus CBS ortholog has no gene name in this release; use its Ensembl identifier
        t.loc[t.GeneID == GENES["CBS"]["macaque"], "sym"] = "CBS"
    for organ in ("kidney", "liver"):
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
            if g == "CBS":
                for c, v in zip(gcols, per):
                    merk.append({"species": sp, "organ": organ, "group": groups[c], "cbs_tpm": v})
        add("Merkin", sp, organ, vals, len(gcols), "TPM")
pd.DataFrame(merk).sort_values(["species", "organ", "group"]).to_csv(RES / "merkin_kidney_cbs.tsv", sep="\t",
                                                                     index=False)

# ---- Tabula Muris Senis bulk (GSE132040): counts per million, kidney and liver of mice aged 3 months or more ----
meta = pd.read_csv(IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].str.split("_").str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
cnt = pd.read_csv(IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
cpm = cnt / cnt.sum(axis=0) * 1e6
for organ, lab in (("Kidney", "kidney"), ("Liver", "liver")):
    ss = [s for s in meta[(meta.organ == organ) & (meta.age >= 3)]["Sample name"] if s in cpm.columns]
    check_nonempty(ss, f"TMS {organ} samples")
    vals = {g: float(cpm.loc[g.capitalize(), ss].median()) for g in SYMS if g.capitalize() in cpm.index}
    add("TMS", "mouse", lab, vals, len(ss), "CPM")

# ---- Rat BodyMap (GSE53960): FPKM rescaled to one million per sample, adult rats (6, 21 and 104 weeks) ----
ORG = {"Kdn": "kidney", "Lvr": "liver"}
rb = {o: [] for o in ORG.values()}
with tarfile.open(IN / "rat_bodymap" / "GSE53960_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        x = re.search(r"SEQC_([A-Za-z]+)_([MF])_(\d+)_(\d+)\.txt\.gz$", m.name)
        if not x or x.group(1) not in ORG or int(x.group(3)) not in (6, 21, 104):
            continue
        d = pd.read_csv(tf.extractfile(m), sep="\t", compression="gzip", index_col=0).iloc[:, 0]
        d.index = d.index.astype(str).str.upper()
        d = d.groupby(level=0).sum()
        rb[ORG[x.group(1)]].append(d / d.sum() * 1e6)
for organ, lst in rb.items():
    check_nonempty(lst, f"rat BodyMap {organ}")
    m = pd.concat(lst, axis=1)
    vals = {g: float(m.loc[g].median()) for g in SYMS if g in m.index}
    add("BodyMap", "rat", organ, vals, m.shape[1], "per million")

# ---- Human Protein Atlas v26: HPA's own tissue samples, HPA's reprocessing of GTEx, and the consensus ----
def hpa(name):
    z = zipfile.ZipFile(IN / "hpa" / f"{name}.tsv.zip")
    return pd.read_csv(z.open(z.namelist()[0]), sep="\t")


hp = {}
for name, ds in (("rna_tissue_hpa", "HPA"), ("rna_tissue_gtex", "HPA_GTEx"), ("rna_tissue_consensus", "HPA_consensus")):
    t = hpa(name)
    hp[ds] = t
    for organ in ("kidney", "liver"):
        d = t[(t.Tissue == organ) & t["Gene name"].isin(SYMS)].set_index("Gene name")["nTPM"]
        add(ds, "human", organ, d.to_dict(), 1, "nTPM")

# ---- GTEx portal v8 medians (GRCh38, RNA-SeQC) ----
gt = pd.read_csv(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
gt = gt.drop_duplicates("Description").set_index("Description")
for organ, col in (("kidney", "Kidney - Cortex"), ("liver", "Liver")):
    add("GTEx_portal", "human", organ, {g: gt.loc[g, col] for g in SYMS if g in gt.index}, 1, "TPM")

B = pd.DataFrame(recs, columns=["dataset", "species", "organ", "gene", "value", "n", "unit"])
B = B.sort_values(["dataset", "species", "organ", "gene"]).reset_index(drop=True)
B.to_csv(RES / "bulk_values.tsv", sep="\t", index=False, float_format="%.6g")

# ---- Ratios within each dataset ----
rat = []
for (ds, sp), d in B.groupby(["dataset", "species"], sort=True):
    k = d[d.organ == "kidney"].set_index("gene")["value"]
    li = d[d.organ == "liver"].set_index("gene")["value"]
    scale = pt_scale(k.to_dict())
    rat.append({"dataset": ds, "species": sp, "kidney_cbs": k.get("CBS", np.nan), "liver_cbs": li.get("CBS", np.nan),
                "kidney_over_liver": k.get("CBS", np.nan) / li.get("CBS", np.nan),
                "pt_scale": scale, "n_markers": int(sum(g in k.index for g in PT)),
                "cbs_over_pt": (k.get("CBS", np.nan) / scale) if scale else np.nan,
                "n_kidney": int(d[d.organ == "kidney"].n.max()), "n_liver": int(d[d.organ == "liver"].n.max())})
rat = pd.DataFrame(rat)
rat.to_csv(RES / "bulk_ratios.tsv", sep="\t", index=False, float_format="%.6g")
log(rat.round(4).to_string())

# ---- GTEx portal (v8) against HPA's processing of GTEx data for the same tissues (HPA 26 imports GTEx v10) ----
# Brain is left out: HPA's GTEx table pools all brain regions into one "brain" value, which no single portal region
# matches, so the two would not describe the same samples.
TIS = [("Liver", "liver"), ("Kidney - Cortex", "kidney"), ("Lung", "lung"), ("Pancreas", "pancreas")]
hg = hp["HPA_GTEx"]
cmp = []
for g in ["CBS", "U2AF1", "CTH", "ALB"]:
    for col, ht in TIS:
        h = hg[(hg["Gene name"] == g) & (hg.Tissue == ht)]
        if len(h) != 1:
            raise SystemExit(f"HPA GTEx table: {g} {ht} has {len(h)} rows")
        cmp.append({"gene": g, "tissue": ht, "gtex_portal_tpm": float(gt.loc[g, col]), "hpa_gtex_tpm": float(h.TPM.iloc[0]),
                    "hpa_gtex_ntpm": float(h.nTPM.iloc[0])})
cmp = pd.DataFrame(cmp)
cmp["hpa_over_portal"] = cmp.hpa_gtex_tpm / cmp.gtex_portal_tpm
cmp.to_csv(RES / "gtex_vs_hpa.tsv", sep="\t", index=False, float_format="%.6g")
log(cmp.round(3).to_string())

# ---- HPA immunohistochemistry for CBS in kidney and liver ----
ihc = hpa("normal_ihc_data")
ihc = ihc[(ihc["Gene name"] == "CBS") & ihc.Tissue.isin(["Kidney", "Liver"])]
ihc = check_nonempty(ihc, "HPA IHC CBS")[["Gene name", "Tissue", "Cell type", "Level", "Reliability"]]
ihc.sort_values(["Tissue", "Cell type"]).to_csv(RES / "hpa_ihc.tsv", sep="\t", index=False)
log(ihc.to_string())
