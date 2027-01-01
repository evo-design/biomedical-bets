"""Per-dataset heart and skeletal muscle expression tables, keyed by human Ensembl gene (one-to-one orthologs).

Datasets: 14 Bgee 16.0 animal experiments (mouse, rat, rhesus and cynomolgus macaque) and the single-donor Illumina
BodyMap (human), all as Bgee TPM; Tabula Muris Senis bulk RNA-seq (counts per million from the GEO count table);
Bgee's processing of GTEx v8 (the same pipeline as the animal experiments); and the two Human Protein Atlas tissue
tables (HPA-processed GTEx and HPA's own RNA-seq, nTPM).

Outputs
  results/tables/<dataset>.tsv   gene, heart, skm (median over postnatal libraries past infancy of each tissue)
  results/itgb6_by_dataset.tsv   ITGB6 heart and skeletal muscle values, library counts and the heart/skm ratio
  results/controls.tsv           MYH7/MYH6 in heart (the known ventricular myosin switch between species)
  results/within_study.tsv       heart ITGB6 of mouse against rat or macaque within the same Bgee experiment
"""
import zipfile

import numpy as np
import pandas as pd

from common import BGEE_EXPS, COMPARA_NAME, GENES, IN, ITGB6, RES, TAB, bgee_libraries, log, mouse_symbol_map, orthologs

HEART_RE = "heart|cardiac|ventric|atri"
SKM_RE = "skeletal muscle tissue|quadriceps|gastrocnem|limb muscle|muscle tissue"
# Bgee stages excluded; juvenile ("sexually immature") and unstaged ("life cycle") libraries are kept.
NOT_ADULT = "Theiler|neonate|embryo|fetal|infant"

orth = orthologs()
LIBS = {sp: bgee_libraries(sp) for sp in sorted({s for s, _ in BGEE_EXPS})}
rows, tables = [], {}


def bgee_experiment(sp, exp):
    L = LIBS[sp]
    L = L[L["Experiment ID"] == exp]
    an = L["Anatomical entity name"].str.strip('"')
    st = L["Stage name"].astype(str)
    adult = ~st.str.contains(NOT_ADULT, case=False)
    heart = L[an.str.contains(HEART_RE, case=False) & adult]["Library ID"]
    skm = L[an.str.contains(SKM_RE, case=False) & ~an.str.contains("smooth|cardiac|heart", case=False) & adult]["Library ID"]
    if len(heart) == 0 or len(skm) == 0:
        raise SystemExit(f"{sp} {exp}: no postnatal heart or skeletal muscle libraries")
    d = pd.read_csv(IN / "bgee" / f"{sp}_RNA-Seq_read_counts_TPM_{exp}.tsv.gz", sep="\t", usecols=["Library ID", "Gene ID", "TPM"])
    d = d[d["Library ID"].isin(set(heart) | set(skm))]
    m = d.pivot_table(index="Gene ID", columns="Library ID", values="TPM", aggfunc="first").fillna(0)
    if set(heart) - set(m.columns) or set(skm) - set(m.columns):
        raise SystemExit(f"{sp} {exp}: libraries missing from the TPM file")
    return pd.DataFrame({"heart": m[list(heart)].median(axis=1), "skm": m[list(skm)].median(axis=1)}), len(heart), len(skm)


for sp, exp in BGEE_EXPS:
    out, nh, ns = bgee_experiment(sp, exp)
    if sp in COMPARA_NAME:
        o = orth[COMPARA_NAME[sp]]
        out = out[out.index.isin(o.index)]
        out.index = o.reindex(out.index).values
        out = out.groupby(level=0).sum()
    key = f"{sp}_{exp}"
    tables[key] = out
    rows.append(dict(dataset=key, species=sp, source=f"Bgee {exp}", n_heart=nh, n_skm=ns, unit="TPM"))
    log(key, "libraries", nh, ns, "ITGB6", out.loc[ITGB6].round(3).to_dict())

# Tabula Muris Senis bulk RNA-seq: counts per million, median over heart and limb muscle libraries
meta = pd.read_csv(IN / "tms_bulk" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["tissue"] = meta["source name"].str.rsplit("_", n=1).str[0]
cnt = pd.read_csv(IN / "tms_bulk" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
heart_s = set(meta[meta.tissue == "Heart"]["Sample name"])
skm_s = set(meta[meta.tissue.isin(["Limb_Muscle", "Muscle"])]["Sample name"])
c2 = cnt[[c for c in cnt.columns if c in heart_s | skm_s]]
c2 = c2.loc[:, c2.sum(axis=0) >= 1e5]                   # drop near-empty libraries
cpm = c2 / c2.sum(axis=0) * 1e6
hs = [c for c in cpm.columns if c in heart_s]
ss = [c for c in cpm.columns if c in skm_s]
tms = pd.DataFrame({"heart": cpm[hs].median(axis=1), "skm": cpm[ss].median(axis=1)})
log("Tabula Muris Senis libraries heart/skm:", len(hs), len(ss), "Itgb6", tms.loc["Itgb6"].round(2).to_dict())
mp = mouse_symbol_map()
tms_h = tms[tms.index.isin(mp.index)].copy()
tms_h.index = mp.reindex(tms_h.index).values
tables["Mus_musculus_TMS"] = tms_h[~tms_h.index.duplicated(keep=False)]
rows.append(dict(dataset="Mus_musculus_TMS", species="Mus_musculus", source="Tabula Muris Senis bulk", n_heart=len(hs),
                 n_skm=len(ss), unit="CPM"))

# Bgee's processing of GTEx v8: left ventricle, right atrial appendage and gastrocnemius libraries
g = pd.read_csv(IN / "bgee" / "bgee_gtex_heart_skm.tsv.gz", sep="\t")
g.columns = ["lib", "gene", "anat", "count", "tpm"]
g["anat"] = g.anat.str.strip('"')
m = g.pivot_table(index="gene", columns="lib", values="tpm", aggfunc="first").fillna(0)
anat = g.drop_duplicates("lib").set_index("lib").anat
lv = [c for c in m.columns if anat[c] == "heart left ventricle"]
ra = [c for c in m.columns if anat[c] == "right atrium auricular region"]
sk = [c for c in m.columns if anat[c] == "gastrocnemius"]
tables["Bgee_GTEx"] = pd.DataFrame({"heart": m[lv].median(axis=1), "skm": m[sk].median(axis=1), "aa": m[ra].median(axis=1)})
rows.append(dict(dataset="Bgee_GTEx", species="Homo_sapiens", source="GTEx v8 (Bgee)", n_heart=len(lv), n_skm=len(sk),
                 unit="TPM"))
log("Bgee GTEx libraries LV/RA/gastrocnemius:", len(lv), len(ra), len(sk))

# Human Protein Atlas tissue tables (heart muscle and skeletal muscle, nTPM)
for fn, key in [("rna_tissue_gtex", "HPA_GTEx_nTPM"), ("rna_tissue_hpa", "HPA_own_nTPM")]:
    with zipfile.ZipFile(IN / "hpa" / f"{fn}.tsv.zip") as z:
        t = pd.read_csv(z.open(f"{fn}.tsv"), sep="\t")
    t = t[t.Tissue.isin(["heart muscle", "skeletal muscle"])].pivot_table(index="Gene", columns="Tissue", values="nTPM")
    tables[key] = t.rename(columns={"heart muscle": "heart", "skeletal muscle": "skm"})[["heart", "skm"]]
    rows.append(dict(dataset=key, species="Homo_sapiens", source=f"HPA v26 {fn}", n_heart=np.nan, n_skm=np.nan, unit="nTPM"))

for key, t in tables.items():
    t.index.name = "gene"
    t.sort_index().to_csv(TAB / f"{key}.tsv", sep="\t")

# ITGB6 per dataset (the recount3 GTEx table is written by step 01)
tables["GTEx_recount3"] = pd.read_csv(TAB / "GTEx_recount3.tsv", sep="\t", index_col=0)
r3 = pd.read_csv(RES / "gtex_recount3_itgb6.tsv", sep="\t").iloc[0]
rows.append(dict(dataset="GTEx_recount3", species="Homo_sapiens", source="GTEx v8 (recount3)", n_heart=int(r3.n_lv),
                 n_skm=int(r3.n_skm), unit="TPM"))
by = pd.DataFrame(rows)
by["heart"] = [tables[k].loc[ITGB6, "heart"] for k in by.dataset]
by["skm"] = [tables[k].loc[ITGB6, "skm"] for k in by.dataset]
by["ratio_heart_skm"] = (by.heart + 0.01) / (by.skm + 0.01)
by.sort_values(["species", "dataset"]).to_csv(RES / "itgb6_by_dataset.tsv", sep="\t", index=False)
log(by[["dataset", "heart", "skm", "ratio_heart_skm"]].to_string(index=False))

# Calibration: MYH7/MYH6 in heart (human and macaque ventricles are MYH7-rich, mouse and rat MYH6-rich). The HPA tables
# are left out because their heart muscle values pool atrium (MYH6-rich) with ventricle.
ctrl = []
for key in [k for k in by.dataset if not k.startswith("HPA")]:
    t = tables[key]
    h7, h6 = t.heart.get(GENES["MYH7"], np.nan), t.heart.get(GENES["MYH6"], np.nan)
    ctrl.append(dict(dataset=key, species=by.set_index("dataset").species[key], MYH7_heart=h7, MYH6_heart=h6,
                     MYH7_over_MYH6=(h7 + 0.1) / (h6 + 0.1)))
pd.DataFrame(ctrl).sort_values(["species", "dataset"]).to_csv(RES / "controls.tsv", sep="\t", index=False)

# Same experiment, same laboratory: mouse heart ITGB6 against rat or macaque heart ITGB6
ws = []
for exp in ["GSE41637", "ERP104395", "SRP410543", "SRP266207"]:
    mo = tables[f"Mus_musculus_{exp}"].loc[ITGB6]
    for sp in ["Rattus_norvegicus", "Macaca_mulatta", "Macaca_fascicularis"]:
        if f"{sp}_{exp}" not in tables:
            continue
        o = tables[f"{sp}_{exp}"].loc[ITGB6]
        ws.append(dict(experiment=exp, other=sp, mouse_heart=mo.heart, other_heart=o.heart, heart_fold=mo.heart / o.heart,
                       mouse_ratio=(mo.heart + 0.01) / (mo.skm + 0.01), other_ratio=(o.heart + 0.01) / (o.skm + 0.01)))
ws = pd.DataFrame(ws)
ws["ratio_fold"] = ws.mouse_ratio / ws.other_ratio
ws.to_csv(RES / "within_study.tsv", sep="\t", index=False)
log(ws.round(3).to_string(index=False))
