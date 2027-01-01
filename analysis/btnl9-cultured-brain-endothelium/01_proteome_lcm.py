"""BTNL9 protein in intact human brain microvessels and cultured endothelial cells (Kumabe et al. 2025), and BTNL9 RNA
in laser-captured human and mouse brain microvessels (Song et al. 2020).

Proteome: Additional file 2, sheet S5 (ortholog table). Values are each protein's share of the sample's total intensity;
multiplied by 1e6 they are parts per million (ppm). Human samples: whole brain (3), brain microvessels (BMV, 3), and
cultured cells, three replicates each of primary brain microvascular endothelial cells (prBME), HBMEC/ciB, hCMEC/D3,
and HUVEC. Mouse BMV (3) and cynomolgus monkey BMV (5) are reported for context.

Background: among proteins detected in all three human BMV samples (one row per human gene), the share detected in none
of the 12 culture samples, and the same count for three marker panels (common.PANELS; "lost" means detected in at least
2 of 3 BMV and 0 of 12 cultures).

    python3 analysis/btnl9-cultured-brain-endothelium/01_proteome_lcm.py
"""
import numpy as np
import pandas as pd

from common import CONTROLS, GENE, IN, PANELS, log, write

XL = IN / "supp" / "12987_2025_650_MOESM2_ESM.xlsx"
COLS = ["hgene", "hacc", "hprot", "mgene", "macc", "mprot",
        "hBrain_1", "hBrain_2", "hBrain_3", "hcib_1", "hcib_2", "hcib_3", "hcm_1", "hcm_2", "hcm_3",
        "hBMV_1", "hBMV_2", "hBMV_3", "huv_1", "huv_2", "huv_3", "hp_1", "hp_2", "hp_3",
        "mBMV_1", "mBMV_2", "mBMV_3", "mbec4_1", "mbec4_2", "mbec4_3", "mBrain_1", "mBrain_2", "mBrain_3",
        "kBMV_1", "kBMV_2", "kBMV_3", "kBMV_4", "kBMV_5", "kBrain_1", "kBrain_2", "kBrain_3", "kBrain_4", "kBrain_5"]
EXPECT = ["Human Gene", "Human Uniprot accession number", "Human Protein", "Mouse Gene",
          "Mouse Uniprot accession number", "Mouse Protein", "Brain_1", "Brain_2", "Brain_3", "HBMEC/cib_1",
          "HBMEC/cib_2", "HBMEC/cib_3", "hCMEC/D3_1", "hCMEC/D3_2", "hCMEC/D3_3", "BMVs_1", "BMVs_2", "BMVs_3",
          "HUVEC_1", "HUVEC_2", "HUVEC_3", "prBME_1", "prBME_2", "prBME_3"]
GROUP = {"hBrain": "human whole brain", "hBMV": "human brain microvessels", "hp": "primary brain EC (prBME)",
         "hcib": "HBMEC/ciB", "hcm": "hCMEC/D3", "huv": "HUVEC", "mBMV": "mouse brain microvessels",
         "kBMV": "monkey brain microvessels"}

hdr = pd.read_excel(XL, sheet_name="S5", header=None, skiprows=3, nrows=1).iloc[0, :len(EXPECT)].tolist()
assert hdr == EXPECT, hdr
s5 = pd.read_excel(XL, sheet_name="S5", header=None, skiprows=4).iloc[:, :len(COLS)]
s5.columns = COLS
num = COLS[6:]
s5[num] = s5[num].apply(pd.to_numeric, errors="coerce").fillna(0) * 1e6
BMV = ["hBMV_1", "hBMV_2", "hBMV_3"]
BRAIN_CULT = [c for c in num if c.split("_")[0] in ("hp", "hcib", "hcm")]
CULT = BRAIN_CULT + ["huv_1", "huv_2", "huv_3"]
assert len(BRAIN_CULT) == 9 and len(CULT) == 12
log("S5 rows", len(s5))

# ---- per-sample values for BTNL9 and the two detection controls ----
rows = []
for g in [GENE] + CONTROLS:
    r = s5[s5.hgene == g]
    assert len(r) == 1, (g, len(r))
    r = r.iloc[0]
    for c in num:
        grp = c.rsplit("_", 1)[0]
        if grp in GROUP:
            rows.append(dict(gene=g, group=grp, label=GROUP[grp], sample=c, ppm=float(r[c])))
samples = pd.DataFrame(rows)
write(samples, "proteome_samples.tsv")

summ = []
for g, df in samples.groupby("gene", sort=False):
    v = df.set_index("sample").ppm
    summ.append(dict(gene=g, bmv_detected=int((v[BMV] > 0).sum()), bmv_median=float(v[BMV].median()),
                     brain_culture_detected=int((v[BRAIN_CULT] > 0).sum()),
                     culture_detected=int((v[CULT] > 0).sum()), n_brain_culture=len(BRAIN_CULT), n_culture=len(CULT),
                     brain_detected=int((v[["hBrain_1", "hBrain_2", "hBrain_3"]] > 0).sum()),
                     mouse_bmv_detected=int((v[["mBMV_1", "mBMV_2", "mBMV_3"]] > 0).sum()),
                     monkey_bmv_detected=int((v[[f"kBMV_{i}" for i in range(1, 6)]] > 0).sum())))
summ = pd.DataFrame(summ)
write(summ, "proteome_summary.tsv")
log(summ.to_string())

# ---- background: proteins in all three BMV samples that no culture sample shows ----
u = s5.drop_duplicates("hgene").copy()
u["bmv_det"] = (u[BMV] > 0).sum(axis=1)
u["cult_det"] = (u[CULT] > 0).sum(axis=1)
u["bmv_median"] = u[BMV].median(axis=1)
det3 = u[u.bmv_det == 3]
lost = det3[det3.cult_det == 0].sort_values("bmv_median", ascending=False).reset_index(drop=True)
rank = int(lost.index[lost.hgene == GENE][0]) + 1
bg = pd.DataFrame([dict(n_bmv_3of3=len(det3), n_lost_0of12=len(lost), frac_lost=len(lost) / len(det3),
                        btnl9_rank_by_bmv_median=rank)])
write(bg, "proteome_background.tsv")
write(lost[["hgene", "bmv_median"] + BMV], "proteome_lost_in_culture.tsv")
log(bg.to_string())

prow = []
for name, genes in PANELS.items():
    for g in genes:
        r = u[u.hgene == g]
        if not len(r):
            prow.append(dict(panel=name, gene=g, in_table=False))
            continue
        r = r.iloc[0]
        prow.append(dict(panel=name, gene=g, in_table=True, bmv_detected=int(r.bmv_det), bmv_median=float(r.bmv_median),
                         culture_detected=int(r.cult_det), culture_median=float(np.median(r[CULT].values)),
                         lost=bool(r.bmv_det >= 2 and r.cult_det == 0)))
panel = pd.DataFrame(prow)
write(panel, "proteome_panels.tsv")
for name, df in panel.groupby("panel", sort=False):
    d = df[df.in_table & (df.bmv_detected >= 2)]
    log(f"protein panel {name}: in table {int(df.in_table.sum())}/{len(df)}; BMV>=2/3 {len(d)}; lost {int(d.lost.sum())}",
        d[d.lost].gene.tolist())

# ---- laser-captured microvessel RNA (TPM): first three columns microvessels, next three whole brain ----
XS = IN / "supp" / "41598_2020_69096_MOESM2_ESM.xlsx"
lrows = []
for species, sym in [("human", "BTNL9"), ("mouse", "Btnl9")]:
    sheet = f"{species.capitalize()}-TPM"
    raw = pd.read_excel(XS, sheet_name=sheet, header=None)
    h = next(i for i in range(3) if raw.iloc[i, 1] == "Microvessels 1")  # header row (a title row may precede it)
    assert raw.iloc[h, 4] == "Whole brain 1"
    t = raw.iloc[h + 1:].reset_index(drop=True)
    t.columns = ["gene"] + [str(x) for x in raw.iloc[h, 1:]]
    r = t[t.iloc[:, 0].astype(str) == sym]
    assert len(r) == 1, (sheet, len(r))
    v = r.iloc[0, 1:7].astype(float).values
    for i, x in enumerate(v):
        lrows.append(dict(species=species, gene=sym, sample=t.columns[i + 1],
                          tissue="microvessel" if i < 3 else "whole brain", tpm=float(x)))
lcm = pd.DataFrame(lrows)
write(lcm, "lcm_tpm.tsv")
log(lcm.to_string())
