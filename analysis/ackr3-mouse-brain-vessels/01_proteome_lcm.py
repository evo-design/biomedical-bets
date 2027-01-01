"""ACKR3 in isolated brain microvessels: protein (Kumabe et al. 2025) and laser-captured RNA (Song et al. 2020).

Protein: Additional file 2 of Kumabe et al. gives normalized intensities (fraction of total intensity; shown here in
parts per million, ppm) for human, mouse, and cynomolgus monkey brain microvessels (BMVs), whole brain, and cultured
endothelial cells (sheets S2 to S4), and one row per ortholog group with all three species side by side (S5). A protein
counts as detected in a sample when its intensity is above zero. Background: among ortholog rows (unique human symbol)
detected in all 3 mouse and no human microvessel samples, how many are at least as abundant in mouse as ACKR3.

RNA: Supplementary Table 2 of Song et al. gives TPM for three laser-captured microvessel samples and three whole-brain
samples per species.

    python3 analysis/ackr3-mouse-brain-vessels/01_proteome_lcm.py
"""
import numpy as np
import openpyxl
import pandas as pd

from common import GENE, IN, log, write

PROT_GENES = ["ACKR3", "CXCL12", "CXCR4", "CLDN5", "PECAM1", "PDGFRB", "ACTA2"]
wb = openpyxl.load_workbook(IN / "supp" / "12987_2025_650_MOESM2_ESM.xlsx", read_only=True, data_only=True)


def sheet(name, hdr_row):
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [str(h) if h is not None else f"c{i}" for i, h in enumerate(rows[hdr_row])]
    return pd.DataFrame(rows[hdr_row + 1:], columns=hdr)


S2, S3, S4 = sheet("S2", 2), sheet("S3", 2), sheet("S4", 2)
groups = {
    "human": (S2, {"BMV": ["BMVs_1", "BMVs_2", "BMVs_3"], "brain": ["Brain_1", "Brain_2", "Brain_3"],
                   "prBME": ["prBME_1", "prBME_2", "prBME_3"], "hCMEC_D3": ["hCMEC/D3_1", "hCMEC/D3_2", "hCMEC/D3_3"],
                   "HBMEC_cib": ["HBMEC/cib_1", "HBMEC/cib_2", "HBMEC/cib_3"], "HUVEC": ["HUVEC_1", "HUVEC_2", "HUVEC_3"]}),
    "mouse": (S3, {"BMV": ["BMVs_1", "BMVs_2", "BMVs_3"], "brain": ["Brain_1", "Brain_2", "Brain_3"],
                   "MBEC4": ["MBEC4_1", "MBEC4_2", "MBEC4_3"]}),
    "monkey": (S4, {"BMV": [f"BMVs_{i}" for i in range(1, 6)], "brain": [f"Brain_{i}" for i in range(1, 6)]}),
}
rows = []
for species, (df, cols) in groups.items():
    sym = df["Gene"].astype(str).str.upper()
    for g in PROT_GENES:
        sub = df[sym == g]
        for grp, cc in cols.items():
            if len(sub):
                v = sub[cc].apply(pd.to_numeric, errors="coerce").fillna(0).sum(axis=0).values * 1e6  # sum isoform rows
            else:
                v = np.zeros(len(cc))
            rows.append(dict(species=species, gene=g, group=grp, in_sheet=bool(len(sub)), n=len(cc),
                             detected=int((v > 0).sum()), median_ppm=float(np.median(v)),
                             values_ppm=";".join(f"{x:.4f}" for x in v)))
write(pd.DataFrame(rows), "proteome_by_sheet.tsv")

# ---- S5: one row per ortholog group, three species side by side ----
rows5 = list(wb["S5"].iter_rows(values_only=True))
hdr = rows5[3]
S5 = pd.DataFrame(rows5[4:], columns=[f"c{i}" for i in range(len(hdr))])
# column blocks from the two header rows: human 6-23, mouse 24-32, monkey 33-42
assert hdr[15] == "BMVs_1" and hdr[24] == "BMVs_1" and hdr[33] == "BMVs_1" and rows5[2][24] == "Mouse"
blocks = {"human": list(range(15, 18)), "mouse": list(range(24, 27)), "monkey": list(range(33, 38))}
S5["H"] = S5["c0"].astype(str).str.upper()
for sp_, cols in blocks.items():
    v = S5[[f"c{i}" for i in cols]].apply(pd.to_numeric, errors="coerce").fillna(0) * 1e6
    S5[f"det_{sp_}"] = (v > 0).sum(axis=1).values
    S5[f"med_{sp_}"] = v.median(axis=1).values
r = S5[S5.H == GENE].iloc[0]
u = S5[~S5.H.duplicated(keep=False)]
pat = u[(u.det_mouse == 3) & (u.det_human == 0)]
bg = pd.DataFrame([dict(gene=GENE, det_human=int(r.det_human), det_mouse=int(r.det_mouse), det_monkey=int(r.det_monkey),
                        med_mouse_ppm=float(r.med_mouse), n_rows=len(u), n_mouse3=int((u.det_mouse == 3).sum()),
                        n_mouse3_human0=len(pat), n_mouse3_human0_monkey0=int((pat.det_monkey == 0).sum()),
                        # counts ACKR3 itself (it is in pat), so this is ACKR3's abundance rank within pat
                        n_mouse3_human0_as_abundant=int((pat.med_mouse >= r.med_mouse).sum()))])
write(bg, "proteome_s5_background.tsv")
log(bg.T.to_string())

# ---- LCM microvessel RNA (TPM) ----
wb2 = openpyxl.load_workbook(IN / "supp" / "41598_2020_69096_MOESM2_ESM.xlsx", read_only=True, data_only=True)
lrows = []
for sp_, sh in (("human", "Human-TPM"), ("mouse", "Mouse-TPM")):
    rr = list(wb2[sh].iter_rows(values_only=True))
    h0 = [i for i, x in enumerate(rr[:3]) if x[1] == "Microvessels 1"][0]  # header row (a title row may precede it)
    assert rr[h0][4] == "Whole brain 1"
    df = pd.DataFrame(rr[h0 + 1:], columns=["gene", "v1", "v2", "v3", "wb1", "wb2", "wb3"])
    df["G"] = df.gene.astype(str).str.upper()
    for g in PROT_GENES:
        sub = df[df.G == g]
        if not len(sub):
            continue
        v = sub[["v1", "v2", "v3"]].astype(float).values[0]
        w = sub[["wb1", "wb2", "wb3"]].astype(float).values[0]
        lrows.append(dict(species=sp_, gene=g, vessel_tpm=";".join(f"{x:.4f}" for x in v), vessel_median=float(np.median(v)),
                          brain_tpm=";".join(f"{x:.4f}" for x in w), brain_median=float(np.median(w))))
lcm = pd.DataFrame(lrows)
write(lcm, "lcm_tpm.tsv")
log(lcm[lcm.gene == GENE].to_string())
