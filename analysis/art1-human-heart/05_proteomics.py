"""ART1 protein in public heart and skeletal muscle proteomes of mouse, human, pig, and rat.

Expression Atlas baseline proteomics tables and PaxDb 6.1 abundance files are scanned for ART1 and its paralog ART3, a
GPI-anchored relative that human hearts make at mRNA levels below those of mouse heart Art1 and that therefore serves
as a depth control. Every heart and skeletal muscle set is assigned to a study (each study counts once, however many
copies, regions, chambers, or conditions it has) or excluded with a stated reason, and a study of any species enters
the comparison only when ART3 is detected in it. Writes every column scanned, the per-study table, and the abundance
expected for human heart ART1 if its ratio to ART3 were mouse-like."""
import glob
import os

import numpy as np
import pandas as pd

from common import IN, RES, log

FAMILY = ("ART1", "ART3")
rows = []
for f in sorted(glob.glob(str(IN / "gxa" / "E-PROT-*.tsv"))):
    acc = os.path.basename(f)[:-4]
    df = pd.read_csv(f, sep="\t", comment="#")
    if "Gene Name" not in df.columns:
        raise SystemExit(f"{acc}: not a data table")
    df["GN"] = df["Gene Name"].astype(str).str.upper()
    for c in [c for c in df.columns if c not in ("Gene ID", "Gene Name", "GN")]:
        v = pd.to_numeric(df[c], errors="coerce")
        det = v > 0
        rk = v.where(det).rank(ascending=False) / det.sum()
        rec = dict(source="Expression Atlas", dataset=acc, column=c, n_detected=int(det.sum()))
        for g in FAMILY:
            hit = df.index[df.GN == g]
            val = float(v[hit].sum()) if len(hit) else np.nan
            rec[g] = val if val > 0 else np.nan
            rec[g + "_rankpct"] = float(rk[hit].min()) if len(hit) and val > 0 else np.nan
        rows.append(rec)
for f in sorted(glob.glob(str(IN / "paxdb" / "*.txt"))):
    meta = {}
    with open(f) as fh:
        for line in fh:
            if line.startswith("#") and ":" in line:
                k, v = line[1:].split(":", 1)
                meta[k.strip()] = v.strip()
    df = pd.read_csv(f, sep="\t", comment="#", header=None).iloc[:, :3]
    df.columns = ["gene", "id", "ppm"]
    df["ppm"] = pd.to_numeric(df["ppm"], errors="coerce")
    det = df[df.ppm > 0].copy()
    det["rk"] = det.ppm.rank(ascending=False) / len(det)
    rec = dict(source="PaxDb", dataset=os.path.basename(f)[:-4], column=meta.get("organ", ""), n_detected=len(det))
    for g in FAMILY:
        h = det[det.gene.astype(str).str.upper() == g]
        rec[g] = float(h.ppm.sum()) if len(h) else np.nan
        rec[g + "_rankpct"] = float(h.rk.min()) if len(h) else np.nan
    rows.append(rec)
cols = pd.DataFrame(rows).sort_values(["source", "dataset", "column"]).reset_index(drop=True)
cols.to_csv(RES / "proteomics_columns.tsv", sep="\t", index=False)

# Every heart and skeletal muscle proteome scanned above belongs to one study below or is listed in EXCLUDED with its
# reason; the coverage check that follows stops the script if a heart or muscle set is neither. A study counts once:
# its copies in both resources and all the regions, chambers, runs, or conditions it measured are pooled, so it is
# detected if any of them detects the protein, and its depth is its largest column. A study enters the comparison
# ("included") only if ART3 is detected in it, the same rule for every species and tissue.
# One row per study: (label, species, tissue, role, [(source, dataset, column filter or None)])
STUDIES = [
    ("Huttlin 2010", "Mouse", "Heart", "main", [("Expression Atlas", "E-PROT-79", ["heart"]),
                                                ("Expression Atlas", "E-PROT-13", ["heart"]),
                                                ("PaxDb", "10090-Mouse_heart_Huttlin_cell2010.csv", None)]),
    ("Lau 2016", "Mouse", "Heart", "main", [("PaxDb", "10090-PXD002870_Lau_Sci_Data_2016_mouse_heart_6strains_combined", None)]),
    ("Yan 2022", "Mouse", "Heart", "main", [("PaxDb", "10090-PXD030647_heart", None)]),
    ("Linscheid 2021", "Mouse", "Heart", "main", [("Expression Atlas", "E-PROT-81", None)]),
    ("Linscheid 2019", "Mouse", "Heart", "main", [("Expression Atlas", "E-PROT-85", None)]),
    ("Geiger 2013", "Mouse", "Heart", "main", [("Expression Atlas", "E-PROT-11", ["heart"]),
                                               ("PaxDb", "10090-Heart_geiger_2013", None)]),
    ("Rüdebusch 2017", "Mouse", "Heart", "main", [("PaxDb", "10090-PXD007171_ctrl_ventricle", None)]),
    ("Li 2023", "Mouse", "Heart", "main", [("PaxDb", "10090-PXD044236_control", None)]),
    ("Kruger 2008", "Mouse", "Heart", "main", [("PaxDb", "10090-Mouse_heart_Kruger2008_cell", None)]),
    ("Kislinger 2006", "Mouse", "Heart", "main", [("PaxDb", "10090-mouse_heart_kislinger2006_cell", None)]),
    ("Vascularized organ atlas (E-PROT-15)", "Mouse", "Heart", "main", [("Expression Atlas", "E-PROT-15", ["heart, BALB/c"])]),
    ("Doll 2017", "Human", "Heart", "main", [("Expression Atlas", "E-PROT-45", ["left atrium", "left ventricle", "right atrium",
                                                                                "right ventricle", "atrial septum",
                                                                                "ventricular septum"]),
                                             ("PaxDb", "9606-PXD006675_Doll_Nat_Comm_2017_heart_atrium", None),
                                             ("PaxDb", "9606-PXD006675_Doll_Nat_Comm_2017_heart_ventricle", None)]),
    ("Wang 2019", "Human", "Heart", "main", [("Expression Atlas", "E-PROT-29", ["heart"]),
                                             ("PaxDb", "9606-PXD010154_Wang_Mol_Syst_Bio_2019_human_deep_proteome_Heart", None)]),
    ("Kim 2014", "Human", "Heart", "main", [("Expression Atlas", "E-PROT-1", ["adult, heart"]),
                                            ("PaxDb", "9606-Adult_Heart_Kim_2014_SEQUEST", None)]),
    ("Linscheid 2020", "Human", "Heart", "main", [("Expression Atlas", "E-PROT-62", None)]),
    ("Aortic stenosis 2024", "Human", "Heart", "main", [("Expression Atlas", "E-PROT-141", None)]),
    ("Kline 2008", "Human", "Heart", "main", [("PaxDb", "9606-Human_Heart_Kline2008_JProteomeRes_peptide", None)]),
    ("Li 2020", "Human", "Heart", "main", [("PaxDb", "9606-PXD018678_dia_heart", None)]),
    ("Di Meo 2021", "Human", "Heart", "main", [("PaxDb", "9606-PXD020192_heart", None)]),
    ("Aye 2010", "Human", "Heart", "main", [("PaxDb", "9606-Human_heart_ThinThinAye_MolecularBioSystems2010_APEX", None),
                                            ("PaxDb", "9606-Human_heart_ThinThinAye_MolecularBioSystems2010_combine_MethodABC_I", None)]),
    ("Linscheid 2021 (pig)", "Pig", "Heart", "pig", [("Expression Atlas", "E-PROT-120", None)]),
    ("Pig genome annotation 2024", "Pig", "Heart", "pig", [("Expression Atlas", "E-PROT-114", ["heart"])]),
    ("Multispecies heart 2024", "Pig", "Heart", "pig", [("Expression Atlas", "E-PROT-115", None)]),
    ("GHR-deficient pigs 2023", "Pig", "Heart", "pig", [("Expression Atlas", "E-PROT-126", None)]),
    ("Pig heart and muscle 2023", "Pig", "Heart", "pig", [("Expression Atlas", "E-PROT-131", ["heart"])]),
    ("Aging rat heart (PXD001842)", "Rat", "Heart", "rat", [("Expression Atlas", "E-PROT-91", None),
                                                            ("PaxDb", "10116-CARDIAC_VENTRICLE-integrated", None)]),
    ("Obese rat myocardium (E-PROT-92)", "Rat", "Heart", "rat", [("Expression Atlas", "E-PROT-92", None)]),
    ("ZSF1 rat heart (PXD036259)", "Rat", "Heart", "rat", [("PaxDb", "10116-HEART-integrated", None)]),
    ("Deshmukh 2015", "Mouse", "Skeletal muscle", "control", [("Expression Atlas", "E-PROT-10", ["skeletal muscle tissue"]),
                                                              ("PaxDb", "10090-PXD000288_Deshmukh_Mol_Cell_Proteomics_2015_muscle", None)]),
    ("Bornstein 2023", "Mouse", "Skeletal muscle", "control", [("PaxDb", "10090-PXD035552_muscle", None)]),
    ("Geiger 2013 (muscle)", "Mouse", "Skeletal muscle", "control", [("Expression Atlas", "E-PROT-11", ["skeletal muscle", "diaphragm"]),
                                                                     ("PaxDb", "10090-Muscle_geiger_2013", None)]),
    ("Hingst 2018", "Human", "Skeletal muscle", "control", [("PaxDb", "9606-PXD009196_dda_muscle_exercise", None),
                                                            ("PaxDb", "9606-PXD009196_dia_muscle", None)]),
    ("Di Meo 2021 (muscle)", "Human", "Skeletal muscle", "control", [("PaxDb", "9606-PXD020192_skeletal_muscle", None)]),
    ("Immobilization (E-PROT-151)", "Human", "Skeletal muscle", "control", [("Expression Atlas", "E-PROT-151", None)]),
    ("Pig heart and muscle 2023 (muscle)", "Pig", "Skeletal muscle", "pig", [("Expression Atlas", "E-PROT-131", ["skeletal muscle tissue"])]),
    ("Pig genome annotation 2024 (diaphragm)", "Pig", "Skeletal muscle", "pig", [("Expression Atlas", "E-PROT-114", ["diaphragm"])]),
]
# Heart and muscle sets that are not one study's adult tissue. The two rat integrated sets above are kept because
# each is built from a single study (their weights lines name one PRIDE project).
EXCLUDED = {
    ("PaxDb", "10090-HEART-integrated"): "integrated set pooling several mouse heart studies",
    ("PaxDb", "10090-MUSCLE-integrated"): "integrated set pooling several mouse muscle studies",
    ("PaxDb", "10090-SKELETAL_MUSCLE-integrated"): "integrated set pooling several mouse muscle studies",
    ("PaxDb", "9606-HEART-integrated"): "integrated set pooling several human heart studies",
    ("PaxDb", "9606-SKELETAL_MUSCLE-integrated"): "integrated set pooling several human muscle studies",
    ("PaxDb", "9606-PA_heart_201408"): "PeptideAtlas build pooling many human heart experiments",
    ("PaxDb", "9606-Fetal_Heart_Kim_2014_SEQUEST"): "fetal heart",
    ("Expression Atlas", "E-PROT-1", "fetus, heart"): "fetal heart",
    ("PaxDb", "9606-PXD011919_tissue"): "engineered micro muscles from stem cells",
    ("PaxDb", "9606-PXD025906_nontreated"): "skeletal muscle cells derived from embryonic stem cells",
    ("Expression Atlas", "E-PROT-10", "differentiated myotube"): "cultured myotubes",
}
HEART_OR_MUSCLE = r"heart|ventric|atri|cardiac|septum|sinoatrial|skeletal muscle|diaphragm|myotube"
assigned = set()
for _, _, _, _, parts in STUDIES:
    for src, ds, colf in parts:
        cc = cols[(cols.source == src) & (cols.dataset == ds)].column
        assigned |= {(src, ds, c) for c in (cc if colf is None else colf)}
excl_cols = set()
for k in EXCLUDED:
    cc = cols[(cols.source == k[0]) & (cols.dataset == k[1])].column if len(k) == 2 else [k[2]]
    excl_cols |= {(k[0], k[1], c) for c in cc}
multi = {ds for _, _, _, _, parts in STUDIES for src, ds, colf in parts if colf is not None}
for r in cols.itertuples():
    key = (r.source, r.dataset, r.column)
    if key in assigned or key in excl_cols:
        continue
    if r.source == "PaxDb" or (r.dataset not in multi and r.dataset != "E-PROT-43") or \
            pd.Series([r.column]).str.contains(HEART_OR_MUSCLE, case=False).iloc[0]:
        raise SystemExit(f"heart or muscle set neither in a study nor excluded: {key}")

out = []
for label, sp, tissue, role, parts in STUDIES:
    sub = []
    for src, ds, colf in parts:
        s = cols[(cols.source == src) & (cols.dataset == ds)]
        if colf is not None:
            s = s[s.column.isin(colf)]
        if s.empty or (colf is not None and len(s) != len(colf)):
            raise SystemExit(f"columns missing for {label} ({ds})")
        sub.append(s)
    s = pd.concat(sub)
    px_s = s[s.source == "PaxDb"]
    out.append(dict(study=label, species=sp, tissue=tissue, role=role, datasets=";".join(sorted(set(s.dataset))),
                    n_columns=len(s), max_proteins=int(s.n_detected.max()), art1_detected=bool(s.ART1.notna().any()),
                    n_columns_art1=int(s.ART1.notna().sum()), art3_detected=bool(s.ART3.notna().any()),
                    included=bool(s.ART3.notna().any()),
                    art1_rankpct_best=float(s.ART1_rankpct.min()) if s.ART1.notna().any() else np.nan,
                    art1_ppm=float(px_s.ART1.max()) if px_s.ART1.notna().any() else np.nan))
st = pd.DataFrame(out)
st.to_csv(RES / "proteomics_studies.tsv", sep="\t", index=False)
log(st.drop(columns=["datasets"]).to_string())

# Mouse-like ART1/ART3 ratio applied to the PaxDb integrated human heart set
px = cols[cols.source == "PaxDb"].set_index("dataset")
mouse_sets = ["10090-Mouse_heart_Huttlin_cell2010.csv", "10090-PXD002870_Lau_Sci_Data_2016_mouse_heart_6strains_combined",
              "10090-PXD030647_heart", "10090-HEART-integrated"]
ratios = (px.loc[mouse_sets, "ART1"] / px.loc[mouse_sets, "ART3"]).astype(float)
hint = pd.read_csv(IN / "paxdb" / "9606-HEART-integrated.txt", sep="\t", comment="#", header=None).iloc[:, :3]
hint.columns = ["gene", "id", "ppm"]
art3_h = float(px.loc["9606-HEART-integrated", "ART3"])
lo, hi = float(ratios.min()) * art3_h, float(ratios.max()) * art3_h
exp = dict(mouse_ratio_min=float(ratios.min()), mouse_ratio_max=float(ratios.max()), human_heart_art3_ppm=art3_h,
           expected_ppm_low=lo, expected_ppm_high=hi, n_human_heart_proteins=int((hint.ppm > 0).sum()),
           n_above_expected_low=int((hint.ppm >= lo).sum()), n_above_expected_high=int((hint.ppm >= hi).sum()),
           human_heart_art1_detected=bool(pd.notna(px.loc["9606-HEART-integrated", "ART1"])),
           human_muscle_art1_ppm=float(px.loc["9606-PXD009196_dda_muscle_exercise", "ART1"]),
           human_muscle_integrated_art1_ppm=float(px.loc["9606-SKELETAL_MUSCLE-integrated", "ART1"]),
           mouse_heart_integrated_art1_ppm=float(px.loc["10090-HEART-integrated", "ART1"]),
           n_mouse_heart_integrated=int(px.loc["10090-HEART-integrated", "n_detected"]))
pd.DataFrame([exp]).to_csv(RES / "proteomics_expected_level.tsv", sep="\t", index=False)
hint[hint.ppm > 0][["gene", "ppm"]].sort_values(["ppm", "gene"], ascending=[False, True]).to_csv(
    RES / "paxdb_human_heart_integrated.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
log(pd.Series(exp).to_string())
