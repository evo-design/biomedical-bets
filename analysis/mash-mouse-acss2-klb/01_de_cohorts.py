"""Compute per-gene differential expression for 8 human MASH cohorts (6 discovery + 2 independent),
10 mouse MASH datasets (7 discovery + 3 extra), and 2 mouse diet-composition chow controls.

Writes per-dataset gzipped DE tables to DATA/mash-mouse-acss2-klb/work/ and a dataset metadata
summary to analysis/mash-mouse-acss2-klb/results/datasets.tsv.
"""
import gzip
import io
import re
import tarfile

import numpy as np
import pandas as pd

from common import (
    DL,
    RES,
    collapse_sum,
    load_gene_maps,
    log2cpm,
    parse_series_meta,
    parse_series_values,
    run_de,
)


def main():
    G = DL / "geo"
    M = DL / "mouse"
    h_ent, h_ens, _, m_ens = load_gene_maps()
    ds_rows = []

    def record(species, group, name, gse, contrast, diet_type, out):
        ds_rows.append(dict(
            species=species, group=group, name=name, gse=gse,
            contrast=contrast, diet_type=diet_type,
            n_case=int(out["n_case"].iloc[0]),
            n_ctrl=int(out["n_ctrl"].iloc[0]),
            n_genes=int(len(out)),
        ))
        print(f"[OK] {species}:{name} ({gse}) case={int(out['n_case'].iloc[0])} ctrl={int(out['n_ctrl'].iloc[0])} genes={len(out)}", flush=True)

    # ================= HUMAN DISCOVERY COHORTS (6) =================
    # 1. GSE135251
    m = parse_series_meta(G / "GSE135251_series_matrix.txt.gz")
    cols = {}
    with tarfile.open(G / "GSE135251_RAW.tar") as tf:
        for mem in sorted(tf.getmembers(), key=lambda x: x.name):
            if not mem.isfile():
                continue
            gsm = mem.name.split("_")[0]
            s = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(mem).read())), sep="\t", header=None, index_col=0)[1]
            cols[gsm] = s[~s.index.str.startswith("__")]
    cnt = pd.DataFrame(cols)
    cnt.index = [h_ens.get(str(i).split(".")[0]) for i in cnt.index]
    e = log2cpm(collapse_sum(cnt))
    grp = dict(zip(m["geo_accession"], m["group in paper"]))
    case = [c for c in e.columns if str(grp.get(c, "")).startswith("NASH")]
    ctrl = [c for c in e.columns if grp.get(c) in ("control", "NAFL")]
    out = run_de(e, case, ctrl, "human", "GSE135251")
    record("human", "discovery", "GSE135251", "GSE135251", "NASH vs control+NAFL", "human", out)

    # 2. GSE126848
    m = parse_series_meta(G / "GSE126848_series_matrix.txt.gz")
    cnt = pd.read_csv(G / "GSE126848_Gene_counts_raw.txt.gz", sep="\t", index_col=0)
    cnt.columns = [str(c).lstrip("0") for c in cnt.columns]
    cnt.index = [h_ens.get(str(i).split(".")[0]) for i in cnt.index]
    e = log2cpm(collapse_sum(cnt))
    d2 = dict(zip(m["description"].astype(str).str.lstrip("0"), m["disease"]))
    case = [c for c in e.columns if d2.get(c) == "NASH"]
    ctrl = [c for c in e.columns if d2.get(c) in ("healthy", "obese")]
    out = run_de(e, case, ctrl, "human", "GSE126848")
    record("human", "discovery", "GSE126848", "GSE126848", "NASH vs healthy+obese", "human", out)

    # 3. GSE48452 (Affymetrix HuGene 1.1 ST, log2 intensities)
    m = parse_series_meta(G / "GSE48452_series_matrix.txt.gz")
    arr = parse_series_values(G / "GSE48452_series_matrix.txt.gz")
    with gzip.open(G / "GPL11532.annot.gz", "rt", errors="replace") as fh:
        txt = fh.read()
    start = txt.index("!platform_table_begin") + len("!platform_table_begin\n")
    end = txt.index("!platform_table_end")
    ann = pd.read_csv(io.StringIO(txt[start:end]), sep="\t", dtype=str)
    pm = dict(zip(ann["ID"].astype(str), ann["Gene symbol"]))
    arr.index = [pm.get(str(i)) for i in arr.index]
    arr = arr[[isinstance(i, str) and "///" not in i and i != "" for i in arr.index]]
    arr = arr.groupby(level=0).mean()
    grp = dict(zip(m["geo_accession"], m["group"]))
    bs = dict(zip(m["geo_accession"], m["bariatric surgery"]))
    case = [c for c in arr.columns if grp.get(c) == "Nash" and bs.get(c) != "after surgery"]
    ctrl = [c for c in arr.columns if grp.get(c) in ("Control", "Healthy obese") and bs.get(c) != "after surgery"]
    out = run_de(arr, case, ctrl, "human", "GSE48452")
    record("human", "discovery", "GSE48452", "GSE48452", "NASH vs control+obese (pre-surgery)", "human", out)

    # 4. GSE167523
    cnt = pd.read_csv(G / "GSE167523_Raw_gene_counts_matrix.txt.gz", sep="\t", index_col=0)
    ph = pd.read_excel(G / "GSE167523_Sample_phenotype_correspondence.xlsx")
    ph.columns = [str(c).strip() for c in ph.columns]
    lab = {f"NAFLD{int(s):02d}": v for s, v in zip(ph["Sample ID"], ph["NAFL/NASH"])}
    e = log2cpm(collapse_sum(cnt))
    case = [c for c in e.columns if lab.get(c) == "NASH"]
    ctrl = [c for c in e.columns if lab.get(c) == "NAFL"]
    out = run_de(e, case, ctrl, "human", "GSE167523")
    record("human", "discovery", "GSE167523", "GSE167523", "NASH vs NAFL", "human", out)

    # 5. GSE130970
    m = parse_series_meta(G / "GSE130970_series_matrix.txt.gz")
    cnt = pd.read_csv(G / "GSE130970_all_sample_salmon_tximport_counts_entrez_gene_ID.csv.gz", index_col=0)
    cnt.index = [h_ent.get(str(i)) for i in cnt.index]
    e = log2cpm(collapse_sum(cnt))
    nas = dict(zip(m["title"], pd.to_numeric(m["nafld activity score"], errors="coerce")))
    fib = dict(zip(m["title"], pd.to_numeric(m["fibrosis stage"], errors="coerce")))
    case = [c for c in e.columns if (nas.get(c, -1) >= 4) or (fib.get(c, -1) >= 2)]
    ctrl = [c for c in e.columns if (nas.get(c, 99) <= 2) and (fib.get(c, 99) == 0)]
    out = run_de(e, case, ctrl, "human", "GSE130970")
    record("human", "discovery", "GSE130970", "GSE130970", "NAS>=4 or F>=2 vs NAS<=2 & F0", "human", out)

    # 6. GSE193066 (first biopsy per patient)
    m = parse_series_meta(G / "GSE193066_series_matrix.txt.gz")
    gct = pd.read_csv(G / "GSE193066_NAFLD.HUn106.gct.gz", sep="\t", skiprows=2)
    gct = gct.drop(columns=["gene_id"]).set_index("gene_name")
    gct = gct.loc[:, ~gct.columns.str.startswith("Unnamed")]
    e = np.log2(collapse_sum(gct).clip(lower=0) + 1.0)
    fb = {}
    for t, b, f_ in zip(m["title"], m["biopsy"], m["fibrosis stage"]):
        if "1st" in str(b):
            fb[t] = float(f_)
            fb[re.sub(r"_1$", "", t)] = float(f_)
    colkey = {c: fb.get(c, fb.get(re.sub(r"_1$", "", c))) for c in e.columns}
    case = [c for c in e.columns if colkey[c] is not None and colkey[c] >= 2]
    ctrl = [c for c in e.columns if colkey[c] is not None and colkey[c] <= 1]
    out = run_de(e, case, ctrl, "human", "GSE193066")
    record("human", "discovery", "GSE193066", "GSE193066", "F>=2 vs F<=1 (1st biopsy)", "human", out)

    # ================= HUMAN INDEPENDENT COHORTS (2) =================
    # 7. GSE162694
    m = parse_series_meta(G / "GSE162694_series_matrix.txt.gz")
    cnt = pd.read_csv(G / "GSE162694_raw_counts.csv.gz", index_col=0)
    cnt.index = [h_ens.get(str(i).split(".")[0]) for i in cnt.index]
    e = log2cpm(collapse_sum(cnt))
    st = {t.split(" ")[-1]: s for t, s in zip(m["title"], m["fibrosis stage"])}
    case = [c for c in e.columns if st.get(c) in ("2", "3", "4")]
    ctrl = [c for c in e.columns if st.get(c) == "normal liver histology"]
    out = run_de(e, case, ctrl, "human", "GSE162694_indep")
    record("human", "independent", "GSE162694_indep", "GSE162694", "F2-4 vs normal histology", "human", out)

    # 8. GSE213621
    m = parse_series_meta(G / "GSE213621_series_matrix.txt.gz")
    fp = pd.read_csv(G / "GSE213621_FPKMs_allsamples.txt.gz", sep="\t", index_col=0)
    e = np.log2(collapse_sum(fp).clip(lower=0) + 1.0)
    fs = {"Sample_" + t.split(" ")[-1]: s for t, s in zip(m["title"], m["fibrotic stage"])}
    case = [c for c in e.columns if fs.get(c) in ("F2", "F3F4")]
    ctrl = [c for c in e.columns if fs.get(c) == "Control"]
    out = run_de(e, case, ctrl, "human", "GSE213621_indep")
    record("human", "independent", "GSE213621_indep", "GSE213621", "F2-4 vs control", "human", out)

    # ================= MOUSE DISCOVERY MASH MODELS (7) =================
    def mouse_lib_counts(path, gse):
        m_ = parse_series_meta(M / f"{gse}_series_matrix.txt.gz")
        cnt_ = pd.read_csv(path, sep="\t", index_col=0)
        cnt_.columns = [str(c) for c in cnt_.columns]
        cnt_.index = [m_ens.get(str(i).split(".")[0]) for i in cnt_.index]
        e_ = log2cpm(collapse_sum(cnt_))
        lib = {
            str(d).replace("Library name:", "").strip(): tr
            for d, tr in zip(m_["description"], m_["treatment"])
        }
        return e_, lib

    # 1. GAN-1 (GSE301751)
    e, lib = mouse_lib_counts(M / "GSE301751_counts.txt.gz", "GSE301751")
    out = run_de(
        e,
        [c for c in e.columns if lib.get(c) == "DIO-MASH Vehicle"],
        [c for c in e.columns if lib.get(c) == "Chow Vehicle"],
        "mouse", "GSE301751_GAN1",
    )
    record("mouse", "mash_discovery", "GSE301751_GAN1", "GSE301751", "GAN diet vehicle vs chow", "cholesterol", out)

    # 2. GAN-2 (GSE310507)
    e, lib = mouse_lib_counts(M / "GSE310507_counts.txt.gz", "GSE310507")
    out = run_de(
        e,
        [c for c in e.columns if lib.get(c) == "Vehicle"],
        [c for c in e.columns if lib.get(c) == "Lean chow vehicle"],
        "mouse", "GSE310507_GAN2",
    )
    record("mouse", "mash_discovery", "GSE310507_GAN2", "GSE310507", "GAN diet vehicle vs lean chow", "cholesterol", out)

    # 3. Diet NASH (GSE119340)
    d = pd.read_csv(M / "GSE119340_DESeq2_NASH_RNA_seq.csv.gz", index_col=0)
    e = np.log2(collapse_sum(d[["chow1", "chow2", "chow3", "nash1", "nash2", "nash3"]]).clip(lower=0) + 1.0)
    out = run_de(e, ["nash1", "nash2", "nash3"], ["chow1", "chow2", "chow3"], "mouse", "GSE119340_dietNASH")
    record("mouse", "mash_discovery", "GSE119340_dietNASH", "GSE119340", "AMLN-type NASH diet (D09100301) vs chow", "cholesterol", out)

    # 4. CDAHFD (GSE120977)
    d = pd.read_csv(M / "GSE120977_Gene-fpkm-table.txt.gz", sep="\t")
    d = d.set_index("gene_name")[[f"HFWT{i}" for i in range(1, 6)] + [f"NDWT{i}" for i in range(1, 6)]]
    e = np.log2(collapse_sum(d).clip(lower=0) + 1.0)
    out = run_de(e, [f"HFWT{i}" for i in range(1, 6)], [f"NDWT{i}" for i in range(1, 6)], "mouse", "GSE120977_CDAHFD")
    record("mouse", "mash_discovery", "GSE120977_CDAHFD", "GSE120977", "CDAHFD vs normal diet (WT)", "no_cholesterol", out)

    # 5. MCD (GSE156918)
    d = pd.read_csv(M / "GSE156918_raw_gene_counts_matrix.txt.gz", sep="\t")
    d = d.set_index("Symbol").drop(columns=["Gene"])
    e = log2cpm(collapse_sum(d))
    out = run_de(
        e,
        [c for c in e.columns if c.startswith("Cre MCD")],
        [c for c in e.columns if c.startswith("Cre Chow")],
        "mouse", "GSE156918_MCD",
    )
    record("mouse", "mash_discovery", "GSE156918_MCD", "GSE156918", "MCD vs chow (Cre control)", "no_cholesterol", out)

    # 6. HFHS (GSE275176)
    d = pd.read_csv(M / "GSE275176_tRNAseq_CC042_M-F_20-40-60wks_gene-counts.txt.gz", sep="\t")
    d = d.drop(columns=[d.columns[0]]).set_index("Sample name")
    e = log2cpm(collapse_sum(d))
    out = run_de(
        e,
        [c for c in e.columns if "HFHS" in c],
        [c for c in e.columns if "Control" in c],
        "mouse", "GSE275176_HFHS",
    )
    record("mouse", "mash_discovery", "GSE275176_HFHS", "GSE275176", "HFHS vs control (CC042)", "low_cholesterol", out)

    # 7. Western diet + CCl4 (GSE99010; each sample is a pool of 4 livers, at 12 and 24 weeks)
    # The MASH model is Western diet plus CCl4 against normal diet plus oil. The normal-diet CCl4 and Western-diet oil
    # arms are analyzed separately (group "gse99010_arm") to show how injury and diet each move the focal genes; they
    # enter no meta-analysis.
    d = pd.read_csv(M / "GSE99010_normalized_expression.txt.gz", sep="\t", index_col=0)
    e = np.log2(collapse_sum(d).clip(lower=0) + 1.0)
    nd_oil = ["ND_oil_12wk", "ND_oil_24wk"]
    out = run_de(e, ["WD_CCl4_12wk", "WD_CCl4_24wk"], nd_oil, "mouse", "GSE99010_WD_CCl4")
    record("mouse", "mash_discovery", "GSE99010_WD_CCl4", "GSE99010", "WD+CCl4 vs ND+oil", "cholesterol", out)
    out = run_de(e, ["ND_CCl4_12wk", "ND_CCl4_24wk"], nd_oil, "mouse", "GSE99010_ND_CCl4_arm")
    record("mouse", "gse99010_arm", "GSE99010_ND_CCl4_arm", "GSE99010", "ND+CCl4 vs ND+oil", "no_cholesterol", out)
    out = run_de(e, ["WD_oil_12wk", "WD_oil_24wk"], nd_oil, "mouse", "GSE99010_WD_oil_arm")
    record("mouse", "gse99010_arm", "GSE99010_WD_oil_arm", "GSE99010", "WD+oil vs ND+oil", "cholesterol", out)

    # ================= MOUSE EXTRA MASH MODELS (3 -> total 10 MASH datasets) =================
    # 8. AMLN DIO-NASH (GSE256063)
    m = parse_series_meta(M / "GSE256063_series_matrix.txt.gz")
    d = pd.read_csv(M / "GSE256063_gene_counts_matrix.txt.gz", sep="\t")
    d = d.drop(columns=["ens_id"]).set_index("gene_symbol")
    d.columns = [str(c) for c in d.columns]
    e = log2cpm(collapse_sum(d))
    tr = dict(zip(m["description"].astype(str), m["treatment"]))
    out = run_de(
        e,
        [c for c in e.columns if tr.get(c) == "NASHVehicle"],
        [c for c in e.columns if tr.get(c) == "ChowVehicle"],
        "mouse", "GSE256063_AMLN",
    )
    record("mouse", "mash_extra", "GSE256063_AMLN", "GSE256063", "AMLN vehicle vs chow", "cholesterol", out)

    # 9 & 10. GAN diet at room temperature (TA) and thermoneutrality (TN), wk23 (GSE316023)
    m = parse_series_meta(M / "GSE316023_series_matrix.txt.gz")
    d = pd.read_csv(M / "GSE316023_COUNT_NCOMMS-25-40823-T.csv.gz", index_col=0)
    e = log2cpm(collapse_sum(d))
    info = {
        t: (tr_, h, tp)
        for t, tr_, h, tp in zip(m["title"], m["treatment"], m["housing temperature"], m["timepoint (duration_on_diet)"])
    }
    for h, label in [("TA", "GAN room temp (wk23) vs chow"), ("TN", "GAN thermoneutral (wk23) vs chow")]:
        case = [c for c in e.columns if info.get(c, (None,))[0] == "GAN diet" and info[c][1] == h and info[c][2] == "wk23"]
        ctrl = [c for c in e.columns if info.get(c, (None,))[0] == "Normal Chow" and info[c][1] == h]
        out = run_de(e, case, ctrl, "mouse", f"GSE316023_GAN_{h}_wk23")
        record("mouse", "mash_extra", f"GSE316023_GAN_{h}_wk23", "GSE316023", label, "cholesterol", out)

    # ================= MOUSE DIET-COMPOSITION CONTROLS (GSE110710) =================
    x = pd.read_excel(M / "GSE110710_processed-raw-fpkm.xlsx")
    x["sym"] = [m_ens.get(str(i).split(".")[0]) for i in x["Gene_id"]]
    rc = x.set_index("sym")[[c for c in x.columns if c.endswith("L_readcount")]]
    rc.columns = [c.replace("_readcount", "") for c in rc.columns]
    e = log2cpm(collapse_sum(rc))
    ctrl = [c for c in e.columns if c.startswith("Contr")]
    out_f = run_de(e, [c for c in e.columns if c.startswith("Fruct")], ctrl, "mouse", "GSE110710_fructose")
    record("mouse", "diet_control", "GSE110710_fructose", "GSE110710", "High-fructose vs corn-starch chow", "fructose_chow", out_f)
    out_d = run_de(e, [c for c in e.columns if c.startswith("Dextr")], ctrl, "mouse", "GSE110710_dextrose")
    record("mouse", "diet_control", "GSE110710_dextrose", "GSE110710", "Dextrose vs corn-starch chow", "dextrose_chow", out_d)

    pd.DataFrame(ds_rows).to_csv(RES / "datasets.tsv", sep="\t", index=False)
    print(f"wrote {len(ds_rows)} datasets to results/datasets.tsv", flush=True)


if __name__ == "__main__":
    main()
