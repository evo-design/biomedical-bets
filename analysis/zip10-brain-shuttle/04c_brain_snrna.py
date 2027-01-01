"""Per-gene and per-sample tables for the two human brain vascular single-nucleus data sets.

Yang et al. 2022 (GSE163577; hippocampus and superior frontal cortex; control and Alzheimer's disease) from
03_yang_pb.py, and Garcia et al. 2022 (GSE173731) from 04_garcia_pb.R: cohort 1 (cortex, vessel-enriched and whole
preparations) and cohort 2 (caudate and putamen; control and Huntington's disease, analyzed separately).
Samples with fewer than 20 endothelial nuclei are dropped. Each donor counts once: the remaining samples of one donor
(two brain regions in Yang, caudate and putamen or two preparations in Garcia, vascular and parenchymal preparations in
GSE310554) are summed, and CP10K per donor = summed counts of endothelial nuclei / their summed total UMI x 10,000.
Per gene: median CP10K over donors (primary), CP10K of all endothelial nuclei pooled (alternative), median fraction of
endothelial nuclei with a count, and the median CP10K of non-endothelial nuclei. Per-sample values are also written.
"""
import re

import numpy as np
import pandas as pd

from common import DL, INTER, RES, MIN_EC, SHUTTLES, ZIP10, hgnc, symbol_map, write_tsv, write_json

COUNT_COLS = ["n_ec", "tot_ec", "n_other", "tot_other"]


def per_unit(name, kind, cp, fr, ot, tab):
    """Write the per-sample or per-donor table of the shuttle genes."""
    per = tab.copy()
    for g in [ZIP10] + SHUTTLES:
        per[g] = cp.loc[g].to_numpy()
    per[ZIP10 + "_frac"] = fr.loc[ZIP10].to_numpy()
    per["TFRC_frac"] = fr.loc["TFRC"].to_numpy()
    per[ZIP10 + "_other"] = ot.loc[ZIP10].to_numpy()
    per = per.reset_index()
    write_tsv(per, RES / f"{name}_{kind}_values.tsv", sort=per.columns[0])
    return per


def summarize(name, ec_sum, ec_nex, ot_sum, samples):
    """ec_sum etc.: genes x samples DataFrames (index = HGNC symbol); samples: one row per sample with n_ec,
    tot_ec, n_other, tot_other, and donor."""
    s = samples.set_index("sample")
    if s["donor"].isna().any():
        raise SystemExit(f"{name}: samples without a donor")
    keep = s.index[s["n_ec"] >= MIN_EC]
    sk = s.loc[keep]
    per_unit(name, "samples", ec_sum[keep] / sk["tot_ec"] * 1e4, ec_nex[keep] / sk["n_ec"],
             ot_sum[keep] / sk["tot_other"] * 1e4, sk)
    # One unit per donor: sum the counts and totals of its samples.
    dn = sk["donor"]
    grp = sk.groupby("donor")
    tab = grp[COUNT_COLS].sum()
    tab.insert(0, "n_samples", grp.size())
    meta = [c for c in sk.columns if c not in COUNT_COLS + ["donor"]]
    const = [c for c in meta if (grp[c].nunique(dropna=False) == 1).all()]
    tab = tab.join(grp[const].first())
    tab["samples"] = pd.Series(sk.index, index=sk.index).groupby(dn).agg(lambda x: ",".join(sorted(x)))
    dsum = ec_sum[keep].T.groupby(dn).sum().T[tab.index]
    dnex = ec_nex[keep].T.groupby(dn).sum().T[tab.index]
    dot = ot_sum[keep].T.groupby(dn).sum().T[tab.index]
    cp = dsum / tab["tot_ec"] * 1e4
    fr = dnex / tab["n_ec"]
    ot = dot / tab["tot_other"] * 1e4
    out = pd.DataFrame({"symbol": cp.index,
                        "brain_median": cp.median(axis=1).to_numpy(),
                        "brain_pooled": (ec_sum[keep].sum(axis=1) / sk["tot_ec"].sum() * 1e4).to_numpy(),
                        "brain_frac_median": fr.median(axis=1).to_numpy(),
                        "other_median": ot.median(axis=1).to_numpy()})
    write_tsv(out, RES / f"{name}_genes.tsv", sort="symbol")
    per = per_unit(name, "donors", cp, fr, ot, tab)
    z = out.set_index("symbol")
    return {"n_samples": int(len(keep)), "n_samples_dropped": int(len(s) - len(keep)),
            "n_donors": int(len(tab)), "n_donors_multi_sample": int((tab["n_samples"] > 1).sum()),
            "n_ec_nuclei": int(sk["n_ec"].sum()),
            "zip10_median": float(z.loc[ZIP10, "brain_median"]), "tfrc_median": float(z.loc["TFRC", "brain_median"]),
            "zip10_frac": float(z.loc[ZIP10, "brain_frac_median"]), "tfrc_frac": float(z.loc["TFRC", "brain_frac_median"]),
            "zip10_ec_over_other": float(z.loc[ZIP10, "brain_median"] / z.loc[ZIP10, "other_median"]),
            "zip10_gt_tfrc": int((per[ZIP10] > per["TFRC"]).sum()),
            "zip10_over_tfrc_median_ratio": float((per[ZIP10] / per["TFRC"]).median())}


def yang_donors(samp):
    """Individual of each Yang sample. GEO gives no individual IDs, but each file name carries a brain-bank code
    (GSM4982083_01_10_C, hippocampus; GSM4982100_O1_1OC_Ctx, cortex, with the letter O for zero). The 17 hippocampus
    codes are distinct, and each of the 8 cortex codes matches one of them with the same diagnosis."""
    soft = (DL / "yang" / "GSE163577_samples.soft.txt").read_text()
    files = dict(re.findall(r"suppl/(GSM\d+)_(.+?)_filtered_feature_bc_matrix", soft))
    code = lambda f: re.sub(r"(C|AD)$", "", f.replace("_Ctx", "").replace("O", "0").replace("_", ""))
    d = samp["sample"].map(lambda g: code(files[g]))
    hpc = (samp["brain_region"] == "Hippocampus").to_numpy()
    dx = dict(zip(d[hpc], samp.loc[hpc, "disease"]))
    if d[hpc].duplicated().any() or not d[~hpc].isin(list(dx)).all() \
            or (d[~hpc].map(dx) != samp.loc[~hpc, "disease"]).any():
        raise SystemExit("Yang: cortex samples do not map one-to-one onto hippocampus donors")
    return d


def collapse(df, smap):
    df = df.copy()
    df.index = df.index.map(lambda x: smap.get(x))
    df = df[df.index.notna()]
    return df.groupby(level=0).sum()


def main():
    smap = symbol_map(hgnc())
    n = {}
    # Yang 2022
    ys = pd.read_csv(RES / "yang_samples.tsv", sep="\t")
    sums, nexs, osums = {}, {}, {}
    for gsm in sorted(ys["gsm"].unique()):
        e = pd.read_parquet(INTER / "yang" / f"{gsm}_ec.parquet").set_index("gene")
        o = pd.read_parquet(INTER / "yang" / f"{gsm}_other.parquet").set_index("gene")
        sums[gsm], nexs[gsm], osums[gsm] = e["sum"], e["n_expr"], o["sum"]
    ec_sum, ec_nex, ot_sum = pd.DataFrame(sums), pd.DataFrame(nexs), pd.DataFrame(osums)
    w = ys.pivot(index="gsm", columns="group", values=["n_nuclei", "total_umi"])
    samp = pd.DataFrame({"sample": w.index, "n_ec": w[("n_nuclei", "ec")].to_numpy(),
                         "tot_ec": w[("total_umi", "ec")].to_numpy(), "n_other": w[("n_nuclei", "other")].to_numpy(),
                         "tot_other": w[("total_umi", "other")].to_numpy()})
    meta = ys[ys["group"] == "ec"][["gsm", "title", "disease", "brain_region"]].rename(columns={"gsm": "sample"})
    samp = samp.merge(meta, on="sample")
    samp["donor"] = yang_donors(samp)
    n["yang"] = summarize("yang", ec_sum, ec_nex, ot_sum, samp)
    for d in ("Control", "AD"):
        sub = samp[samp["disease"] == d]
        n[f"yang_{d.lower()}"] = summarize(f"yang_{d.lower()}", ec_sum[sub["sample"]], ec_nex[sub["sample"]],
                                           ot_sum[sub["sample"]], sub)

    # Garcia 2022, two cohorts
    gdir = INTER / "garcia"
    for cohort, tag in (("human", "garcia_c1"), ("humanHD", "garcia_c2")):
        rd = lambda lab, kind: collapse(pd.read_csv(gdir / f"{cohort}_{lab}_{kind}.tsv.gz", sep="\t", index_col=0), smap)
        ec_sum, ec_nex, ot_sum = rd("ec", "sum"), rd("ec", "nexpr"), rd("other", "sum")
        st = pd.read_csv(gdir / f"{cohort}_samples.tsv", sep="\t")
        ec = st[st["group"] == "ec"].set_index("sample")
        ot = st[st["group"] == "other"].set_index("sample")
        samp = pd.DataFrame({"sample": ec.index, "n_ec": ec["n_nuclei"].to_numpy(), "tot_ec": ec["total_umi"].to_numpy(),
                             "n_other": ot.loc[ec.index, "n_nuclei"].to_numpy(),
                             "tot_other": ot.loc[ec.index, "total_umi"].to_numpy()})
        extra = [c for c in ec.columns if c not in ("group", "n_nuclei", "total_umi")]
        samp = samp.merge(ec[extra].reset_index(), on="sample")
        samp["donor"] = samp["PatientID"].astype(str)
        if cohort == "human":
            n[tag] = summarize(tag, ec_sum, ec_nex, ot_sum, samp)
        else:
            for cond in ("Control", "HD"):
                sub = samp[samp["Condition"] == cond]
                t = f"{tag}_{cond.lower()}"
                n[t] = summarize(t, ec_sum[sub["sample"]], ec_nex[sub["sample"]], ot_sum[sub["sample"]], sub)
    # GSE310554 (prefrontal cortex; vascular-enriched "V" and parenchymal "P" preparations of control and Alzheimer's
    # donors), from 03b_gse310554_pb.py. Primary: every sample; secondary: vascular preparations of controls.
    gd = INTER / "gse310554"
    rd = lambda nm: collapse(pd.read_parquet(gd / f"{nm}.parquet").set_index("gene"), smap)
    ec_sum, ec_nex, ot_sum = rd("ec_sum"), rd("ec_nexpr"), rd("other_sum")
    gs = pd.read_csv(RES / "gse310554_samples.tsv", sep="\t", dtype={"sample": str, "donor": str})
    for tag, mask in (("gse310554", gs["sample"].notna()),
                      ("gse310554_v_control", (gs["prep"] == "V") & (gs["diagnosis"] == "Control")),
                      ("gse310554_v_case", (gs["prep"] == "V") & (gs["diagnosis"] == "Case")),
                      ("gse310554_p_control", (gs["prep"] == "P") & (gs["diagnosis"] == "Control"))):
        sub = gs[mask]
        n[tag] = summarize(tag, ec_sum[sub["sample"]], ec_nex[sub["sample"]], ot_sum[sub["sample"]], sub)
    write_json(n, RES / "n04_brain_snrna.json")
    for k, v in n.items():
        print(k, v)


if __name__ == "__main__":
    main()
