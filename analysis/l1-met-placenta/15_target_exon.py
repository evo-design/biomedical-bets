#!/usr/bin/env python3
"""How much of the gapmer target exon reaches mature RNA, by group, and from which promoter.

The target region SEQ ID NO:1 is L1-MET exon 2 (chr7:116724772-116724847), an exon inside MET intron 2. Reads that
leave it for MET exon 3 (J2, chr7:116724848-116731667) mark spliced RNA that contains the target, whatever started it.
Target-exon share = J2 / (J2 + H23), pooled over the runs of a group (H23 = canonical MET exon 2 to 3).
Entry into the exon (acceptor ends 116724771, or 116724692 for the longer alternative form of the exon):
  from the L1PA2 (any donor inside the element; the L1-MET promoter), or
  from canonical MET exon 1 or exon 2 (donors 116672578, 116700285; a cassette exon of ordinary MET mRNA).
L1 fraction = L1 entries / (L1 + MET entries); the L1 part of the target-exon share = share x L1 fraction.
Groups: TCGA primary tumours and adjacent normal; every GTEx tissue (K562 excluded); placental groups (placenta_runs).
Outputs: results/target_exon_by_group.tsv, results/target_exon_gtex_tissue.tsv, results/numbers_target_exon.json."""
import gzip
import json
import numpy as np
import pandas as pd
from common import SNAP, BIG, RES, L1PA2, H23, H12, MET_EX3_ACC_END, MIN_READS

J2 = (116724848, MET_EX3_ACC_END)
ACC = {116724771, 116724692}
MET_DONORS = {H23[1], H12[1]}          # intron starts after MET exon 2 and MET exon 1


def counts(comp):
    """Per-sample J2, H23, L1 entries and MET entries from the cached MET locus response."""
    with gzip.open(SNAP / "junctions" / f"MET_locus_{comp}.tsv.gz", "rt") as f:
        lines = f.read().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    ix = {k: hdr.index(k) for k in ["start", "end", "strand", "samples"]}
    acc = {"J2": {}, "H23": {}, "into_L1": {}, "into_MET": {}}
    for ln in lines[1:]:
        p = ln.split("\t")
        if p[ix["strand"]] != "+":
            continue
        s, e = int(p[ix["start"]]), int(p[ix["end"]])
        if (s, e) == J2:
            key = "J2"
        elif (s, e) == (H23[1], H23[2]):
            key = "H23"
        elif e in ACC and L1PA2[1] <= s - 1 <= L1PA2[2]:
            key = "into_L1"
        elif e in ACC and s in MET_DONORS:
            key = "into_MET"
        else:
            continue
        for tok in p[ix["samples"]].split(","):
            if tok:
                a, b = tok.split(":")
                acc[key][int(a)] = acc[key].get(int(a), 0) + int(b)
    if not acc["H23"] or not acc["J2"]:
        raise SystemExit(f"H23 or J2 missing in the {comp} MET locus response")
    ids = sorted(set().union(*[set(v) for v in acc.values()]))
    df = pd.DataFrame({"rail_id": ids})
    for k, v in acc.items():
        df[k] = df.rail_id.map(v).fillna(0).astype(int)
    return df


def pooled(x, label, n_runs):
    t = x[["J2", "H23", "into_L1", "into_MET"]].sum()
    share = t.J2 / (t.J2 + t.H23) if t.J2 + t.H23 else np.nan
    l1f = t.into_L1 / (t.into_L1 + t.into_MET) if t.into_L1 + t.into_MET else np.nan
    return {"group": label, "runs": int(n_runs), "J2": int(t.J2), "H23": int(t.H23), "into_L1": int(t.into_L1),
            "into_MET": int(t.into_MET), "share": share, "L1_fraction": l1f,
            "share_L1_part": share * l1f if np.isfinite(l1f) else np.nan,
            "share_MET_part": share * (1 - l1f) if np.isfinite(l1f) else np.nan,
            "runs_J2_ge2": int((x.J2 >= MIN_READS).sum())}


N, rows = {}, []
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
mg = pd.read_csv(BIG / "meta_gtex.tsv.gz", sep="\t")
mg = mg[mg.tissue != "Cells - Leukemia cell line (CML)"]
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
pw = json.load(open(RES / "numbers_power.json"))

t = counts("tcgav2")
for lab, ids in [("TCGA primary tumours", mt[mt.tissue_class == "tumour"].rail_id),
                 ("TCGA adjacent normal", mt[mt.tissue_class == "normal"].rail_id)]:
    rows.append(pooled(t[t.rail_id.isin(set(ids))], lab, len(ids)))
g = counts("gtexv2")
g = g[g.rail_id.isin(set(mg.rail_id))].merge(mg[["rail_id", "tissue"]], on="rail_id")
rows.append(pooled(g, "GTEx, all samples", len(mg)))
tis = []
for k, x in g.groupby("tissue"):
    r = pooled(x, k, int((mg.tissue == k).sum()))
    tis.append(r)
tis = pd.DataFrame(tis).sort_values("share")
tis.to_csv(RES / "target_exon_gtex_tissue.tsv", sep="\t", index=False, float_format="%.6g")
for k in ["Cells - Cultured fibroblasts", "Cells - EBV-transformed lymphocytes", "Whole Blood"]:
    rows.append(pooled(g[g.tissue == k], f"GTEx {k}", int((mg.tissue == k).sum())))
s = counts("srav3h").merge(pr[["rail_id", "group", "compartment"]], on="rail_id")
R90 = pw["R90_host_reads"]
for lab, m in [("Placental villi (all runs)", (s.group == "tissue") & (s.compartment == "villi")),
               ("Placental villi or whole, well covered", (s.group == "tissue") & (s.compartment != "decidua")
                & (s.H23 >= R90)),
               ("Decidua (all runs)", (s.group == "tissue") & (s.compartment == "decidua")),
               ("Maternal endometrial stroma", s.group == "maternal_endometrial_stroma")]:
    n_runs = {"Placental villi (all runs)": ((pr.group == "tissue") & (pr.compartment == "villi")).sum(),
              "Decidua (all runs)": ((pr.group == "tissue") & (pr.compartment == "decidua")).sum(),
              "Maternal endometrial stroma": (pr.group == "maternal_endometrial_stroma").sum()}.get(lab, m.sum())
    rows.append(pooled(s[m], lab, n_runs))
gr = pd.DataFrame(rows)
gr.to_csv(RES / "target_exon_by_group.tsv", sep="\t", index=False, float_format="%.6g")

pct = lambda v, d=1: round(100 * float(v), d)  # noqa: E731
for _, r in gr.iterrows():
    key = r.group.replace(",", "").replace("(", "").replace(")", "").replace(" - ", " ").replace(" ", "_").lower()
    N[f"te_{key}"] = {"share_pct": pct(r.share), "L1_fraction": round(float(r.L1_fraction), 3),
                      "share_L1_part_pct": pct(r.share_L1_part), "share_MET_part_pct": pct(r.share_MET_part),
                      "J2": int(r.J2), "H23": int(r.H23), "into_L1": int(r.into_L1), "into_MET": int(r.into_MET),
                      "runs": int(r.runs), "runs_J2_ge2": int(r.runs_J2_ge2)}
big = tis[tis.H23 >= 500]
# tissues with fewer exon 2 to 3 reads whose L1-MET part exceeds the largest among the tissues with at least 500
small = tis[tis.H23 < 500]
hi_l1 = small[small.share_L1_part > big.share_L1_part.max()].sort_values("share_L1_part", ascending=False)
N["te_gtex_tissues_lt500_host"] = {
    "n_tissues": int(len(small)), "max_L1_part_ge500_pct": pct(big.share_L1_part.max(), 2),
    "max_L1_part_ge500_tissue": big.loc[big.share_L1_part.idxmax(), "group"],
    "larger_L1_part": {r.group: {"share_pct": pct(r.share), "L1_fraction": round(float(r.L1_fraction), 3),
                                 "share_L1_part_pct": pct(r.share_L1_part), "into_L1": int(r.into_L1),
                                 "into_MET": int(r.into_MET), "J2": int(r.J2), "H23": int(r.H23),
                                 "runs": int(r.runs)} for r in hi_l1.itertuples()}}
N["te_gtex_tissues_ge500_host"] = {"n_tissues": int(len(big)), "min_share_pct": pct(big.share.min()),
                                    "max_share_pct": pct(big.share.max()),
                                    "median_share_pct": pct(big.share.median(), 2),
                                    "min_tissue": big.iloc[0].group, "max_tissue": big.iloc[-1].group}
json.dump(N, open(RES / "numbers_target_exon.json", "w"), indent=1)
print(gr.to_string(index=False))
print(big[["group", "runs", "J2", "H23", "share", "L1_fraction"]].to_string(index=False))
print(json.dumps(N["te_gtex_tissues_ge500_host"], indent=1))
