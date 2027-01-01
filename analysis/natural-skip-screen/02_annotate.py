"""Step 02. Disease genes and ClinVar burden of each internal coding exon.

Disease gene: a GenCC or ClinGen gene-disease validity classification of Moderate, Strong or Definitive, or any ClinVar
pathogenic or likely pathogenic (P/LP) variant inside an internal coding exon or at its canonical splice sites
(+-1, +-2). Exon burden counts use P/LP records with at least one review star whose reference-allele interval
overlaps the exon: truncating (nonsense or frameshift), missense and in-frame indels. DMD: P/LP truncating records with
at least one star in internal coding exons, labelled Becker-only or Duchenne-only from ClinVar's disease names.

Inputs: exons.tsv.gz (step 01), GenCC export, ClinGen validity export, ClinVar GRCh38 VCF of 15 December 2026.
Outputs: $BB_DATA/natural-skip-screen/exon_annot.tsv.gz, results/dmd_variants.tsv
"""
import gzip
import re

import numpy as np
import pandas as pd

from common import BIG, CLINGEN_VALIDITY, CLINVAR_VCF, GENCC, RES, read_tsv, write_tsv

STRONG = {"Definitive", "Strong", "Moderate"}
STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2, "criteria_provided,_single_submitter": 1,
         "criteria_provided,_conflicting_classifications": 1}
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}


def disease_genes():
    g = pd.read_csv(GENCC, sep="\t", dtype=str, usecols=["gene_symbol", "classification_title"])
    print(f"GenCC submissions: {len(g)}")
    a = set(g.loc[g.classification_title.isin(STRONG), "gene_symbol"])
    c = pd.read_csv(CLINGEN_VALIDITY, skiprows=[0, 1, 2, 3, 5], dtype=str)
    c = c[c["GENE SYMBOL"] != "+++++++++++"]
    b = set(c.loc[c.CLASSIFICATION.isin(STRONG), "GENE SYMBOL"])
    print(f"GenCC genes Moderate+: {len(a)}; ClinGen validity genes Moderate+: {len(b)}; union {len(a | b)}")
    return a | b


def vclass(mc):
    if "nonsense" in mc or "frameshift" in mc:
        return "trunc"
    if "splice_donor" in mc or "splice_acceptor" in mc:
        return "splice"
    if "missense" in mc:
        return "missense"
    if "inframe" in mc:
        return "inframe"
    return "other"


def clinvar_plp():
    """P/LP records of the VCF: chrom, pos, end, stars, class, disease names."""
    rows = []
    with gzip.open(CLINVAR_VCF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if "CLNSIG=Pathogenic" not in line and "CLNSIG=Likely_pathogenic" not in line:
                continue
            f = line.rstrip("\n").split("\t", 8)
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            sig = re.split(r"[|,]", info.get("CLNSIG", ""))[0]
            if sig not in PLP:
                continue
            pos = int(f[1])
            rows.append((f"chr{f[0]}", pos, pos + max(len(f[3]), 1) - 1, int(f[2]),
                         STARS.get(info.get("CLNREVSTAT", ""), 0), vclass(info.get("MC", "")),
                         info.get("CLNDN", "")))
    cv = pd.DataFrame(rows, columns=["chrom", "pos", "pos_end", "variation_id", "stars", "vclass", "clndn"])
    print(f"ClinVar P/LP records with a position: {len(cv)}; with >= 1 star: {int((cv.stars >= 1).sum())}")
    return cv


def bins(df, s, e, size=10_000):
    """One row per 10-kb bin touched by the interval [s, e]."""
    b0, b1 = df[s] // size, df[e] // size
    n = (b1 - b0 + 1).to_numpy()
    out = df.loc[df.index.repeat(n)].copy()
    out["bin"] = np.repeat(b0.to_numpy(), n) + np.concatenate([np.arange(k) for k in n])
    return out


def overlap(ex, cv):
    """Join variants to exons: variant interval overlapping the exon ("cds"), or variant start at a canonical splice
    position (+-1, +-2 around the exon; "ss"). Records longer than 100 kb (large copy-number changes) are ignored."""
    e = ex[["transcript_id", "exon_number", "chrom", "exon_start", "exon_end"]]
    v = cv[(cv.pos_end - cv.pos) < 100_000]
    j = bins(v, "pos", "pos_end").merge(bins(e, "exon_start", "exon_end"), on=["chrom", "bin"])
    j = j[(j.pos <= j.exon_end) & (j.pos_end >= j.exon_start)].drop(columns="bin").drop_duplicates()
    j["where"] = "cds"
    ss = pd.concat([e.assign(pos=e.exon_start - 2), e.assign(pos=e.exon_start - 1),
                    e.assign(pos=e.exon_end + 1), e.assign(pos=e.exon_end + 2)])
    s = v.merge(ss, on=["chrom", "pos"])
    s["where"] = "ss"
    out = pd.concat([j, s], ignore_index=True)
    out = out.sort_values(["where"]).drop_duplicates(["variation_id", "transcript_id", "exon_number"])
    return out.drop(columns=["exon_start", "exon_end"]).reset_index(drop=True)


def main():
    ex = read_tsv(BIG / "exons.tsv.gz")
    dg = disease_genes()
    cv = clinvar_plp()
    hits = overlap(ex, cv)
    print(f"P/LP exon hits: {len(hits)}")
    key = ["transcript_id", "exon_number"]
    h1 = hits[(hits.stars >= 1) & (hits["where"] == "cds")]
    burden = h1.pivot_table(index=key, columns="vclass", values="variation_id", aggfunc="count", fill_value=0)
    burden = burden.reindex(columns=["trunc", "missense", "inframe"], fill_value=0)
    burden.columns = ["plp_trunc", "plp_missense", "plp_inframe"]
    anyplp = hits.groupby("transcript_id").size().rename("plp_any").reset_index()
    out = ex.merge(burden.reset_index(), on=key, how="left").merge(anyplp, on="transcript_id", how="left")
    for c in ["plp_trunc", "plp_missense", "plp_inframe", "plp_any"]:
        out[c] = out[c].fillna(0).astype(int)
    out["gene_validity"] = out.gene.isin(dg)
    out["disease_gene"] = out.gene_validity | (out.plp_any > 0)
    print(f"internal coding exons in disease genes: {int(out.disease_gene.sum())}; "
          f"in-frame: {int((out.disease_gene & out.in_frame).sum())}; "
          f"disease genes: {out.loc[out.disease_gene, 'gene'].nunique()}")
    write_tsv(out, BIG / "exon_annot.tsv.gz")

    # DMD natural experiment: Becker-only versus Duchenne-only truncating variants
    dmd = ex[ex.gene == "DMD"][key]
    d = h1[(h1.vclass == "trunc")].merge(dmd, on=key)
    nm = d.clndn.str.lower()
    d["label"] = np.where(nm.str.contains("becker") & ~nm.str.contains("duchenne"), "Becker",
                          np.where(nm.str.contains("duchenne") & ~nm.str.contains("becker"), "Duchenne", ""))
    d = d[d.label != ""].drop_duplicates("variation_id").sort_values(["exon_number", "pos", "variation_id"])
    print("DMD truncating P/LP variants by label:", d.label.value_counts().to_dict())
    RES.mkdir(parents=True, exist_ok=True)
    write_tsv(d[["variation_id", "pos", "exon_number", "stars", "label", "clndn"]], RES / "dmd_variants.tsv")


if __name__ == "__main__":
    main()
