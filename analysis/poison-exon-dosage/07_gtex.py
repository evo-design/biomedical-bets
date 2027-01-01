"""Step 07. How much do adult tissues use SON's poison exon at steady state?

Data: GTEx v8 junction counts through Snaptron (gtexv2; every junction overlapping SON's exit junction) and the GTEx
sample metadata (SMTSD tissue). Share = exit-junction reads / reads of every junction sharing its donor or acceptor
(same definition as the cell-line analyses), pooled over the samples of each tissue (tissues with at least 20 samples
and 200 denominator reads).

Blocking an exon that takes share s of transcripts at steady state raises productive mRNA at least 1 / (1 - s)-fold,
because NMD has already removed some poison-exon transcripts before they are counted; this is a lower bound for the
tissue as a whole, averaged over its cell types.

Output: results/gtex_son_tissues.tsv
"""
import numpy as np
import pandas as pd

from common import BIG, RES, SON

MIN_SAMPLES, MIN_DEN = 20, 200


def main():
    s, e = SON["exit"]
    sn = pd.read_csv(BIG / "snaptron" / "gtexv2_SON_exit.tsv", sep="\t",
                     usecols=["chromosome", "start", "end", "strand", "samples"], dtype={"samples": str})
    sn = sn[(sn.chromosome == SON["chrom"]) & (sn.strand == SON["strand"]) & ((sn.start == s) | (sn.end == e))]
    meta = pd.read_csv(BIG / "snaptron" / "gtexv2_samples.tsv", sep="\t", usecols=["rail_id", "SMTS", "SMTSD"],
                       dtype={"SMTS": str, "SMTSD": str})
    pos = pd.Series(np.arange(len(meta)), index=meta.rail_id.to_numpy())
    num, den = np.zeros(len(meta)), np.zeros(len(meta))
    for r in sn.itertuples():
        pairs = [x.split(":") for x in r.samples.strip(",").split(",") if x]
        rid = np.array([int(a) for a, _ in pairs])
        cnt = np.array([float(b) for _, b in pairs])
        ok = np.isin(rid, pos.index)
        if not ok.all():
            raise RuntimeError(f"{(~ok).sum()} Snaptron samples missing from the GTEx metadata")
        np.add.at(den, pos[rid].to_numpy(), cnt)
        if r.start == s and r.end == e:
            np.add.at(num, pos[rid].to_numpy(), cnt)
    meta = meta.assign(n=num, d=den)
    T = meta.groupby(["SMTS", "SMTSD"]).agg(samples=("n", "size"), samples_with_reads=("d", lambda x: int((x > 0).sum())),
                                           exit_reads=("n", "sum"), den_reads=("d", "sum")).reset_index()
    T = T[(T.samples >= MIN_SAMPLES) & (T.den_reads >= MIN_DEN)].copy()
    T["share"] = T.exit_reads / T.den_reads
    T["min_gain"] = 1 / (1 - T.share)
    T["cns"] = T.SMTS.isin(["Brain"]) | T.SMTSD.str.contains("Spinal cord", regex=False)
    T["cultured"] = T.SMTSD.str.startswith("Cells -")
    T = T.sort_values(["cns", "share"], ascending=[False, False]).reset_index(drop=True)
    T.to_csv(RES / "gtex_son_tissues.tsv", sep="\t", index=False, float_format="%.6g")
    pd.set_option("display.width", 200)
    print(T.to_string(), flush=True)


if __name__ == "__main__":
    main()
