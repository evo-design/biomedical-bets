"""Step 04. Natural skip PSI of each in-frame internal coding exon (and every DMD exon) in GTEx v8, and the
detection and robustness flags.

PSI = S / (S + (I_up + I_down) / 2), reads pooled over the samples of a sub-tissue. Per exon:
  S_total, I_total, pooled_psi   reads and PSI pooled over all 19,081 samples
  detected                       skip junction with >= 2 reads in >= 5 samples
  max_psi_50                     highest sub-tissue PSI among sub-tissues with >= 50 samples (0 if none)
  robust                         detected and max_psi_50 >= 1%
The same flags are also computed without the three cell-line sub-tissues (suffix _tis), and the rule as worded
without the read requirement (robust_written).

Outputs: $BB_DATA/natural-skip-screen/exon_psi.tsv.gz (exon-level), exon_tissue_psi.tsv.gz (exon x sub-tissue),
         results/subtissues.tsv
"""
import numpy as np
import pandas as pd

from common import (BIG, CELL_LINES, DET_READS, DET_SAMPLES, JX, RES, ROB_MIN_SAMPLES, ROB_PSI, read_tsv,
                    write_tsv)

KEY = ["transcript_id", "exon_number"]


def load_jx():
    if not (JX / "_COMPLETE").exists():
        raise SystemExit(f"step 03 has not completed a full run into {JX}")
    fs = sorted(JX.glob("*.tsv.gz"))
    if len(fs) != 31:
        raise SystemExit(f"expected 31 GTEx projects in {JX}, found {len(fs)}")
    J = pd.concat([read_tsv(f) for f in fs], ignore_index=True)
    J = J.groupby(["chrom", "start", "end", "smtsd"], as_index=False)[["reads", "n_ge1", "n_ge2"]].sum()
    NS = pd.concat([read_tsv(f) for f in sorted(JX.glob("*.samples.tsv"))])
    NS = NS.groupby("smtsd", as_index=False).n_samples.sum().sort_values("smtsd")
    return J, NS


def flags(L, NS, suffix=""):
    big = set(NS.loc[NS.n_samples >= ROB_MIN_SAMPLES, "smtsd"])
    agg = L.groupby(KEY).agg(S_total=("S", "sum"), I_total=("I", "sum"), S_n2=("S_n2", "sum"))
    agg["max_psi_50"] = L[L.smtsd.isin(big)].groupby(KEY).psi.max()
    agg["max_psi_50"] = agg.max_psi_50.fillna(0.0)
    tot = agg.S_total + agg.I_total
    agg["pooled_psi"] = np.where(tot > 0, agg.S_total / tot.where(tot > 0, 1), 0.0)
    agg["detected"] = agg.S_n2 >= DET_SAMPLES
    agg["robust"] = agg.detected & (agg.max_psi_50 >= ROB_PSI)
    agg["robust_written"] = agg.max_psi_50 >= ROB_PSI
    best = L[L.smtsd.isin(big) & L.psi.notna()].sort_values(KEY + ["psi", "smtsd"], ascending=[True, True, False, True])
    agg["max_psi_tissue"] = best.groupby(KEY).smtsd.first()
    return agg.add_suffix(suffix)


def main():
    if DET_READS != 2:
        raise SystemExit("step 03 counts samples with >= 2 reads; change it together with DET_READS")
    X = read_tsv(BIG / "exon_annot.tsv.gz")
    X = X[X.in_frame | (X.gene == "DMD")].reset_index(drop=True)
    J, NS = load_jx()
    print(f"GTEx sub-tissues {len(NS)}, samples {NS.n_samples.sum()}, "
          f"sub-tissues with >= {ROB_MIN_SAMPLES} samples {(NS.n_samples >= ROB_MIN_SAMPLES).sum()}")
    RES.mkdir(parents=True, exist_ok=True)
    write_tsv(NS.assign(cell_line=NS.smtsd.isin(CELL_LINES)), RES / "subtissues.tsv")
    parts = []
    for k, cols in (("S", ("skip_s", "skip_e")), ("IL", ("il_s", "il_e")), ("IR", ("ir_s", "ir_e"))):
        p = X[KEY + ["chrom", cols[0], cols[1]]].merge(J, left_on=["chrom", cols[0], cols[1]],
                                                       right_on=["chrom", "start", "end"])
        p = p[KEY + ["smtsd", "reads"] + (["n_ge2"] if k == "S" else [])].rename(
            columns={"reads": k, "n_ge2": "S_n2"})
        parts.append(p.set_index(KEY + ["smtsd"]))
    L = parts[0].join(parts[1], how="outer").join(parts[2], how="outer").fillna(0).reset_index()
    for c in ("S", "IL", "IR", "S_n2"):
        L[c] = L[c].astype(np.int64)
    L["I"] = (L.IL + L.IR) / 2
    tot = L.S + L.I
    L["psi"] = np.where(tot > 0, L.S / tot.where(tot > 0, 1), np.nan)
    L = L.merge(NS, on="smtsd", how="left")
    L = L.sort_values(KEY + ["smtsd"]).reset_index(drop=True)
    write_tsv(L, BIG / "exon_tissue_psi.tsv.gz")

    F = flags(L, NS).join(flags(L[~L.smtsd.isin(CELL_LINES)], NS[~NS.smtsd.isin(CELL_LINES)], "_tis"))
    out = X.merge(F.reset_index(), on=KEY, how="left")
    for c in ("S_total", "I_total", "S_n2", "S_total_tis", "I_total_tis", "S_n2_tis"):
        out[c] = out[c].fillna(0).astype(np.int64) if c.startswith("S") else out[c].fillna(0.0)
    for c in ("max_psi_50", "pooled_psi", "max_psi_50_tis", "pooled_psi_tis"):
        out[c] = out[c].fillna(0.0)
    for c in ("detected", "robust", "robust_written", "detected_tis", "robust_tis", "robust_written_tis"):
        out[c] = out[c].astype("boolean").fillna(False).astype(bool)
    print(f"exons scored: {len(out)}; with any junction reads: {int((out.S_total + out.I_total > 0).sum())}")
    write_tsv(out, BIG / "exon_psi.tsv.gz")


if __name__ == "__main__":
    main()
