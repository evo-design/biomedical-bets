#!/usr/bin/env python3
"""Genome-wide steps (run through SLURM by 01_scan.sbatch; about 2 minutes, 1 core, 3.5 GB peak).

1. Serum calcium leads in Pan-UKBB European ancestry (field 30680): variants with -log10 p >= 7.3, not flagged low
   confidence, allele frequency 0.005-0.995, outside the MHC (chr6:25-34 Mb), clumped greedily by p within 500 kb.
2. UK Biobank Olink plasma PTH (Loya et al. 2025, GRCh37 original file) at every calcium lead and at the looked-up
   variants, matched on position and both alleles.
3. BioVU calcium, intact PTH and 25-hydroxyvitamin D (Dennis et al. 2021, GRCh37 original files) at the looked-up
   variants (A1 is the effect allele).

Writes results/calcium_leads.tsv, results/pth_at_positions.tsv and results/biovu_targets.tsv.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
D = DATA / "parathyroid-1p32"
sys.path.insert(0, str(A))
from common import TARGETS  # noqa: E402


def calcium_leads():
    f = D / "full" / "biomarkers-30680-both_sexes-irnt.tsv.bgz"
    cols = ["chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR"]
    keep, n = [], 0
    for ch in pd.read_csv(f, sep="\t", usecols=cols, dtype={"chr": str, "low_confidence_EUR": str}, chunksize=2_000_000,
                          compression="gzip", na_values=["NA", ""]):
        n += len(ch)
        ch = ch[(ch.neglog10_pval_EUR >= 7.3) & (ch.low_confidence_EUR != "true") & ch.af_EUR.between(0.005, 0.995)]
        ch = ch[~((ch.chr == "6") & ch.pos.between(25_000_000, 34_000_000))]
        keep.append(ch)
    g = pd.concat(keep, ignore_index=True)
    print(f"Pan-UKBB calcium rows read {n}; genome-wide significant kept {len(g)}", flush=True)
    g = g.sort_values(["neglog10_pval_EUR", "chr", "pos"], ascending=[False, True, True]).reset_index(drop=True)
    leads = []
    taken = {}
    for r in g.itertuples(index=False):
        near = taken.get(r.chr, [])
        if any(abs(r.pos - p) <= 500_000 for p in near):
            continue
        taken.setdefault(r.chr, []).append(r.pos)
        leads.append(r)
    L = pd.DataFrame(leads, columns=g.columns)
    L["id"] = L.chr + ":" + L.pos.astype(str) + ":" + L.ref + ":" + L.alt
    L["chr_n"] = pd.to_numeric(L.chr.replace({"X": "23"}), errors="raise")
    L = L.sort_values(["chr_n", "pos"]).drop(columns="chr_n")
    L.to_csv(R / "calcium_leads.tsv", sep="\t", index=False)
    print(f"calcium leads: {len(L)}", flush=True)
    return L


def pth_at(positions):
    f = D / "loya" / "GCST90470372.tsv.gz"
    cols = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
            "effect_allele_frequency", "p_value", "n"]
    want = {(str(c), int(p)) for c, p in positions}
    out, n = [], 0
    for ch in pd.read_csv(f, sep="\t", usecols=cols, dtype={"chromosome": str}, chunksize=2_000_000, compression="gzip"):
        n += len(ch)
        k = pd.Series(list(zip(ch.chromosome, ch.base_pair_location)), index=ch.index)
        out.append(ch[k.isin(want)])
    P = pd.concat(out, ignore_index=True).sort_values(["chromosome", "base_pair_location", "effect_allele", "other_allele"])
    print(f"Loya PTH rows read {n}; rows at requested positions {len(P)}", flush=True)
    P.to_csv(R / "pth_at_positions.tsv", sep="\t", index=False)


def biovu():
    rows = []
    want = {(t["chr"], t["pos37"]) for t in TARGETS.values()}
    for acc in ("GCST90012622", "GCST90012708", "GCST90012780"):
        f = D / "biovu" / f"{acc}_buildGRCh37.tsv.gz"
        with gzip.open(f, "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(h)}
            for line in fh:
                t = line.rstrip("\n").split("\t")
                if (t[ix["chromosome"]], int(t[ix["base_pair_location"]])) in want:
                    rows.append({"acc": acc, **{k: t[ix[k]] for k in h}})
    B = pd.DataFrame(rows).sort_values(["acc", "chromosome", "base_pair_location"])
    if B.empty:
        raise RuntimeError("no BioVU rows found at the looked-up variants")
    B.to_csv(R / "biovu_targets.tsv", sep="\t", index=False)
    print(f"BioVU rows: {len(B)}", flush=True)


def main():
    L = calcium_leads()
    pos = list(zip(L.chr, L.pos)) + [(t["chr"], t["pos37"]) for t in TARGETS.values()]
    pth_at(pos)
    biovu()


if __name__ == "__main__":
    main()
