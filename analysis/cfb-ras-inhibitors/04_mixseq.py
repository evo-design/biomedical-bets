#!/usr/bin/env python3
"""CFB in MIX-Seq (McFarland et al. 2020): pooled cancer cell lines treated with trametinib, dabrafenib or DMSO.

Each experiment is a 10x run in which about 100 barcoded-by-SNP cell lines were treated together; cells are assigned
to lines by the authors' SNP classifier (classifications.csv; only cell_quality == "normal" cells are used). For each
line we sum UMIs over its cells (pseudobulk) and compare drug with DMSO from the same experiment:

  primary test  per-line log2((CP10k drug + 0.05) / (CP10k DMSO + 0.05)) for lines with at least 25 cells in both arms;
                passes if the median is above 0 with Wilcoxon p < 0.01 and at least 60% of lines are above 0, and
                counts only if the MAPK readout DUSP6 falls (median below -0.5); it fails here because CFB is rarely
                detected
  count test    (exploratory) among lines with at least 5 CFB UMIs in the two arms combined, the share of CFB UMIs in
                the drug arm against the share expected from sequencing depth; sign test across lines and a binomial
                test per line
  nonzero sign  (exploratory) among lines with at least one CFB UMI in either arm, the number whose per-line log2 ratio
                is above 0, with a two-sided sign test

The matrix.mtx files are read in chunks and only the panel genes and per-cell totals are kept.
Writes results/mixseq_*.tsv and results/numbers_mixseq.json.
"""
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
DL = DATA / "cfb-ras-inhibitors" / "dl" / "mixseq"
GENES = ["CFB", "DUSP6", "ETV5", "SPRY4", "CD55", "CD59", "GBP1"]
RUNS = ["Trametinib_24hr_expt3", "DMSO_24hr_expt3", "Dabrafenib_24hr_expt3", "Trametinib_24hr_expt1",
        "DMSO_24hr_expt1", "Trametinib_expt10", "DMSO_expt10"]
COMPARISONS = [("tram_expt3", "Trametinib_24hr_expt3", "DMSO_24hr_expt3"),
               ("tram_expt1", "Trametinib_24hr_expt1", "DMSO_24hr_expt1"),
               ("tram_expt10", "Trametinib_expt10", "DMSO_expt10"),
               ("dab_expt3", "Dabrafenib_24hr_expt3", "DMSO_24hr_expt3")]
EPS, MINC = 0.05, 25


def load(name):
    z = zipfile.ZipFile(DL / f"{name}.zip")
    nl = [n for n in z.namelist() if not n.startswith("__MACOSX")]
    f = lambda suf: [n for n in nl if n.endswith(suf)][0]  # noqa: E731
    genes = pd.read_csv(z.open(f("genes.tsv")), sep="\t", header=None)
    bc = pd.read_csv(z.open(f("barcodes.tsv")), sep="\t", header=None)[0].astype(str)
    cl = pd.read_csv(z.open(f("classifications.csv"))).set_index("barcode").reindex(bc.values)
    sym = genes[1].astype(str).to_numpy()
    gidx = {}
    for g in GENES:
        hit = np.where(sym == g)[0]
        if len(hit) == 0:
            raise RuntimeError(f"{g} not found in {name}")
        gidx[g] = hit + 1  # matrix market is 1-based; CFB has two Ensembl IDs (reference and MHC alt locus), summed
    with z.open(f("matrix.mtx")) as fh:
        txt = io.TextIOWrapper(fh)
        line = txt.readline()
        while line.startswith("%"):
            line = txt.readline()
        nrow, ncol, nnz = map(int, line.split())
        if nrow != len(sym) or ncol != len(bc):
            raise RuntimeError(f"matrix shape {nrow}x{ncol} does not match genes/barcodes in {name}")
        tot = np.zeros(ncol + 1)
        gc = {g: np.zeros(ncol + 1) for g in GENES}
        seen = 0
        for ch in pd.read_csv(txt, sep=" ", header=None, names=["r", "c", "v"], chunksize=5_000_000,
                              dtype={"r": np.int64, "c": np.int64, "v": np.float64}):
            seen += len(ch)
            tot += np.bincount(ch["c"], weights=ch["v"], minlength=ncol + 1)
            for g, r in gidx.items():
                m = np.isin(ch["r"].to_numpy(), r)
                if m.any():
                    gc[g] += np.bincount(ch["c"].to_numpy()[m], weights=ch["v"].to_numpy()[m], minlength=ncol + 1)
        if seen != nnz:
            raise RuntimeError(f"read {seen} entries, header says {nnz} in {name}")
    keep = (cl["cell_quality"] == "normal").to_numpy()
    cells = pd.DataFrame({"line": cl["singlet_ID"].to_numpy(), "umi": tot[1:]})
    for g in GENES:
        cells[g] = gc[g][1:]
    cells = cells[keep]
    pb = cells.groupby("line").agg(n=("umi", "size"), umi=("umi", "sum"), **{g: (g, "sum") for g in GENES})
    print(f"{name}: {int(keep.sum())} normal cells, {len(pb)} lines, CFB UMIs {int(pb['CFB'].sum())}", flush=True)
    return pb


def compare(t, c, eps=EPS):
    common = sorted(l for l in t.index.intersection(c.index) if t.loc[l, "n"] >= MINC and c.loc[l, "n"] >= MINC)
    per = pd.DataFrame(index=pd.Index(common, name="line"))
    for g in GENES:
        a = t.loc[common, g] / t.loc[common, "umi"] * 1e4
        b = c.loc[common, g] / c.loc[common, "umi"] * 1e4
        per[g] = np.log2((a + eps) / (b + eps))
    per["CFB_umi_drug"] = t.loc[common, "CFB"]
    per["CFB_umi_dmso"] = c.loc[common, "CFB"]
    per["n_drug"] = t.loc[common, "n"]
    per["n_dmso"] = c.loc[common, "n"]
    return per


def count_test(t, c, minc=5):
    L = sorted(t.index.intersection(c.index))
    rows = []
    for l in L:
        k, n = int(t.loc[l, "CFB"]), int(t.loc[l, "CFB"] + c.loc[l, "CFB"])
        if n < minc:
            continue
        p0 = t.loc[l, "umi"] / (t.loc[l, "umi"] + c.loc[l, "umi"])
        rows.append({"line": l, "cfb_drug": k, "cfb_ctrl": n - k, "expected_share": p0, "observed_share": k / n,
                     "binom_p": stats.binomtest(k, n, p0).pvalue, "higher": k / n > p0})
    return pd.DataFrame(rows)


def main():
    RES.mkdir(exist_ok=True)
    d = {r: load(r) for r in RUNS}
    N, summ = {}, []
    for lab, tr, ct in COMPARISONS:
        per = compare(d[tr], d[ct])
        per.to_csv(RES / f"mixseq_{lab}_perline.tsv", sep="\t", float_format="%.6g")
        v = per["CFB"]
        rec = {"comparison": lab, "n_lines": len(per), "CFB_median": float(v.median()),
               "CFB_share_above0": float((v > 0).mean()),
               "CFB_wilcoxon_p": float(stats.wilcoxon(v).pvalue) if (v != 0).any() else np.nan,
               "lines_no_CFB_reads": int(((per.CFB_umi_drug + per.CFB_umi_dmso) == 0).sum()),
               "lines_with_reads": int(((per.CFB_umi_drug + per.CFB_umi_dmso) > 0).sum()),
               "lines_nonzero": int((v != 0).sum()), "lines_up": int((v > 0).sum()),
               "sign_p_nonzero": float(stats.binomtest(int((v > 0).sum()), int((v != 0).sum()), 0.5).pvalue),
               "DUSP6_median": float(per["DUSP6"].median()), "ETV5_median": float(per["ETV5"].median())}
        if rec["lines_with_reads"] != rec["lines_nonzero"]:
            print(f"warning: {lab}: {rec['lines_with_reads']} lines with CFB reads but {rec['lines_nonzero']} with a "
                  f"nonzero change (ties are left out of the sign test)", flush=True)
        summ.append(rec)
        for k, x in rec.items():
            if k != "comparison":
                N[f"mixseq_{lab}_{k}"] = x
    pd.DataFrame(summ).to_csv(RES / "mixseq_summary.tsv", sep="\t", index=False, float_format="%.6g")
    e3 = N["mixseq_tram_expt3_CFB_median"] > 0 and N["mixseq_tram_expt3_CFB_wilcoxon_p"] < 0.01 and \
        N["mixseq_tram_expt3_CFB_share_above0"] >= 0.6
    N["mixseq_preset_rule_met"] = bool(e3)
    N["mixseq_tram_expt3_share_lines_no_CFB_reads"] = N["mixseq_tram_expt3_lines_no_CFB_reads"] / N["mixseq_tram_expt3_n_lines"]
    T, Dm, Db = d["Trametinib_24hr_expt3"], d["DMSO_24hr_expt3"], d["Dabrafenib_24hr_expt3"]
    for k, x in [("tram", T), ("dmso", Dm), ("dab", Db)]:
        N[f"mixseq_expt3_{k}_cfb_umis"] = int(x["CFB"].sum())
        N[f"mixseq_expt3_{k}_cells"] = int(x["n"].sum())
        N[f"mixseq_expt3_{k}_cfb_per10k"] = float(x["CFB"].sum() / x["umi"].sum() * 1e4)
    for lab, a, b in [("TvsD", T, Dm), ("TvsB", T, Db), ("BvsD", Db, Dm)]:
        r = count_test(a, b)
        r.to_csv(RES / f"mixseq_counts_{lab}.tsv", sep="\t", index=False, float_format="%.6g")
        nh = int(r["higher"].sum())
        N[f"mixseq_counts_{lab}_n_lines"] = int(len(r))
        N[f"mixseq_counts_{lab}_n_higher"] = nh
        N[f"mixseq_counts_{lab}_sign_p"] = float(stats.binomtest(nh, len(r), 0.5).pvalue)
    r = pd.read_csv(RES / "mixseq_counts_TvsD.tsv", sep="\t").set_index("line")
    mp = "MIAPACA2_PANCREAS"
    N["mixseq_miapaca2_cfb_tram"] = int(r.loc[mp, "cfb_drug"])
    N["mixseq_miapaca2_cfb_dmso"] = int(r.loc[mp, "cfb_ctrl"])
    N["mixseq_miapaca2_binom_p"] = float(r.loc[mp, "binom_p"])
    (RES / "numbers_mixseq.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
    pd.set_option("display.width", 220)
    print(pd.DataFrame(summ).round(4).to_string(index=False))
    print(json.dumps({k: v for k, v in N.items() if "counts" in k or "expt3_" in k}, indent=1))


if __name__ == "__main__":
    main()
