"""Step 1: MANBAL in the E-cadherin (CDH1::HA) pull-downs of TMTC knockout BG1 clones (Xie et al. 2026).

Input: the authors' Proteome Discoverer protein export (113 runs: 5 genotypes x 6 extraction buffers, mostly in
quadruplicate) and their Supplementary Table S11 (whole-cell DIA proteome of the same clones).
Outputs (results/):
  pulldown_genotypes.tsv   detection of MANBAL and reference proteins per genotype (any signal, count >= 2, High)
  pulldown_proteins.tsv    per protein: detection fractions per genotype and the loss metrics
  pulldown_ranks.tsv       MANBAL's rank on each loss metric, among all proteins and among robustly detected ones
  pulldown_intensity.tsv   median abundance of MANBAL, TMTC3, and CDH1 in TMTC3-intact runs, ranked among robust proteins
  pulldown_extractants.tsv MANBAL detection per extraction buffer
  pulldown_patterns.tsv    clone-pattern count: proteins kept in two clones and lost in the other three
  xie_wholecell.tsv        whether MANBAL and TMTC3 appear in the whole-cell proteome table
A run "has signal" when the export reports a positive abundance; "count >= 2" requires the abundance to rest on at
least two contributing measurements ("Abundances Count"); "High" is the export's found-in-sample call.
"""
import itertools
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DEFICIENT, DL, GENOTYPES, INTACT, write_tsv  # noqa: E402

d = pd.read_csv(DL / "xie" / "CDH1_LFQ_Proteins.txt", sep="\t", low_memory=False, dtype=str)
d["gene"] = d["Description"].str.extract(r"GN=(\S+)")[0].fillna(d["Accession"])
cont = d["Contaminant"].astype(str).str.upper().isin(["TRUE", "1", "YES"]).to_numpy()

runs = []
for c in d.columns:
    m = re.match(r"^Abundance (F\d+) (?:Sample|Control) (\S+?)(?: KO)? (\d+)$", c)
    if not m:
        continue
    fid, geno, ext = m.groups()
    cnt = [x for x in d.columns if x.startswith(f"Abundances Count {fid} ")]
    fnd = [x for x in d.columns if re.match(rf"^Found in Sample in S\d+ {fid} ", x)]
    assert len(cnt) == 1 and len(fnd) == 1, (fid, cnt, fnd)
    runs.append(dict(run=fid, geno=geno, ext=int(ext), ab=c, cnt=cnt[0], fnd=fnd[0]))
R = pd.DataFrame(runs)
assert set(R.geno) == set(GENOTYPES), set(R.geno)
assert len(R) == 113, len(R)
ii = R.geno.isin(INTACT).to_numpy()
gi = {g: (R.geno == g).to_numpy() for g in GENOTYPES}

Ab = d[R.ab.tolist()].apply(pd.to_numeric, errors="coerce").to_numpy()
Cn = np.nan_to_num(d[R.cnt.tolist()].apply(pd.to_numeric, errors="coerce").to_numpy(), nan=0)
Fd = d[R.fnd.tolist()].to_numpy()
sig = ~np.isnan(Ab) & (Ab > 0)
cnt2 = Cn >= 2
cnt3 = Cn >= 3
high = Fd == "High"
genes = d.gene.to_numpy()
acc = d.Accession.to_numpy()


def row_of(accession):
    i = np.where(acc == accession)[0]
    assert len(i) == 1, (accession, i)
    return i[0]


REF = {"MANBAL": "Q9NQG1", "TMTC3": "Q6ZXV5", "TMTC2": "Q8N394", "CDH1": "P12830", "CDH3": "P22223",
       "CANX": "P27824", "CALR": "P27797"}
rows, flag_rows = [], []
for g, a in REF.items():
    i = row_of(a)
    for geno in GENOTYPES:
        m = gi[geno]
        rows.append(dict(gene=g, accession=a, genotype=geno, n_runs=int(m.sum()), signal=int(sig[i, m].sum()),
                         count_ge2=int(cnt2[i, m].sum()), high=int(high[i, m].sum())))
    flags = pd.Series(Fd[i][~ii & sig[i]]).value_counts().to_dict()
    flag_rows.append(dict(gene=g, deficient_runs_with_signal=int((~ii & sig[i]).sum()),
                          peak_found=int(flags.get("Peak Found", 0)), high=int(flags.get("High", 0)),
                          other=int(sum(v for k, v in flags.items() if k not in ("Peak Found", "High")))))
write_tsv(pd.DataFrame(rows), "pulldown_genotypes.tsv")
write_tsv(pd.DataFrame(flag_rows), "pulldown_flags.tsv")   # found-in-sample calls of signals in deficient runs

# ------------------------------------------------------------------ loss metrics for every protein
cf_sig = np.vstack([sig[:, gi[g]].mean(1) for g in GENOTYPES]).T  # proteins x 5 genotypes


def loss(M):
    return M[:, ii].mean(1) - M[:, ~ii].mean(1)


metrics = {
    "any_signal": loss(sig),
    "count_ge2": loss(cnt2),
    "count_ge3": loss(cnt3),
    "high": loss(high),
    "clone_balanced": cf_sig[:, :2].mean(1) - cf_sig[:, 2:].mean(1),
    "worst_pair": np.min(np.stack([cf_sig[:, a] - cf_sig[:, b] for a in range(2) for b in range(2, 5)], 1), 1),
}
intact_det = sig[:, ii].sum(1)
robust = ~cont & (intact_det >= 44)      # seen in at least 44 of the 48 TMTC3-intact runs
P = pd.DataFrame({"gene": genes, "accession": acc, "contaminant": cont, "robust": robust,
                  "intact_signal": sig[:, ii].sum(1), "deficient_signal": sig[:, ~ii].sum(1)})
for k, g in enumerate(GENOTYPES):
    P[f"frac_{g}"] = cf_sig[:, k]
for k, v in metrics.items():
    P[f"loss_{k}"] = v
P = P[~P.contaminant].drop(columns="contaminant").sort_values(["loss_any_signal", "gene"], ascending=[False, True])
write_tsv(P, "pulldown_proteins.tsv")

iM = row_of("Q9NQG1")
rk = []
for k, v in metrics.items():
    for lab, S in [("all", ~cont), ("robust", robust)]:
        s = pd.Series(v[S], index=genes[S])
        x = v[iM]
        others = s.drop("MANBAL").sort_values(ascending=False)
        rk.append(dict(metric=k, set=lab, n=int(S.sum()), manbal=round(float(x), 6),
                       rank=int((s > x + 1e-12).sum()) + 1, next_gene=others.index[0],
                       next_value=round(float(others.iloc[0]), 6)))
write_tsv(pd.DataFrame(rk), "pulldown_ranks.tsv")

# intensity: median abundance over the TMTC3-intact runs with signal, ranked from the faintest among robust proteins
med_int = np.nanmedian(np.where(sig[:, ii], Ab[:, ii], np.nan)[robust], axis=1)
mi = pd.Series(med_int, index=acc[robust])
iv = []
for g in ("MANBAL", "TMTC3", "CDH1"):
    v = float(mi[REF[g]])
    iv.append(dict(gene=g, median_intact_abundance=v, rank_from_faintest=int((mi < v).sum()) + 1, n_robust=int(robust.sum())))
write_tsv(pd.DataFrame(iv), "pulldown_intensity.tsv")

ex = []
for e in sorted(R.ext.unique()):
    m = (R.ext == e).to_numpy()
    ex.append(dict(extractant=e, intact_runs=int((m & ii).sum()), intact_signal=int(sig[iM, m & ii].sum()),
                   deficient_runs=int((m & ~ii).sum()), deficient_signal=int(sig[iM, m & ~ii].sum())))
write_tsv(pd.DataFrame(ex), "pulldown_extractants.tsv")

# Clone patterns: proteins kept (>= 0.85 of runs) in two genotypes and lost (<= 0.35) in the other three, for all
# ten ways to choose the three; the TMTC3-deficient pattern is one of them.
pat = []
for L3 in itertools.combinations(range(5), 3):
    K2 = [k for k in range(5) if k not in L3]
    m = ~cont & (cf_sig[:, list(L3)] <= 0.35).all(1) & (cf_sig[:, K2] >= 0.85).all(1)
    pat.append(dict(lost=",".join(GENOTYPES[k] for k in L3), kept=",".join(GENOTYPES[k] for k in K2),
                    tmtc3_pattern=[GENOTYPES[k] for k in L3] == DEFICIENT, n_proteins=int(m.sum()),
                    proteins=";".join(sorted(genes[m]))))
write_tsv(pd.DataFrame(pat), "pulldown_patterns.tsv")

# ------------------------------------------------------------------ whole-cell proteome (Table S11)
s11 = pd.read_excel(DL / "xie" / "mmc2.xlsx", sheet_name="Table S11", header=None, dtype=str).fillna("")
# two header rows: row 0 holds the column names (first "Accession"), row 1 the sample labels; proteins start at row 2
if s11.iat[0, 0] != "Accession" or s11.iat[1, 0] != "":
    raise RuntimeError("Table S11: unexpected header rows")
s11 = s11.iloc[2:]
s11 = s11[s11[0] != ""]
if s11[0].duplicated().any():
    raise RuntimeError("Table S11: duplicate accessions")
txt = s11.apply(lambda col: col.str.contains("GN=MANBAL|^MANBAL$|Q9NQG1", regex=True))
txt3 = s11.apply(lambda col: col.str.contains("GN=TMTC3|^TMTC3$|Q6ZXV5", regex=True))
write_tsv(pd.DataFrame([dict(table="S11", proteins=len(s11), manbal_rows=int(txt.any(axis=1).sum()),
                             tmtc3_rows=int(txt3.any(axis=1).sum()))]), "xie_wholecell.tsv")
print(pd.DataFrame(rk).to_string(index=False))
