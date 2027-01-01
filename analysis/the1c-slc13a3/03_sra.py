#!/usr/bin/env python3
"""SRA (Snaptron srav3h, about 316,000 human RNA-seq runs): where else is the THE1C -> SLC13A3 junction used?

Runs are labelled from their metadata text (sample attributes, sample title, experiment title, sample description and
sample name) with regular expressions applied to the metadata alone (junction counts play no part in the labels):
  cultured normal melanocyte: melanocyte / NHEM / HEMn / HEMa, excluding melanoma, nevus, stem-cell-derived,
                              differentiated, uveal and named melanoma lines, other cancer lines (CAL27, HBL), the
                              immortalized Hermes lines, BRAF V600E-transduced cells and ENPP1-/- patient cells;
  melanoma:                   melanoma or a named melanoma cell line;
  myeloid:                    macrophage, monocyte, dendritic cell or THP-1, excluding melanoma.
A run is informative for the lineage comparison when its reference MLANA or PMEL junction has at least 20 reads.
Runs cluster within studies (one study gives about half of the melanocyte runs), so the lineage proportions get 95%
intervals from resampling whole studies (10,000 draws, seeded), and the studies with a detected or positive run are
compared by Fisher's exact test. SRP106011 deposited about two runs per lesion; it is also summarized per lesion
(reads summed over the runs of a lesion, named in the sample title).
The same sequencing data deposited twice (under two studies, or as a superseded and a current submission) gives runs
with identical recount3 alignment totals; such runs are counted once, by their base-coverage total
(bc_auc.all_reads_all_bases), keeping the run of a named study first and then the lowest rail_id. The runs left out
are listed in sra_duplicate_runs.tsv.
Named studies are summarised separately: ENCODE skin melanocytes (SRP013565), NCI newborn melanocyte cultures
(SRP154388), common acquired nevi and primary melanomas (SRP106011), retina organotypic cultures (SRP172904) and the
Cancer Cell Line Encyclopedia (SRP186687).

Outputs (results/): sra_runs_with_reads.tsv, sra_melanocytes.tsv, sra_lineage_test.tsv, sra_lineage_runs.tsv,
sra_lineage_study_test.tsv, sra_named.tsv, ccle_lines.tsv, sra_counts.tsv, sra_duplicate_runs.tsv."""
import re
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from common import RES, SNAP, BIG, MIN_INFORMATIVE, MARKER_GENES, junction_table, call, marker_reads, wilson

TXT = ["sample_attributes", "sample_title", "experiment_title", "sample_description", "sample_name"]
FP = "bc_auc.all_reads_all_bases"   # recount3 base-coverage total: identical for the same data deposited twice
KEEP = ["rail_id", "external_id", "study", "study_title", "library_strategy", FP] + TXT
MC = re.compile(r"melanocyte|\bNHEM\b|\bHEMn\b|\bHEMa\b|\bHEM-", re.I)
MC_EXCL = re.compile(r"melanoma|nev(us|i)\b|naev|\biPS|iPSC|hESC|embryonic stem|\bESC\b|stem cell-derived|differentiat|"
                     r"\bA375\b|SK-?MEL|\bMNT-?1\b|uveal|oral cancer|\bCAL-?27\b|\bHBL\b|Hermes|BRAF ?v?600|"
                     r"ENPP1-/-", re.I)
UVEAL = re.compile(r"uveal|ocular|choroid|conjunctival", re.I)
MEL = re.compile(r"melanoma|SK-?MEL|\bA375\b|\bA2058\b|\bWM\d|\b501[- ]?mel", re.I)
MYE = re.compile(r"macrophage|monocyte|dendritic|\bTHP-?1\b", re.I)
NAMED = {"SRP013565": "ENCODE", "SRP154388": "NCI_melanocyte", "SRP106011": "nevus_melanoma",
         "SRP172904": "retina", "SRP186687": "CCLE"}

J = junction_table("srav3h")
marks = {g: marker_reads("srav3h", g) for g in MARKER_GENES}
with_reads = set(J.index[J.reads >= 1])

# Pre-filter the 1.1 GB metadata table with grep (fast) to rows that could match any label or study, or that have
# junction reads; the exact labels are then assigned in pandas on the named text columns, so the result is the same
# as labelling every row.
pre = BIG / "srav3h_samples_prefiltered.tsv"
words = ["melanocyte", "NHEM", "HEMn", "HEMa", "HEM-", "melanoma", "SK-?MEL", "A375", "A2058", "WM[0-9]",
         "501[- ]?mel", "macrophage", "monocyte", "dendritic", "THP-?1"] + list(NAMED)
pat = BIG / "srav3h_prefilter_patterns.txt"
pat.write_text("\n".join(words + [f"^{r}\t" for r in sorted(with_reads)]) + "\n")
src = SNAP / "srav3h_samples.tsv"
subprocess.run(f"(head -n 1 {src}; tail -n +2 {src} | grep -i -E -f {pat}) > {pre}.part && mv {pre}.part {pre}",
               shell=True, check=True)
n_total = int(subprocess.run(f"tail -n +2 {src} | wc -l", shell=True, check=True, capture_output=True,
                             text=True).stdout)
print("metadata rows:", n_total, flush=True)
parts = []
n_rows = 0
reader = pd.read_csv(pre, sep="\t", usecols=KEEP, dtype=str, quoting=3, chunksize=50000, on_bad_lines="warn")
for ch in reader:
    n_rows += len(ch)
    ch["rail_id"] = pd.to_numeric(ch["rail_id"], errors="coerce")
    bad = ch.rail_id.isna().sum()
    if bad:
        print(f"WARNING: {bad} metadata rows without a numeric rail_id skipped", flush=True)
    ch = ch.dropna(subset=["rail_id"]).copy()
    ch["rail_id"] = ch["rail_id"].astype(int)
    txt = ch[TXT].fillna("").agg(" ".join, axis=1)
    ch["is_melanocyte"] = txt.str.contains(MC) & ~txt.str.contains(MC_EXCL)
    ch["is_melanoma"] = txt.str.contains(MEL)
    ch["is_uveal"] = txt.str.contains(UVEAL)
    ch["is_myeloid"] = txt.str.contains(MYE) & ~ch["is_melanoma"]
    ch["named"] = ch["study"].map(NAMED)
    keep = ch.is_melanocyte | ch.is_melanoma | ch.is_myeloid | ch.named.notna() | ch.rail_id.isin(with_reads)
    parts.append(ch[keep])
M = pd.concat(parts).drop_duplicates("rail_id").set_index("rail_id").sort_index()
print("pre-filtered rows read:", n_rows, "kept:", len(M), flush=True)

# count the same data once: keep a named-study run first, then the lowest rail_id
M = M.assign(_unnamed=M["named"].isna()).reset_index().sort_values(["_unnamed", "rail_id"])
dup = M[FP].notna() & M.duplicated(FP, keep="first")
first = M[~dup & M[FP].notna()].set_index(FP)
D = M[dup].copy()
D["kept_rail_id"] = D[FP].map(first["rail_id"])
D["kept_external_id"] = D[FP].map(first["external_id"])
D["kept_study"] = D[FP].map(first["study"])
if D.kept_rail_id.isna().any():
    raise RuntimeError("a duplicate run has no kept run")
D["informative"] = pd.concat([marks[g].reindex(D.rail_id).fillna(0) for g in MARKER_GENES], axis=1) \
    .max(axis=1).values >= MIN_INFORMATIVE
D[["rail_id", "external_id", "study", "kept_rail_id", "kept_external_id", "kept_study", "is_melanocyte",
   "is_melanoma", "is_myeloid", "informative", FP]].sort_values("rail_id") \
    .to_csv(RES / "sra_duplicate_runs.tsv", sep="\t", index=False)
M = M[~dup].drop(columns=["_unnamed", FP]).set_index("rail_id").sort_index()
print("runs counted once (duplicates left out):", len(D), flush=True)
pd.DataFrame([dict(metadata_rows=n_total, runs_with_junction_reads=len(with_reads), duplicate_runs_removed=len(D))]) \
    .to_csv(RES / "sra_counts.tsv", sep="\t", index=False)
missing = with_reads - set(M.index)
if missing:
    print(f"WARNING: {len(missing)} runs with junction reads have no metadata row", flush=True)

M = M.join(J, how="left")
M = call(M)
for g in MARKER_GENES:
    M[f"{g}_reads"] = marks[g].reindex(M.index).fillna(0)
M["informative"] = M[[f"{g}_reads" for g in MARKER_GENES]].max(axis=1) >= MIN_INFORMATIVE
short = lambda s: s.fillna("").str.replace(r"\s+", " ", regex=True).str.slice(0, 160)
cols = ["external_id", "study", "reads", "acceptor_total", "donor_total", "share", "detected", "positive",
        "MLANA_reads", "PMEL_reads", "informative", "is_melanocyte", "is_melanoma", "is_myeloid", "named"]

# all runs with any junction read
R = M[M.reads >= 1].copy()
R["study_title"] = short(R.study_title)
R["sample_title"] = short(R.sample_title)
R["sample_attributes"] = short(R.sample_attributes)
R.reset_index()[["rail_id"] + cols + ["study_title", "sample_title", "sample_attributes"]] \
    .sort_values("rail_id").to_csv(RES / "sra_runs_with_reads.tsv", sep="\t", index=False)
print("runs with >=1 / >=2 / >=5 reads:", len(R), int((R.reads >= 2).sum()), int((R.reads >= 5).sum()), flush=True)
print("   of the >=5 runs, melanoma-labelled:", int(R[R.reads >= 5].is_melanoma.sum()), flush=True)

# cultured normal melanocytes
mc = M[M.is_melanocyte].copy()
mc["sample_title"] = short(mc.sample_title)
mc["sample_attributes"] = short(mc.sample_attributes)
mc.reset_index()[["rail_id"] + cols + ["sample_title", "sample_attributes"]].sort_values("rail_id") \
    .to_csv(RES / "sra_melanocytes.tsv", sep="\t", index=False)

def study_boot(g, col, draws=10000, seed=7):
    """95% interval of the pooled proportion of `col`, resampling whole studies with replacement."""
    s = g.groupby("study")[col].agg(["size", "sum"])
    idx = np.random.default_rng(seed).integers(0, len(s), (draws, len(s)))
    f = s["sum"].values[idx].sum(axis=1) / s["size"].values[idx].sum(axis=1)
    return tuple(np.percentile(f, [2.5, 97.5]))


rows = []
for name, g in [("melanocyte_all", M[M.is_melanocyte]), ("melanocyte_informative", M[M.is_melanocyte & M.informative]),
                ("melanoma_all", M[M.is_melanoma]), ("melanoma_informative", M[M.is_melanoma & M.informative])]:
    lo_d, hi_d = wilson(int(g.detected.sum()), len(g))
    lo_p, hi_p = wilson(int(g.positive.sum()), len(g))
    clo_d, chi_d = study_boot(g, "detected")
    clo_p, chi_p = study_boot(g, "positive")
    rows.append(dict(set=name, n=len(g), studies=g.study.nunique(), detected=int(g.detected.sum()),
                     positive=int(g.positive.sum()), frac_det=g.detected.mean(), det_lo=lo_d, det_hi=hi_d,
                     frac_pos=g.positive.mean(), pos_lo=lo_p, pos_hi=hi_p,
                     det_lo_study=clo_d, det_hi_study=chi_d, pos_lo_study=clo_p, pos_hi_study=chi_p,
                     studies_with_detection=g[g.detected].study.nunique(),
                     studies_with_positive=g[g.positive].study.nunique(), max_reads=g.reads.max(),
                     largest_study_runs=int(g.study.value_counts().iloc[0]),
                     largest_study=g.study.value_counts().index[0],
                     n_uveal=int(g.is_uveal.sum()), uveal_detected=int((g.is_uveal & g.detected).sum()),
                     uveal_positive=int((g.is_uveal & g.positive).sum()),
                     median_MLANA=g.MLANA_reads.median(), median_PMEL=g.PMEL_reads.median()))
lt = pd.DataFrame(rows)
lt.to_csv(RES / "sra_lineage_test.tsv", sep="\t", index=False)
st = []
a, b = lt.set_index("set").loc["melanocyte_informative"], lt.set_index("set").loc["melanoma_informative"]
for col in ["detection", "positive"]:
    ka, kb = int(a[f"studies_with_{col}"]), int(b[f"studies_with_{col}"])
    st.append(dict(outcome=col, melanocyte_studies=int(a.studies), melanocyte_with=ka, melanoma_studies=int(b.studies),
                   melanoma_with=kb, fisher_p=fisher_exact([[ka, int(a.studies) - ka], [kb, int(b.studies) - kb]])[1]))
pd.DataFrame(st).to_csv(RES / "sra_lineage_study_test.tsv", sep="\t", index=False)
lin = M[M.is_melanocyte | M.is_melanoma]
lin.reset_index()[["rail_id", "external_id", "study", "reads", "share", "detected", "positive", "MLANA_reads",
                   "PMEL_reads", "informative", "is_melanocyte", "is_melanoma"]].sort_values("rail_id") \
    .to_csv(RES / "sra_lineage_runs.tsv", sep="\t", index=False)
print(lt.to_string(), flush=True)

# named studies and labelled groups
def summ(label, g):
    return dict(set=label, n=len(g), any=int((g.reads >= 1).sum()), det=int((g.reads >= 2).sum()),
                ge5=int((g.reads >= 5).sum()), positive=int(g.positive.sum()), max_reads=g.reads.max(),
                share_at_max=g.loc[g.reads.idxmax(), "share"] if len(g) and g.reads.max() > 0 else np.nan,
                bin0=int((g.reads == 0).sum()), bin1=int((g.reads == 1).sum()),
                bin2_4=int(g.reads.between(2, 4).sum()), bin5=int((g.reads >= 5).sum()))


rows = []
enc = M[(M.named == "ENCODE") & M.is_melanocyte]
for r, x in enc.iterrows():
    age = re.search(r"age;;([^|]+)", x.sample_attributes or "")
    rows.append(dict(set=f"ENCODE_melanocyte_{x.external_id}", n=1, any=int(x.reads >= 1), det=int(x.reads >= 2),
                     ge5=int(x.reads >= 5), positive=int(x.positive), max_reads=x.reads, share_at_max=x.share,
                     note=age.group(1) if age else ""))
adult = enc.sample_attributes.str.contains("dev stage;;adult", na=False)
rows.append(summ("ENCODE_adult_melanocytes", enc[adult]))
rows.append(summ("ENCODE_child_melanocytes", enc[~adult]))
rows.append(summ("NCI_melanocyte_cultures", M[M.named == "NCI_melanocyte"]))
nm = M[M.named == "nevus_melanoma"]
rows.append(summ("SRP106011_nevus", nm[nm.sample_attributes.str.contains("tissue;;common acquired nevus", na=False)]))
rows.append(summ("SRP106011_primary_melanoma", nm[nm.sample_attributes.str.contains("tissue;;primary melanoma", na=False)]))
nm = nm.assign(lesion=nm.sample_title.str.extract(r"\(([^)]+)\)\s*$")[0])
if nm.lesion.isna().any():
    raise RuntimeError("SRP106011 run without a lesion name in its sample title")
for tis, lab in [("common acquired nevus", "nevus"), ("primary melanoma", "primary_melanoma")]:
    x = nm[nm.sample_attributes.str.contains(f"tissue;;{tis}", na=False)]
    les = x.groupby("lesion")[["reads", "acceptor_total", "donor_total"]].sum(min_count=1)
    les["share"] = les["reads"] / les[["acceptor_total", "donor_total"]].max(axis=1).replace(0, np.nan)
    les = call(les)
    rows.append(summ(f"SRP106011_{lab}_lesions", les) | dict(note=f"runs per lesion {len(x) / len(les):.2f}"))
for r, x in M[M.named == "retina"].iterrows():
    tr = re.search(r"treatment;;([^|]+)", x.sample_attributes or "")
    rows.append(dict(set=f"retina_{x.external_id}", n=1, any=int(x.reads >= 1), det=int(x.reads >= 2),
                     ge5=int(x.reads >= 5), positive=int(x.positive), max_reads=x.reads, share_at_max=x.share,
                     note=tr.group(1) if tr else ""))
ret = M[M.named == "retina"]
kd = ret.sample_attributes.str.contains("treatment;;PRPF31 siRNA", na=False)
rows.append(summ("retina_PRPF31_knockdown", ret[kd]))
rows.append(summ("retina_control", ret[~kd]))
rows.append(summ("myeloid_labelled", M[M.is_myeloid]))
my5 = M[M.is_myeloid & (M.reads >= 5)]
stim = my5[TXT + ["study_title"]].fillna("").agg(" ".join, axis=1).str.contains(r"\bTPA\b|\bLPS\b", regex=True)
rows.append(dict(set="myeloid_ge5_TPA_or_LPS", n=len(my5), any=int(stim.sum())))
named = pd.DataFrame(rows)
named.to_csv(RES / "sra_named.tsv", sep="\t", index=False)
print(named.to_string(), flush=True)

# CCLE lines
cc = M[M.named == "CCLE"].copy()
cc["cell_line"] = cc.sample_attributes.str.extract(r"cell_line;;([^|]+)")[0]
cc["disease"] = cc.sample_attributes.str.extract(r"disease;;([^|]+)")[0]
cc["tissue"] = cc.sample_attributes.str.extract(r"tissue;;([^|]+)")[0]
cc["melanoma_line"] = cc.disease.fillna("").str.contains("melanoma", case=False)
cc.reset_index()[["rail_id", "external_id", "cell_line", "disease", "tissue", "melanoma_line", "reads", "share",
                  "MLANA_reads", "PMEL_reads", "positive"]] \
    .sort_values(["reads", "cell_line"], ascending=[False, True]).to_csv(RES / "ccle_lines.tsv", sep="\t", index=False)
c5 = cc[cc.reads >= 5]
print("CCLE runs", len(cc), "lines", cc.cell_line.nunique(), "melanoma lines", cc[cc.melanoma_line].cell_line.nunique(),
      "; >=5 reads:", c5.cell_line.nunique(), "lines, melanoma", int(c5.melanoma_line.sum()), flush=True)
print(c5.sort_values("reads", ascending=False)[["cell_line", "disease", "reads", "share"]].to_string(), flush=True)
print("done", flush=True)
