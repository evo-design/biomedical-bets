"""Step 01: sample designs, junction k-mers and the list of SRA runs whose reads are counted.

Writes results/tables/:
  masters_design.tsv     MASTERS runs of subjects with a biopsy before (1) and after (3) training: run, arm, subject, biopsy
  gse224900_design.tsv   GSE224900 fasted biopsies at baseline, after 2 weeks of treatment and after 5 days of bed rest
  kmers12.tsv            12 + 12 nt junction 24-mers for INSR exon 11 and FAS exon 6 (MASTERS and the MILES check)
  kmers24.tsv            INSR exon 11 junction 24-mers with 8 to 16 nt on each side (GSE224900)
  count_jobs.tsv         run, cohort, k-mer set, spots, number of FASTQ files (for the read-count check)
"""
import gzip
import re

import pandas as pd

from common import C1_RUNS, IN, TAB, genome, read_tsv, revcomp

# ---------------- MASTERS (GEO GSE157585, SRA SRP280348) ----------------
ena = read_tsv(IN / "meta" / "ena_SRP280348.tsv")
m = ena.sample_title.str.extract(r"(metPRT|plaPRT)_Subject-(\w+)_Biopsy-(\d)")
ena = ena.assign(arm=m[0], subject=m[1], biopsy=m[2]).dropna(subset=["arm"])
ena["biopsy"] = ena.biopsy.astype(int)
ena = ena[ena.biopsy.isin([1, 3])]
assert not ena.duplicated(["arm", "subject", "biopsy"]).any()
both = ena.groupby(["arm", "subject"]).biopsy.transform("nunique") == 2
des = ena[both].sort_values(["arm", "subject", "biopsy"])[["run_accession", "arm", "subject", "biopsy"]]
des = des.rename(columns={"run_accession": "run"})
assert len(des) == 94, len(des)
des.to_csv(TAB / "masters_design.tsv", sep="\t", index=False)
print("MASTERS paired subjects:", des.groupby("arm").subject.nunique().to_dict())

# ---------------- GSE224900 (PRJNA933087): sample annotation from the GEO SOFT file ----------------
rows, cur = [], None
with gzip.open(IN / "meta" / "GSE224900_family.soft.gz", "rt") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE = "):
            cur = {"gsm": line.split(" = ")[1]}
            rows.append(cur)
        elif cur is not None and line.startswith("!Sample_title = "):
            cur["title"] = line.split(" = ", 1)[1]
        elif cur is not None and line.startswith("!Sample_characteristics_ch1 = "):
            k, v = line.split(" = ", 1)[1].split(": ", 1)
            cur[k.lower()] = v
soft = pd.DataFrame(rows)
TP = {"Pre bed rest": "pre", "After 2 weeks of treatment": "wk2", "Post 5d bed rest": "post"}
# subjects are numbered from the sample titles (19565X<k>): each subject's block starts with its baseline biopsy
soft["order"] = soft.title.map(lambda t: tuple(int(x) for x in re.match(r"(\d+)X(\d+)", t).groups()))
soft = soft.sort_values("order", kind="stable").reset_index(drop=True)
sid, prev, subj = 0, None, []
for _, r in soft.iterrows():
    if r.time == "Pre bed rest":
        sid += 1
        prev = (r.age, r.sex, r.treatment)
    if prev != (r.age, r.sex, r.treatment):
        raise ValueError(f"subject block inconsistency at {r.title}")
    subj.append(f"S{sid:02d}")
soft["subject"] = subj
e2 = read_tsv(IN / "meta" / "ena_PRJNA933087.tsv")
g = soft[soft.time.isin(TP)].merge(e2[["run_accession", "sample_alias"]], left_on="gsm", right_on="sample_alias",
                                     how="left", validate="one_to_one")
assert g.run_accession.notna().all() and len(g) == 57, len(g)
g = g.assign(timepoint=g.time.map(TP), arm=g.treatment).rename(columns={"run_accession": "run"})
g[["run", "gsm", "title", "subject", "arm", "age", "sex", "timepoint"]].to_csv(
    TAB / "gse224900_design.tsv", sep="\t", index=False)
print("GSE224900 subjects:", g.groupby("arm").subject.nunique().to_dict(), "runs:", len(g))

# ---------------- junction k-mers ----------------
# 12 + 12 nt: the last 12 nt of the left exon and the first 12 nt of the right exon (plus strand), both orientations
J12 = {"INSR_ex11": {"skip": ("chr19", 7143090, 7152726), "inc_a": ("chr19", 7143090, 7150497),
                     "inc_b": ("chr19", 7150532, 7152726)},
       "FAS_ex6": {"skip": ("chr10", 89010600, 89011999), "inc_a": ("chr10", 89010600, 89010753),
                   "inc_b": ("chr10", 89010815, 89011999)}}
k12 = []
for ev, d in J12.items():
    for j, (ch, L, R) in d.items():
        k = genome(ch, L - 11, L) + genome(ch, R, R + 11)
        k12 += [(ev, j, k, "plus"), (ev, j, revcomp(k), "minus")]
assert len({r[2] for r in k12}) == len(k12)
pd.DataFrame(k12, columns=["event", "junction", "kmer", "orientation"]).to_csv(TAB / "kmers12.tsv", sep="\t", index=False)

# 24 nt with 8 to 16 nt from each exon (INSR only); none may occur in unspliced genomic sequence or in two junctions
EX12_END, EX11_S, EX11_E, EX10_S = 7143090, 7150497, 7150532, 7152726
ex12 = genome("chr19", EX12_END - 40, EX12_END)
ex11 = genome("chr19", EX11_S, EX11_E)
ex10 = genome("chr19", EX10_S, EX10_S + 40)
region = genome("chr19", 7142990, 7152830)
k24 = []
for name, (Ls, Rs) in {"skip_e12_e10": (ex12, ex10), "inc_e12_e11": (ex12, ex11), "inc_e11_e10": (ex11, ex10)}.items():
    for left in range(8, 17):
        km = Ls[-left:] + Rs[:24 - left]
        k24 += [(km, name), (revcomp(km), name)]
names = {}
for km, n in k24:
    names.setdefault(km, set()).add(n)
assert all(len(v) == 1 for v in names.values())
assert all(km not in region and revcomp(km) not in region for km, _ in k24)
pd.DataFrame(k24, columns=["kmer", "junction"]).to_csv(TAB / "kmers24.tsv", sep="\t", index=False)
print("k-mers:", len(k12), "(12 + 12)", len(k24), "(24, INSR)")

# ---------------- runs to count ----------------
spots = pd.concat([read_tsv(IN / "meta" / f) for f in ("ena_SRP280348.tsv", "ena_PRJNA933087.tsv", "ena_SRP126485.tsv")])
spots = spots.drop_duplicates("run_accession").set_index("run_accession")
jobs = ([(r, "masters", "kmers12") for r in des.run] + [(r, "gse224900", "kmers24") for r in g.run]
        + [(r, "miles", "kmers12") for r in C1_RUNS])
jobs = pd.DataFrame(jobs, columns=["run", "cohort", "kmers"])
jobs["spots"] = jobs.run.map(spots.read_count).astype(int)
jobs["n_fastq"] = jobs.run.map(spots.fastq_bytes.astype(str).str.count(";") + 1).astype(int)
jobs.to_csv(TAB / "count_jobs.tsv", sep="\t", index=False)
print("runs to count:", jobs.cohort.value_counts().to_dict())
