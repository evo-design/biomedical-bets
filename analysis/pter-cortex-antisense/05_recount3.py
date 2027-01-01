"""GTEx brain samples as processed by recount3: does the cortical excess of PTER RNA follow PTER or C1QL3 splicing?

Inputs (DATA/pter-cortex-antisense/recount3/, public recount3 release files for the GTEx BRAIN project):
  gtex.gene_sums.BRAIN.G026.gz, human.gene_sums.G026.gtf.gz   gene coverage (GENCODE v26) and union-exon lengths
  gtex.junctions.BRAIN.ALL.{ID,RR,MM}.gz                      junction coordinates and per-sample read counts
  gtex.gtex.BRAIN.MD.gz                                        GTEx sample attributes (tissue, donor)
Outputs (results/):
  recount3_samples.tsv      per sample: tissue, donor, PTER and C1QL3 TPM, reads on the five junctions
  recount3_duplicates.tsv   repeated recount3 entries of one GTEx sample, removed (with their differences from the kept copy)
  recount3_paired.tsv       donors with both cortex and caudate: per-donor medians compared (larger / same / smaller)
  recount3_spearman.tsv     within-tissue Spearman correlations of PTER TPM with the junction counts
  recount3_depth.tsv        the paired and Spearman checks with junction reads per million mapped reads (SMMPPD)
TPM = (coverage / union-exon length) / sum over all genes * 10^6, per sample. Junctions are 1-based intron coordinates.
"""
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense" / "recount3"
RES = A / "results"
RES.mkdir(exist_ok=True)
PTER, C1QL3 = "ENSG00000165983", "ENSG00000165985"
JUNC = {  # name: (start, end, strand), 1-based intron
    "PTER_3_4": (16484817, 16486351, "+"), "PTER_4_5": (16486618, 16505019, "+"), "PTER_5_6": (16505161, 16511045, "+"),
    "C1QL3_J": (16514708, 16520477, "-"), "short_J": (16437048, 16486351, "+"),
}
CTX, CAU = "Brain - Cortex", "Brain - Caudate (basal ganglia)"

# ---- gene TPM
lengths = {}
with gzip.open(D / "human.gene_sums.G026.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t")
        if x[2] != "gene":
            continue
        gid = x[8].split('gene_id "')[1].split('"')[0]
        lengths[gid] = int(x[5])
gs = pd.read_csv(D / "gtex.gene_sums.BRAIN.G026.gz", sep="\t", comment="#", index_col=0)
L = pd.Series(lengths).reindex(gs.index)
if L.isna().any():
    raise SystemExit(f"{int(L.isna().sum())} genes without a length in the G026 annotation")
rate = gs.div(L, axis=0)
tpm = rate.div(rate.sum(axis=0), axis=1) * 1e6
pick = {g: [i for i in tpm.index if i.startswith(g + ".")] for g in (PTER, C1QL3)}
for g, ids in pick.items():
    if len(ids) != 1:
        raise SystemExit(f"gene {g} matched {ids}")
G = pd.DataFrame({"PTER": tpm.loc[pick[PTER][0]], "C1QL3": tpm.loc[pick[C1QL3][0]]})
G.index.name = "external_id"
del gs, rate, tpm
print("gene sums samples", len(G), flush=True)

# ---- junction counts
rail = pd.read_csv(D / "gtex.junctions.BRAIN.ALL.ID.gz", sep="\t")["rail_id"].to_numpy()
rr = pd.read_csv(D / "gtex.junctions.BRAIN.ALL.RR.gz", sep="\t", usecols=["chromosome", "start", "end", "strand"],
                 dtype={"chromosome": str})
rr = rr[rr.chromosome == "chr10"]
rows = {}
for name, (s, e, st) in JUNC.items():
    hit = rr.index[(rr.start == s) & (rr.end == e) & (rr.strand == st)]
    if len(hit) != 1:
        raise SystemExit(f"junction {name} found {len(hit)} times in RR")
    rows[int(hit[0]) + 1] = name   # Matrix Market rows are 1-based in RR order
del rr
print("junction rows", rows, flush=True)
want = " ".join(str(r) for r in sorted(rows))
awk = ("BEGIN{n=split(\"" + want + "\",a,\" \"); for(i=1;i<=n;i++) k[a[i]]=1} "
       "/^%/{next} !h{h=1; next} ($1 in k){print}")
cmd = f"zcat {D / 'gtex.junctions.BRAIN.ALL.MM.gz'} | awk '{awk}'"
out = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, capture_output=True, text=True).stdout
mm = pd.DataFrame([list(map(int, ln.split())) for ln in out.splitlines()], columns=["row", "col", "count"])
if mm.empty:
    raise SystemExit("no junction counts extracted")
mm["junction"] = mm.row.map(rows)
mm["rail_id"] = rail[mm.col.to_numpy() - 1]
J = mm.pivot_table(index="rail_id", columns="junction", values="count", aggfunc="sum")

# ---- samples
md = pd.read_csv(D / "gtex.gtex.BRAIN.MD.gz", sep="\t", usecols=["rail_id", "external_id", "SUBJID", "SMTSD"])
S = md.set_index("rail_id").join(J).fillna({k: 0 for k in JUNC})
for k in JUNC:
    if k not in S:
        S[k] = 0.0
S = S.join(G, on="external_id")
if S[["PTER", "C1QL3"]].isna().any().any():
    raise SystemExit("samples without gene sums")
S["PTER_J"] = S.PTER_3_4 + S.PTER_4_5 + S.PTER_5_6
S = S.reset_index().sort_values("rail_id")
# recount3 lists some GTEx samples (one sample ID) more than once, as <sample>.1, .2, and .3; each sample counts once
# (the copy with the lowest rail_id is kept). The copies must share donor and tissue; the table records how far each
# removed copy's values lie from the kept copy's.
S["sample"] = S.external_id.str.replace(r"\.\d+$", "", regex=True)
if (S.groupby("sample")[["SUBJID", "SMTSD"]].nunique() > 1).any().any():
    raise SystemExit("repeated recount3 entries of one GTEx sample differ in donor or tissue")
dup = S["sample"].duplicated(keep="first")
kept = S[~dup].set_index("sample")
D_ = S[dup][["rail_id", "external_id", "sample", "SMTSD"]].copy()
D_["kept_rail_id"] = kept.loc[D_["sample"], "rail_id"].to_numpy()
for k in ["PTER", "C1QL3"]:
    D_[f"{k}_rel_diff"] = (S.loc[dup, k].to_numpy() / kept.loc[D_["sample"], k].to_numpy()) - 1
D_["junction_reads_abs_diff"] = np.abs(S.loc[dup, list(JUNC)].to_numpy()
                                       - kept.loc[D_["sample"], list(JUNC)].to_numpy()).sum(axis=1)
D_.drop(columns="sample").to_csv(RES / "recount3_duplicates.tsv", sep="\t", index=False, float_format="%.6g")
print("repeated entries removed:", int(dup.sum()), "of", len(S), flush=True)
print(D_.to_string(), flush=True)
S = S[~dup].drop(columns="sample")
S.to_csv(RES / "recount3_samples.tsv", sep="\t", index=False, float_format="%.6g")

ctx, cau = S[S.SMTSD == CTX], S[S.SMTSD == CAU]
prow = []
for f in ["PTER", "C1QL3", "PTER_J", "C1QL3_J", "short_J"]:
    a = ctx.groupby("SUBJID")[f].median()
    b = cau.groupby("SUBJID")[f].median()
    common = a.index.intersection(b.index)
    a, b = a[common], b[common]
    prow.append(dict(feature=f, donors=len(common), cortex_median=a.median(), caudate_median=b.median(),
                     larger=int((a > b).sum()), same=int((a == b).sum()), smaller=int((a < b).sum())))
pd.DataFrame(prow).to_csv(RES / "recount3_paired.tsv", sep="\t", index=False, float_format="%.6g")

srow = []
for t in [CTX, "Brain - Frontal Cortex (BA9)", CAU]:
    x = S[S.SMTSD == t]
    for f in ["C1QL3_J", "PTER_J"]:
        srow.append(dict(tissue=t, samples=len(x), feature=f, rho=spearmanr(x.PTER, x[f]).correlation,
                         samples_short_J_zero=int((x.short_J == 0).sum())))
pd.DataFrame(srow).to_csv(RES / "recount3_spearman.tsv", sep="\t", index=False, float_format="%.6g")

# Sensitivity to sequencing depth: junction reads per million mapped reads (GTEx attribute SMMPPD); samples without
# that attribute are left out of this check only. "value" is the Spearman rho, or the median mapped reads in millions.
depth = pd.read_csv(D / "gtex.gtex.BRAIN.MD.gz", sep="\t", usecols=["rail_id", "SMMPPD"]).set_index("rail_id").SMMPPD
Sd = S.join(depth, on="rail_id").dropna(subset=["SMMPPD"])
for k in ["PTER_J", "C1QL3_J"]:
    Sd[k + "_per_M"] = Sd[k] / Sd.SMMPPD * 1e6
drow = []
for f in ["PTER_J_per_M", "C1QL3_J_per_M"]:
    a = Sd[Sd.SMTSD == CTX].groupby("SUBJID")[f].median()
    b = Sd[Sd.SMTSD == CAU].groupby("SUBJID")[f].median()
    common = a.index.intersection(b.index)
    a, b = a[common], b[common]
    drow.append(dict(analysis="paired cortex vs caudate", tissue="", feature=f, n=len(common),
                     larger=int((a > b).sum()), same=int((a == b).sum()), smaller=int((a < b).sum()), value=np.nan))
for t in [CTX, "Brain - Frontal Cortex (BA9)"]:
    x = Sd[Sd.SMTSD == t]
    for f in ["C1QL3_J_per_M", "PTER_J_per_M"]:
        drow.append(dict(analysis="Spearman with PTER TPM", tissue=t, feature=f, n=len(x), larger=np.nan, same=np.nan,
                         smaller=np.nan, value=spearmanr(x.PTER, x[f]).correlation))
drow.append(dict(analysis="median mapped reads (millions)", tissue=CTX, feature="SMMPPD", n=int((Sd.SMTSD == CTX).sum()),
                 larger=np.nan, same=np.nan, smaller=np.nan, value=Sd[Sd.SMTSD == CTX].SMMPPD.median() / 1e6))
drow.append(dict(analysis="median mapped reads (millions)", tissue=CAU, feature="SMMPPD", n=int((Sd.SMTSD == CAU).sum()),
                 larger=np.nan, same=np.nan, smaller=np.nan, value=Sd[Sd.SMTSD == CAU].SMMPPD.median() / 1e6))
pd.DataFrame(drow).to_csv(RES / "recount3_depth.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(drow).to_string())
print(pd.DataFrame(prow).to_string())
print(pd.DataFrame(srow).to_string())
