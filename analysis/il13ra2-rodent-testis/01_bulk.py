"""Bulk RNA-seq: IL13RA2 and the germ-cell marker DDX4 in the testis of humans and other mammals.

Inputs (fetch_data.sh): Cardoso-Moreira et al. 2019 RPKM tables (six species), Ensembl 75 one-to-one orthologs, GTEx v8
gene TPM, rat BodyMap testis FPKM (GSE53960), Brawand et al. 2011 through Expression Atlas (E-GEOD-30352), Merkin et
al. 2012 Cufflinks tables (GSE41637) with UCSC gene models, and Human Protein Atlas single-cell RNA by cell type.
Outputs: results/*.tsv (see README).
"""
import gzip
import re
import subprocess
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import ADULT_TESTIS, CM_SPECIES, HUMAN, IN, ORTH_FILE, RES, RODENT_SYMBOL, log, prenatal, read_orthologs

o2o = read_orthologs()
GENES = list(HUMAN)


def sp_id(sp, g):
    hs = HUMAN[g]
    return hs if sp == "human" else o2o[sp][hs]


# ------------------------------------------------------------------ 1. Cardoso-Moreira et al. 2019 (testis)
def stage_of(col):
    return col[len("Testis."):].rsplit(".", 1)[0]


rows, stage_rows = [], []
for sp, fn in CM_SPECIES.items():
    df = pd.read_csv(IN / "cm" / f"{fn}.RPKM.txt", sep=" ", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    cols = [c for c in df.columns if c.startswith("Testis.")]
    if not cols:
        raise SystemExit(f"CM: no testis columns for {sp}")
    if sp == "opossum":  # stage labels are days; adults are the two oldest sampled stages
        days = sorted({float(stage_of(c)) for c in cols})
        adult = {s for s in {stage_of(c) for c in cols} if float(s) in days[-2:]}
    else:
        adult = ADULT_TESTIS[sp]
    for g in GENES:
        gid = sp_id(sp, g)
        if gid not in df.index:
            raise SystemExit(f"CM: {g} ({gid}) missing for {sp}")
        v = pd.to_numeric(df.loc[gid, cols])
        for c in cols:
            rows.append(dict(species=sp, gene=g, gene_id=gid, sample=c, stage=stage_of(c), adult=stage_of(c) in adult,
                             rpkm=float(v[c])))
    stages = list(dict.fromkeys(stage_of(c) for c in cols))
    for k, st in enumerate(stages):
        cc = [c for c in cols if stage_of(c) == st]
        rec = dict(species=sp, stage=st, stage_index=k, n_stages=len(stages), n=len(cc), adult=st in adult,
                   prenatal=(sp != "opossum") and prenatal(st))
        for g in GENES:
            rec[f"{g}_median_rpkm"] = float(pd.to_numeric(df.loc[sp_id(sp, g), cc]).median())
        stage_rows.append(rec)
    log("CM", sp, len(cols), "testis samples;", sum(stage_of(c) in adult for c in cols), "adult")
CMs = pd.DataFrame(rows)
CMs.to_csv(RES / "cm_testis_samples.tsv", sep="\t", index=False)
pd.DataFrame(stage_rows).to_csv(RES / "cm_testis_stages.tsv", sep="\t", index=False)
summ = (CMs[CMs.adult].groupby(["species", "gene"]).agg(n=("rpkm", "size"), median_rpkm=("rpkm", "median"))
        .reset_index())
summ.to_csv(RES / "cm_adult_testis_summary.tsv", sep="\t", index=False)
log(summ.to_string())

# ------------------------------------------------------------------ 2. GTEx v8 (all tissues, IL13RA2 and DDX4)
att = pd.read_csv(IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                  usecols=["SAMPID", "SMTSD"])
tis_of = dict(zip(att.SAMPID, att.SMTSD))
want = {v: k for k, v in HUMAN.items()}
vals = {}
with gzip.open(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    samples = f.readline().rstrip("\n").split("\t")[2:]
    for line in f:
        gid = line[:line.index("\t")].split(".")[0]
        if gid in want:
            vals[want[gid]] = np.asarray(line.rstrip("\n").split("\t")[2:], dtype=float)
if set(vals) != set(HUMAN):
    raise SystemExit(f"GTEx genes missing: {set(HUMAN) - set(vals)}")
G = pd.DataFrame(vals, index=samples)
G["tissue"] = [tis_of.get(s, "NA") for s in samples]
med = G.groupby("tissue").agg(n=("IL13RA2", "size"), IL13RA2=("IL13RA2", "median"), DDX4=("DDX4", "median"))
med = med[med.n >= 25].reset_index().sort_values("IL13RA2", ascending=False)
med.to_csv(RES / "gtex_tissue_medians.tsv", sep="\t", index=False)
T = G[G.tissue == "Testis"].rename_axis("sample").reset_index().sort_values("sample")
T.to_csv(RES / "gtex_testis.tsv", sep="\t", index=False)
rho, p = spearmanr(T.IL13RA2, T.DDX4)
log("GTEx testis n", len(T), "IL13RA2 median", T.IL13RA2.median(), "DDX4 median", T.DDX4.median(),
    "Spearman", round(rho, 3), p)
pd.DataFrame([dict(n=len(T), spearman=float(rho), p=float(p))]).to_csv(RES / "gtex_testis_correlation.tsv", sep="\t",
                                                                       index=False)
log(med.head(12).to_string())

# ------------------------------------------------------------------ 3. Rat BodyMap testis (FPKM, rescaled)
rrow = []
for fp in sorted((IN / "ratbodymap").glob("GSM*_SEQC_Tst_*.txt.gz")):
    m = re.search(r"SEQC_Tst_([MF])_(\d+)_(\d+)", fp.name)
    d = pd.read_csv(fp, sep="\t")
    d.columns = ["sym", "fpkm"]
    d = d.groupby("sym")["fpkm"].sum()
    d = d / d.sum() * 1e6  # FPKM rescaled to sum to one million (TPM-like)
    rec = dict(sample=fp.name.split("_")[0], sex=m.group(1), age_weeks=int(m.group(2)))
    for g in GENES:
        if RODENT_SYMBOL[g] not in d.index:
            raise SystemExit(f"rat BodyMap: {RODENT_SYMBOL[g]} missing in {fp.name}")
        rec[g] = float(d[RODENT_SYMBOL[g]])
    rrow.append(rec)
R = pd.DataFrame(rrow).sort_values(["age_weeks", "sample"])
if len(R) != 16:
    raise SystemExit(f"rat BodyMap: expected 16 testis samples, found {len(R)}")
R.to_csv(RES / "ratbodymap_testis.tsv", sep="\t", index=False)
log(R.groupby("age_weeks")[GENES].median())

# ------------------------------------------------------------------ 4. Brawand et al. 2011 (Expression Atlas)
cfg = open(IN / "brawand" / "E-GEOD-30352-configuration.xml").read()
lab = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', cfg))
br = pd.read_csv(IN / "brawand" / "E-GEOD-30352.tsv", sep="\t", dtype=str)
SPN = {"Homo sapiens": "human", "Macaca mulatta": "macaque", "Mus musculus": "mouse", "Monodelphis domestica": "opossum"}
brow = []
for grp, l in lab.items():
    s, organ = l.split("; ")
    sp = SPN.get(s)
    if organ != "testis" or sp is None:
        continue
    for g in GENES:
        row = br[br["Gene ID"] == sp_id(sp, g)]
        if row.empty or row.iloc[0][grp] == "NA":
            raise SystemExit(f"Brawand: no {g} value for {sp}")
        q = [float(x) for x in row.iloc[0][grp].split(",")]
        brow.append(dict(species=sp, gene=g, gene_id=sp_id(sp, g), assay_group=grp, fpkm_min=q[0], fpkm_q1=q[1],
                         fpkm_median=q[2], fpkm_q3=q[3], fpkm_max=q[4]))
B = pd.DataFrame(brow).sort_values(["gene", "species"])
B.to_csv(RES / "brawand_testis.tsv", sep="\t", index=False)
log(B.to_string())

# ------------------------------------------------------------------ 5. Merkin et al. 2012 (Cufflinks transcripts)
ASM = {"rhesus": "rheMac2", "mouse": "mm9", "rat": "rn4", "cow": "bosTau4"}
mac_sym = {}
t = pd.read_csv(IN / "orthologs" / "hs_mmulatta.e75.tsv", sep="\t", dtype=str)
t.columns = ["hs", "sym", "other", "type", "pid"]
t = t[t["type"] == "ortholog_one2one"]
for s_, gid in zip(t["sym"].str.upper(), t["other"]):
    mac_sym.setdefault(gid, s_)


def gene_models(asm):
    kind = "ensGene" if asm == "rheMac2" else "refGene"
    e = pd.read_csv(IN / "ucsc" / f"{asm}_{kind}.txt.gz", sep="\t", header=None)
    e = e.iloc[:, [1, 2, 3, 4, 5, 8, 9, 10, 12]]
    e.columns = ["tx", "chrom", "strand", "txStart", "txEnd", "exonCount", "exonStarts", "exonEnds", "gid"]
    if asm == "rheMac2":
        e["uname"] = e["gid"].astype(str).str.replace(r"\.\d+$", "", regex=True).map(mac_sym).fillna("")
    else:
        e["uname"] = e["gid"].astype(str).str.upper()
    e["chrom"] = e["chrom"].astype(str).str.replace("^chr", "", regex=True)
    return e


def read_tx(fp):
    p = subprocess.run(f"zcat {fp} | awk -F'\\t' '$3==\"transcript\"'", shell=True, capture_output=True, text=True,
                       check=True)
    rows_ = []
    for ln in p.stdout.splitlines():
        f = ln.split("\t")
        rows_.append((f[0], int(f[3]) - 1, int(f[4]), f[6], float(re.search(r'FPKM "([^"]+)"', f[8]).group(1))))
    if not rows_:
        raise SystemExit(f"Merkin: no transcripts read from {fp}")
    d = pd.DataFrame(rows_, columns=["chrom", "start", "end", "strand", "fpkm"])
    d["chrom"] = d["chrom"].str.replace("^chr", "", regex=True)
    return d


mrow = []
for sp, asm in ASM.items():
    models = gene_models(asm)
    files = sorted((IN / "merkin").glob(f"*_{sp}_*_testes.transcripts.gtf.gz"))
    if len(files) != 3:
        raise SystemExit(f"Merkin: expected 3 testis files for {sp}, found {len(files)}")
    for fp in files:
        ind = re.search(rf"_{sp}_([abc])_testes\.", fp.name).group(1)
        tx = read_tx(fp)
        for g in GENES:
            mg = models[models["uname"] == g]
            if mg.empty:
                raise SystemExit(f"Merkin: no gene model for {g} in {asm}")
            key = mg.groupby(["chrom", "strand"]).size().idxmax()
            mg = mg[(mg["chrom"] == key[0]) & (mg["strand"] == key[1])]
            exons = []
            for _, r in mg.iterrows():
                for a, b in zip(str(r.exonStarts).strip(",").split(","), str(r.exonEnds).strip(",").split(",")):
                    exons.append((int(a), int(b)))
            lo, hi = min(a for a, _ in exons), max(b for _, b in exons)
            cand = tx[(tx["chrom"] == key[0]) & (tx["end"] > lo) & (tx["start"] < hi)
                      & (tx["strand"].isin([key[1], "."]))]
            keep = [i for i, r in cand.iterrows() if any(r.start < b and r.end > a for a, b in exons)]
            mrow.append(dict(species=sp, individual=ind, gene=g, fpkm=float(tx.loc[keep, "fpkm"].sum()),
                             locus=f"{key[0]}:{lo}-{hi}{key[1]}", n_transcripts=len(keep)))
M = pd.DataFrame(mrow).sort_values(["species", "individual", "gene"])
M.to_csv(RES / "merkin_testis.tsv", sep="\t", index=False)
log(M.to_string())

# ------------------------------------------------------------------ 6. Human Protein Atlas single-cell RNA by cell type
with zipfile.ZipFile(IN / "hpa" / "rna_single_cell_type.tsv.zip") as z:
    with z.open(z.namelist()[0]) as fh:
        H = pd.read_csv(fh, sep="\t")
H = H[H["Gene"].isin(HUMAN.values())]
H = H.pivot_table(index="Cell type", columns="Gene name", values="nCPM").reset_index()
if not set(HUMAN) <= set(H.columns):
    raise SystemExit("HPA: genes missing")
H.sort_values("IL13RA2", ascending=False).to_csv(RES / "hpa_cell_types.tsv", sep="\t", index=False)
log(H.sort_values("IL13RA2", ascending=False).head(15).to_string())

# ------------------------------------------------------------------ 7. Ensembl 75 homology rows of human IL13RA2
orows = []
for sp, fn in ORTH_FILE.items():
    t = pd.read_csv(IN / "orthologs" / fn, sep="\t", dtype=str)
    t.columns = ["hs", "sym", "orth", "type", "pid"]
    t = t[t.hs == HUMAN["IL13RA2"]].copy()
    t.insert(0, "species", sp)
    orows.append(t)
pd.concat(orows).to_csv(RES / "il13ra2_orthologs.tsv", sep="\t", index=False)
log("DONE 01_bulk")
