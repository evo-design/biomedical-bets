"""Bulk RNA-seq: F10 in the heart of humans and other species, and in other organs of humans and mice.

Inputs (fetch_data.sh): Cardoso-Moreira et al. 2019 RPKM tables (six species), Ensembl 75 one-to-one orthologs, GTEx v8
gene TPM, Tabula Muris Senis bulk counts (GSE132040) with GENCODE vM19 gene lengths, rat BodyMap heart FPKM
(GSE53960), Brawand et al. 2011 through Expression Atlas (E-GEOD-30352), and Merkin et al. 2012 Cufflinks tables
(GSE41637) with UCSC gene models.
Outputs: results/*.tsv (see README).
"""
import collections
import gzip
import re
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import HUMAN, IN, MARKER_GROUPS, ORGAN_PAIRS, RES, CM_SPECIES, log, read_orthologs

o2o = read_orthologs()


# ------------------------------------------------------------------ 1. Cardoso-Moreira et al. 2019 (heart)
def stage_of(col, organ):
    return col[len(organ) + 1:].rsplit(".", 1)[0]


def adult_cols(sp, organ, cols):
    st = [(c, stage_of(c, organ)) for c in cols if c.startswith(organ + ".")]
    if sp == "human":
        return [c for c, s in st if s in {"teenager", "youngAdult", "olderMidAge", "senior"}]
    if sp == "mouse":
        return [c for c, s in st if s == "P63"]
    if sp == "rat":
        return [c for c, s in st if s in ("P42", "P112")]
    if sp == "macaque":
        return [c for c, s in st if s.startswith("P") and int(s[1:]) >= 1095]
    if sp == "rabbit":
        return [c for c, s in st if s in ("P84", "P186")]
    if sp == "opossum":  # the two oldest sampled stages (days after birth)
        days = sorted({float(s) for _, s in st})
        return [c for c, s in st if float(s) in days[-2:]]
    raise ValueError(sp)


def sp_id(sp, hs):
    return hs if sp == "human" else o2o[sp].get(hs)


cm = {}
for sp, fn in CM_SPECIES.items():
    df = pd.read_csv(IN / "cm" / f"{fn}.RPKM.txt", sep=" ", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    df = df[~df.index.duplicated(keep=False)]
    df = df.apply(pd.to_numeric, errors="coerce").dropna(how="any")
    cm[sp] = df[[c for c in df.columns if c.startswith("Heart.")]]
    log("CM", sp, cm[sp].shape)

organ = "Heart"
core = ["human", "macaque", "mouse", "rat"]
hs_common = [h for h in cm["human"].index if all(sp_id(s, h) for s in core[1:])
             and all(sp_id(s, h) in cm[s].index for s in core[1:])]
ad = {s: adult_cols(s, organ, cm[s].columns) for s in CM_SPECIES}
mats = {s: cm[s].loc[[sp_id(s, h) for h in hs_common], ad[s]].values for s in core}
expressed = np.all(np.concatenate([mats[s] > 1 for s in core], axis=1), axis=1)
meds = {s: np.median(mats[s][expressed], axis=0) for s in core}
target = np.mean([np.mean(meds[s]) for s in core])
log("CM normalization genes", int(expressed.sum()), "of", len(hs_common), "target median", round(target, 3))
scale = {s: dict(zip(ad[s], target / meds[s])) for s in core}
for s in ("rabbit", "opossum"):
    hs2 = [h for h in hs_common if sp_id(s, h) in cm[s].index]
    m2 = cm[s].loc[[sp_id(s, h) for h in hs2], ad[s]].values
    hh = cm["human"].loc[hs2, ad["human"]].values
    e2 = np.all(m2 > 1, axis=1) & np.all(hh > 1, axis=1)
    scale[s] = dict(zip(ad[s], target / np.median(m2[e2], axis=0)))

rows, stage_rows = [], []
for g in ("F10", "DCN"):
    for s in CM_SPECIES:
        i = sp_id(s, HUMAN[g])
        if i is None or i not in cm[s].index:
            log("CM missing", g, s)
            continue
        for c in ad[s]:
            v = float(cm[s].loc[i, c])
            rows.append(dict(gene=g, species=s, gene_id=i, sample=c, stage=stage_of(c, organ), rpkm=v,
                             rpkm_normalized=v * scale[s][c]))
        if g == "F10":
            cols = [c for c in cm[s].columns if c.startswith(organ + ".")]
            stages = list(dict.fromkeys(stage_of(c, organ) for c in cols))
            for k, stg in enumerate(stages):
                cc = [c for c in cols if stage_of(c, organ) == stg]
                stage_rows.append(dict(species=s, stage=stg, stage_index=k, n_stages=len(stages), n=len(cc),
                                       median_rpkm=float(np.median(cm[s].loc[i, cc])),
                                       adult=bool(set(cc) & set(ad[s]))))
cmA = pd.DataFrame(rows).sort_values(["gene", "species", "sample"])
cmA.to_csv(RES / "cm_adult_heart.tsv", sep="\t", index=False)
pd.DataFrame(stage_rows).to_csv(RES / "cm_heart_stages.tsv", sep="\t", index=False)
summ = cmA.groupby(["gene", "species"]).agg(n=("rpkm", "size"), median_rpkm=("rpkm", "median"),
                                             median_rpkm_normalized=("rpkm_normalized", "median")).reset_index()
summ.to_csv(RES / "cm_adult_heart_summary.tsv", sep="\t", index=False)
log(summ.to_string())
del cm, mats

# ------------------------------------------------------------------ 2. GTEx v8 (all tissues, selected genes)
att = pd.read_csv(IN / "gtex" / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t",
                  usecols=["SAMPID", "SMTSD"])
tis_of = dict(zip(att.SAMPID, att.SMTSD))
want = {v: k for k, v in HUMAN.items()}
vals = {}
with gzip.open(IN / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    hdr = f.readline().rstrip("\n").split("\t")
    samples = hdr[2:]
    for line in f:
        gid = line[:line.index("\t")].split(".")[0]
        if gid in want:
            vals[want[gid]] = np.asarray(line.rstrip("\n").split("\t")[2:], dtype=float)
missing = set(HUMAN) - set(vals)
if missing:
    raise SystemExit(f"GTEx genes missing: {missing}")
tissue = np.array([tis_of.get(s, "NA") for s in samples])
G = pd.DataFrame(vals, index=samples)
G["tissue"] = tissue
med = (G.groupby("tissue").agg(n=("F10", "size"), F10=("F10", "median"), DCN=("DCN", "median"))
       .reset_index().sort_values("tissue"))
med = med[med.n >= 25]
med.to_csv(RES / "gtex_tissue_medians.tsv", sep="\t", index=False)
heart = G[G.tissue.isin(["Heart - Left Ventricle", "Heart - Atrial Appendage", "Whole Blood", "Liver"])]
heart.rename_axis("sample").reset_index().sort_values(["tissue", "sample"]).to_csv(
    RES / "gtex_heart_samples.tsv", sep="\t", index=False)
crow = []
for t in ("Heart - Left Ventricle", "Heart - Atrial Appendage"):
    d = G[G.tissue == t]
    for grp, mks in MARKER_GROUPS.items():
        for mk in mks:
            rho, p = spearmanr(d["F10"], d[mk])
            crow.append(dict(tissue=t, group=grp, marker=mk, n=len(d), spearman=float(rho), p=float(p),
                             marker_median_tpm=float(d[mk].median())))
C = pd.DataFrame(crow)
C.to_csv(RES / "gtex_heart_correlations.tsv", sep="\t", index=False)
log(C.round(3).to_string())
# Liver contamination bound: F10 that hepatocyte RNA could bring, predicted from each sample's ALB and the F10/ALB ratio
# of GTEx liver
liv = G[G.tissue == "Liver"]
r_liver = float((liv.F10 / liv.ALB).median())
lrow = []
for t in ("Heart - Left Ventricle", "Heart - Atrial Appendage"):
    d = G[G.tissue == t]
    pred = d.ALB * r_liver
    lrow.append(dict(tissue=t, n=len(d), liver_F10_per_ALB=r_liver, median_ALB=float(d.ALB.median()),
                     median_predicted_F10=float(pred.median()), max_predicted_F10=float(pred.max()),
                     median_observed_F10=float(d.F10.median()), median_share_explained=float((pred / d.F10).median())))
pd.DataFrame(lrow).to_csv(RES / "gtex_liver_bound.tsv", sep="\t", index=False)
log(pd.DataFrame(lrow).to_string())

# ------------------------------------------------------------------ 3. Tabula Muris Senis bulk (TPM from counts)
# Gene universe for TPM: protein-coding, long non-coding, and immunoglobulin or T-cell receptor genes, the gene types of
# standard 10x Genomics references. Short RNAs and pseudogenes are left out because their high reads per kilobase would
# otherwise dominate the TPM denominator. As a sensitivity check, heart F10 is also computed with every annotated
# feature in the denominator (results/tms_tpm_universe_check.tsv).
LNC = {"lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript", "macro_lncRNA",
       "bidirectional_promoter_lncRNA", "3prime_overlapping_ncRNA", "lncRNA"}
ex, ex_all = collections.defaultdict(list), collections.defaultdict(list)
with gzip.open(IN / "gencode" / "gencode.vM19.annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "exon":
            continue
        gname = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        ex_all[gname].append((int(p[3]), int(p[4])))
        gt = re.search(r'gene_type "([^"]+)"', p[8]).group(1)
        if not (gt == "protein_coding" or gt in LNC or (gt[:3] in ("IG_", "TR_") and "pseudogene" not in gt)):
            continue
        ex[gname].append((int(p[3]), int(p[4])))


def union_length(iv):
    iv = sorted(iv)
    tot, (cs, ce) = 0, iv[0]
    for s, e in iv[1:]:
        if s > ce:
            tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ce - cs + 1


glen = {g: union_length(iv) for g, iv in ex.items()}
glen_all = {g: union_length(iv) for g, iv in ex_all.items()}
del ex_all
cnt = pd.read_csv(IN / "tms" / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
                  index_col=0)
cnt.columns = [c.split(".gencode")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
# Library size over every gene row. A few wells are nearly empty (2 to 60,509 counts, against at least 300,000 in
# every other library); they are failed libraries and are left out.
MIN_LIBRARY = 100_000
libsize = cnt.sum(axis=0)
ok = [g for g in cnt.index if g in glen]
ok_all = [g for g in cnt.index if g in glen_all]
log("TMS genes in the TPM universe", len(ok), "of", cnt.shape[0], "; with every annotated feature", len(ok_all))
cnt_all = cnt.loc[ok_all]
cnt = cnt.loc[ok]
rpk = cnt.values / (np.array([glen[g] for g in ok], dtype=float)[:, None] / 1e3)
tpm = pd.DataFrame(rpk / rpk.sum(axis=0, keepdims=True) * 1e6, index=ok, columns=cnt.columns)
meta = pd.read_csv(IN / "tms" / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].astype(str).str.rsplit("_", n=1).str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
meta = meta[(meta.age >= 3) & meta["Sample name"].isin(tpm.columns)]
low = meta["Sample name"].map(libsize) < MIN_LIBRARY
log("TMS libraries below", MIN_LIBRARY, "counts left out:",
    meta.loc[low, ["Sample name", "organ"]].assign(counts=meta.loc[low, "Sample name"].map(libsize)).to_dict("records"))
meta = meta[~low]
trow = []
for _, r in meta.iterrows():
    trow.append(dict(sample=r["Sample name"], organ=r["organ"], age_months=int(r["age"]),
                     F10=float(tpm.at["F10", r["Sample name"]]), Dcn=float(tpm.at["Dcn", r["Sample name"]])))
T = pd.DataFrame(trow).sort_values(["organ", "sample"])
T.to_csv(RES / "tms_samples.tsv", sep="\t", index=False)
# sensitivity: heart F10 with every annotated GENCODE vM19 feature (short RNAs and pseudogenes too) in the denominator
hs = list(T[T.organ == "Heart"]["sample"])
rpk_all = cnt_all[hs].values / (np.array([glen_all[g] for g in ok_all], dtype=float)[:, None] / 1e3)
tpm_all = pd.Series(rpk_all[ok_all.index("F10")] / rpk_all.sum(axis=0) * 1e6, index=hs)
U = T[T.organ == "Heart"][["sample", "age_months", "F10"]].rename(columns={"F10": "F10_tpm_universe"})
U["F10_tpm_all_features"] = U["sample"].map(tpm_all)
U.to_csv(RES / "tms_tpm_universe_check.tsv", sep="\t", index=False)
log("TMS heart F10 median TPM, gene universe", U.F10_tpm_universe.median(), "every feature", U.F10_tpm_all_features.median())
del cnt, cnt_all, rpk, rpk_all, tpm

# organ pairs: GTEx tissue median vs TMS organ median
prow = []
for gt, tm, label in ORGAN_PAIRS:
    h = G[G.tissue == gt]
    m = T[T.organ == tm]
    prow.append(dict(label=label, gtex_tissue=gt, tms_organ=tm, n_gtex=len(h), n_tms=len(m),
                     gtex_F10=float(h.F10.median()), tms_F10=float(m.F10.median()),
                     gtex_F10_per_DCN=float((h.F10 / h.DCN).median()), tms_F10_per_Dcn=float((m.F10 / m.Dcn).median())))
P = pd.DataFrame(prow)
P["fold_F10"] = P.gtex_F10 / P.tms_F10
P["fold_F10_per_DCN"] = P.gtex_F10_per_DCN / P.tms_F10_per_Dcn
P.to_csv(RES / "organ_pairs.tsv", sep="\t", index=False)
log(P.round(3).to_string())

# ------------------------------------------------------------------ 4. Rat BodyMap heart (FPKM, rescaled)
rrow = []
for fp in sorted((IN / "ratbodymap").glob("GSM*_SEQC_Hrt_*.txt.gz")):
    m = re.search(r"SEQC_Hrt_([MF])_(\d+)_(\d+)", fp.name)
    d = pd.read_csv(fp, sep="\t")
    d.columns = ["sym", "fpkm"]
    d = d.groupby("sym")["fpkm"].sum()
    d = d / d.sum() * 1e6  # FPKM rescaled to sum to one million (TPM-like), as for the other datasets
    rrow.append(dict(sample=fp.name.split("_")[0], sex=m.group(1), age_weeks=int(m.group(2)),
                     F10=float(d.get("F10", np.nan)), Dcn=float(d.get("Dcn", np.nan))))
R = pd.DataFrame(rrow).sort_values(["age_weeks", "sex", "sample"])
if R.F10.isna().any():
    raise SystemExit("rat BodyMap: F10 missing in some samples")
R.to_csv(RES / "ratbodymap_heart.tsv", sep="\t", index=False)
log(R.groupby("age_weeks").F10.median())

# ------------------------------------------------------------------ 5. Brawand et al. 2011 (Expression Atlas)
cfg = open(IN / "brawand" / "E-GEOD-30352-configuration.xml").read()
lab = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', cfg))
br = pd.read_csv(IN / "brawand" / "E-GEOD-30352.tsv", sep="\t", dtype=str)
SPN = {"Homo sapiens": "human", "Macaca mulatta": "macaque", "Mus musculus": "mouse", "Monodelphis domestica": "opossum"}
ids = {"human": HUMAN["F10"], "macaque": o2o["macaque"][HUMAN["F10"]], "mouse": o2o["mouse"][HUMAN["F10"]],
       "opossum": o2o["opossum"][HUMAN["F10"]]}
brow = []
for g, l in lab.items():
    s, o = l.split("; ")
    sp = SPN.get(s)
    if o != "heart" or sp is None:
        continue
    row = br[br["Gene ID"] == ids[sp]]
    if row.empty or row.iloc[0][g] == "NA":
        raise SystemExit(f"Brawand: no F10 value for {sp}")
    q = [float(x) for x in row.iloc[0][g].split(",")]
    brow.append(dict(species=sp, gene_id=ids[sp], assay_group=g, fpkm_min=q[0], fpkm_q1=q[1], fpkm_median=q[2],
                     fpkm_q3=q[3], fpkm_max=q[4]))
B = pd.DataFrame(brow).sort_values("species")
B.to_csv(RES / "brawand_heart.tsv", sep="\t", index=False)
log(B.to_string())

# ------------------------------------------------------------------ 6. Merkin et al. 2012 (Cufflinks transcripts)
ASM = {"rhesus": "rheMac2", "mouse": "mm9", "rat": "rn4", "cow": "bosTau4"}
mac_sym = {}
t = pd.read_csv(IN / "orthologs" / "hs_mmulatta.e75.tsv", sep="\t", dtype=str)
t.columns = ["hs", "sym", "other", "type", "pid"]
t = t[t["type"] == "ortholog_one2one"]
for s_, gid in zip(t["sym"].str.upper(), t["other"]):
    mac_sym.setdefault(gid, s_)


def gene_models(asm):
    if asm == "rheMac2":
        e = pd.read_csv(IN / "ucsc" / f"{asm}_ensGene.txt.gz", sep="\t", header=None)
    else:
        e = pd.read_csv(IN / "ucsc" / f"{asm}_refGene.txt.gz", sep="\t", header=None)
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
    rows = []
    for ln in p.stdout.splitlines():
        f = ln.split("\t")
        rows.append((f[0], int(f[3]) - 1, int(f[4]), f[6], float(re.search(r'FPKM "([^"]+)"', f[8]).group(1))))
    d = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "fpkm"])
    d["chrom"] = d["chrom"].str.replace("^chr", "", regex=True)
    return d


mrow = []
for sp, asm in ASM.items():
    models = gene_models(asm)
    files = sorted((IN / "merkin").glob(f"*_{sp}_*_heart.transcripts.gtf.gz"))
    log("Merkin", sp, len(files), "heart files")
    for fp in files:
        ind = re.search(rf"_{sp}_([abc])_heart\.", fp.name).group(1)
        tx = read_tx(fp)
        for g in ("F10", "DCN"):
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
            cand = tx[(tx["chrom"] == key[0]) & (tx["end"] > lo) & (tx["start"] < hi) & (tx["strand"].isin([key[1], "."]))]
            keep = [i for i, r in cand.iterrows() if any(r.start < b and r.end > a for a, b in exons)]
            mrow.append(dict(species=sp, individual=ind, gene=g, fpkm=float(tx.loc[keep, "fpkm"].sum()),
                             locus=f"{key[0]}:{lo}-{hi}{key[1]}", n_transcripts=len(keep)))
M = pd.DataFrame(mrow).sort_values(["species", "individual", "gene"])
M.to_csv(RES / "merkin_heart.tsv", sep="\t", index=False)
log(M.pivot_table(index="species", columns="gene", values="fpkm", aggfunc="median"))
log("DONE 01_bulk")
