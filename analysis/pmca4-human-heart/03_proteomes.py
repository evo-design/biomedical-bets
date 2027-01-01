"""PMCA4 share in further human and mouse heart proteomes (PRIDE and Expression Atlas processed tables).

Peptide-level tables: tryptic peptides unique to ATP2B1 or to ATP2B4 (absent from every other ATP2B1-4 sequence of the
species, all UniProt isoforms; I and L treated as identical) are summed per sample; peptides shared between paralogs
are excluded. Primary metric (a unique-peptide iBAQ):
    share = (S4 / N4) / (S4 / N4 + S1 / N1),
where S is the summed intensity of all detected unique peptides (any length or number of missed cleavages) and N the
number of in-silico unique tryptic peptides (7-30 residues, no missed cleavage; UniProt fragments left out) of that
protein. Protein-level tables: the reported quantity of the ATP2B1 and ATP2B4 protein groups (groups holding both genes
are excluded; in PXD042155 also groups shared with ATP2B3, and repeat injections). Per dataset, the share is the median
over samples.
Control: MYH7 / (MYH6 + MYH7) from peptides unique to MYH6 or MYH7 (summed intensities).

Writes results/proteome_samples.tsv, results/proteome_datasets.tsv, and results/proteome_myh_control.tsv.
"""
import math
import re
from functools import lru_cache

import pandas as pd

from common import D, RES, share

PR, GXA, UNI = D / "pride", D / "gxa", D / "uniprot"
FASTA = {9606: ["atp2b_9606.fasta"], 10090: ["atp2b_10090.fasta", "atp2b_10090_trembl.fasta"]}


# ---------------------------------------------------------------- isoform-unique peptides
def read_fasta(path):
    recs, h, s = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if h:
                recs.append((h, "".join(s)))
            h, s = line[1:], []
        elif line:
            s.append(line)
    if h:
        recs.append((h, "".join(s)))
    return recs


def gene_of(header):
    m = re.search(r"GN=(\S+)", header)
    return m.group(1).upper() if m else None


@lru_cache(None)
def catalog(taxid):
    genes = {}
    for f in FASTA[taxid]:
        for h, s in read_fasta(UNI / f):
            g = gene_of(h)
            if g is None:
                print(f"WARNING: no gene name in {h[:80]}")
                continue
            genes.setdefault(g, []).append(s.replace("I", "L"))
    return {g: "|".join(v) for g, v in genes.items()}


def classify(peptide, taxid):
    p = re.sub(r"[^A-Z]", "", str(peptide).upper()).replace("I", "L")
    hits = {g for g, cat in catalog(taxid).items() if p and p in cat}
    if hits == {"ATP2B1"}:
        return "ATP2B1"
    if hits == {"ATP2B4"}:
        return "ATP2B4"
    return "shared" if hits else "none"


def tryptic(seq, lo=7, hi=30):
    sites = [i + 1 for i, a in enumerate(seq[:-1]) if a in "KR" and seq[i + 1] != "P"]
    b = [0] + sites + [len(seq)]
    return {seq[b[i]:b[i + 1]] for i in range(len(b) - 1) if lo <= b[i + 1] - b[i] <= hi}


@lru_cache(None)
def n_unique(taxid, gene):
    """Number of in-silico unique tryptic peptides of a gene. UniProt "(Fragment)" entries are left out here, because
    their truncated ends are not cleavage sites and would add peptides that trypsin does not make; they still count
    in catalog(), so a detected peptide that also occurs in a fragment of another paralog is not called unique."""
    peps = set()
    for f in FASTA[taxid]:
        for h, s in read_fasta(UNI / f):
            if gene_of(h) == gene and "(Fragment)" not in h:
                peps |= tryptic(s)
    return sum(1 for p in peps if classify(p, taxid) == gene)


@lru_cache(None)
def myh_catalog(taxid):
    out = {}
    for h, s in read_fasta(UNI / f"myh67_{taxid}.fasta"):
        out.setdefault(gene_of(h), []).append(s.replace("I", "L"))
    return {k: "|".join(v) for k, v in out.items()}


def myh_class(p, taxid):
    p = str(p).upper().replace("I", "L")
    h = [g for g, c in myh_catalog(taxid).items() if p in c]
    return h[0] if len(h) == 1 else ("shared" if h else "none")


rows, myh, notes = [], [], {}


def peptide_dataset(ds, species, taxid, seqs, df, cols, group, tissue):
    cls = [classify(s, taxid) for s in seqs]
    N1, N4 = n_unique(taxid, "ATP2B1"), n_unique(taxid, "ATP2B4")
    i1 = [i for i, c in enumerate(cls) if c == "ATP2B1"]
    i4 = [i for i, c in enumerate(cls) if c == "ATP2B4"]
    mc = [myh_class(s, taxid) for s in seqs]
    m6 = [i for i, c in enumerate(mc) if c == "MYH6"]
    m7 = [i for i, c in enumerate(mc) if c == "MYH7"]
    notes[ds] = f"unique peptides seen ATP2B1 {len(set(seqs[i] for i in i1))}, ATP2B4 {len(set(seqs[i] for i in i4))}; N1={N1}, N4={N4}"
    for c in cols:
        v = pd.to_numeric(df[c], errors="coerce").fillna(0).values
        s1, s4 = float(v[i1].sum()), float(v[i4].sum())
        rows.append(dict(dataset=ds, species=species, level="peptide", tissue=tissue, sample=c, group=group(c),
                         ATP2B1=s1, ATP2B4=s4, share=share(s4 / N4, s1 / N1) if s1 + s4 > 0 else float("nan")))
        a6, a7 = float(v[m6].sum()), float(v[m7].sum())
        myh.append(dict(dataset=ds, species=species, sample=c, group=group(c), MYH6=a6, MYH7=a7, share=share(a7, a6)))


def protein_dataset(ds, species, df, gene_col, cols, group, tissue):
    sub, mixed = {}, 0
    for _, r in df.iterrows():
        gs = {g.strip().upper() for g in re.split(r"[;,]", str(r[gene_col])) if g.strip()}
        hit = gs & {"ATP2B1", "ATP2B4", "MYH6", "MYH7"}
        if not hit:
            continue
        if len(hit) > 1:
            mixed += 1
            continue
        g = hit.pop()
        vals = pd.to_numeric(r[cols], errors="coerce").fillna(0).astype(float)
        sub[g] = sub.get(g, 0) + vals
    notes[ds] = f"protein groups; groups with more than one target gene excluded: {mixed}; present: {sorted(sub)}"
    for c in cols:
        a1 = float(sub["ATP2B1"][c]) if "ATP2B1" in sub else 0.0
        a4 = float(sub["ATP2B4"][c]) if "ATP2B4" in sub else 0.0
        rows.append(dict(dataset=ds, species=species, level="protein", tissue=tissue, sample=c, group=group(c),
                         ATP2B1=a1, ATP2B4=a4, share=share(a4, a1)))


def read(name, **kw):
    return pd.read_csv(PR / name, sep="\t", low_memory=False, **kw)


def diann_runs(df, drop_qc=False):
    """Sample columns of a DIA-NN precursor matrix: the run files after Precursor.Id (metadata columns such as
    "All Mapped Genes" are left out), optionally without pooled QC injections (run names ending in -QC<n>)."""
    after = list(df.columns[list(df.columns).index("Precursor.Id") + 1:])
    runs = [c for c in after if str(c).lower().endswith((".raw", ".d", ".wiff", ".mzml"))]
    if not runs:
        raise SystemExit("no run columns after Precursor.Id")
    skipped = [c for c in after if c not in runs]
    if skipped:
        print(f"note: non-run columns left out: {skipped}")
    if drop_qc:
        qc = [c for c in runs if re.search(r"-QC\d+(\.raw|\.d)?$", str(c).replace("\\", "/").split("/")[-1])]
        print(f"note: {len(qc)} pooled QC runs left out")
        runs = [c for c in runs if c not in qc]
    return runs


# ---------------------------------------------------------------- human
df = read("PXD083434__YAS202505070041-1.pr_matrix.tsv")
cols = diann_runs(df, drop_qc=True)
peptide_dataset("PXD083434", "human", 9606, list(df["Stripped.Sequence"].astype(str)), df, cols, lambda c: "all",
                "septal myocardium (hypertrophic cardiomyopathy)")

df = read("PXD043768__Left_Ventricle_peptides.txt")
cols = [c for c in df.columns if c.startswith("Intensity ") and not c.startswith(("Intensity L", "Intensity H"))]
peptide_dataset("PXD043768", "human", 9606, list(df["Sequence"].astype(str)), df, cols, lambda c: "all",
                "left ventricle (advanced heart disease)")

x = pd.read_excel(PR / "PXD042155__BH_Larance_2020_proteomic_mass_spec_data_used_in_LVvsRV.xlsx", header=None)
cham, cond = x.iloc[0].tolist(), x.iloc[1].tolist()
# header rows are labeled in the first column; "Replicate" = "Yes" marks repeat injections of a sample already in the
# table (same Sample ID), which are left out so that each chamber sample counts once
lab = [str(v).strip() for v in x.iloc[:, 0]]
if "Replicate" not in lab:
    raise SystemExit("PXD042155: no Replicate row in the header")
rep = x.iloc[lab.index("Replicate")].tolist()
gene_col = next(j for j in range(x.shape[1]) if any(str(v).split(";")[0] == "ATP2B4" for v in x.iloc[:, j]))
# protein groups naming exactly one ATP2B paralog; groups shared with another paralog (ATP2B1;ATP2B4, ATP2B3;ATP2B4,
# ATP2B1;ATP2B3;ATP2B4) are left out
idx = {}
for i in range(x.shape[0]):
    gs = {g.strip().upper() for g in re.split(r"[;,]", str(x.iat[i, gene_col])) if g.strip()}
    atp = {g for g in gs if g.startswith("ATP2B")}
    if len(atp) == 1 and atp & {"ATP2B1", "ATP2B4"}:
        g = atp.pop()
        if g in idx:
            raise SystemExit(f"PXD042155: more than one single-gene group for {g}")
        idx[g] = i
vcols = [j for j in range(x.shape[1]) if str(cham[j]).startswith(("LV", "RV")) and str(cond[j]).strip() != "Condition"]
n_rep = sum(str(rep[j]).strip() == "Yes" for j in vcols)
vcols = [j for j in vcols if str(rep[j]).strip() == "No"]
logged = pd.to_numeric(x.iloc[lab.index("Replicate") + 1:, vcols[0]], errors="coerce").dropna().max() < 100
notes["PXD042155"] = (f"author-normalized protein values ({'log2, back-transformed' if logged else 'linear'}); "
                      f"{n_rep} repeat injections (Replicate = Yes) left out")
for j in vcols:
    def v(g):
        val = pd.to_numeric(x.iat[idx[g], j], errors="coerce") if g in idx else float("nan")
        return float("nan") if pd.isna(val) else (2 ** val if logged else float(val))
    a1, a4 = v("ATP2B1"), v("ATP2B4")
    grp = "donor" if str(cond[j]).strip() == "Donor" else str(cond[j]).strip()
    rows.append(dict(dataset="PXD042155", species="human", level="protein", tissue=str(cham[j])[:2], sample=f"col{j}",
                     group=grp, ATP2B1=a1, ATP2B4=a4,
                     share=share(a4, a1) if not (math.isnan(a1) or math.isnan(a4)) else float("nan")))

df = read("PXD086105__20250925_160512_20250925__113731__20250901_LiuV_GareS__Control_vs_HFrEF_Report.tsv")
acc = {"P23634": "ATP2B4", "P20020": "ATP2B1"}
df["genes"] = df["PG.ProteinGroups"].astype(str).apply(lambda s: ";".join(acc.get(a.split("-")[0], "x") for a in s.split(";")))
protein_dataset("PXD086105", "human", df, "genes", [c for c in df.columns if c.endswith(".PG.Quantity")],
                lambda c: "all", "left ventricle (non-failing and failing)")

for acc_, sp, tissue in [("E-PROT-62", "human", "heart chambers"), ("E-PROT-141", "human", "left ventricle"),
                         ("E-PROT-15", "mouse", "heart"), ("E-PROT-114", "pig", "heart")]:
    g = pd.read_csv(GXA / f"{acc_}.tsv", sep="\t", comment="#")
    g["Gene Name"] = g["Gene Name"].astype(str).str.upper()
    cols = [c for c in g.columns[2:] if acc_ not in ("E-PROT-15", "E-PROT-114") or "heart" in c.lower()]
    protein_dataset(acc_, sp, g, "Gene Name", cols, lambda c: c, tissue)

# ---------------------------------------------------------------- mouse
df = read("PXD074772__Peptide_Report_Spectronaut.tsv")
sg = pd.read_excel(PR / "PXD074772__Samples_Groups.xlsx")
smap = {int(r.Sample_Nr): f"{r.Group}|{r.Tissue}" for r in sg.itertuples()}
peptide_dataset("PXD074772", "mouse", 10090, list(df["PEP.StrippedSequence"].astype(str)), df,
                [c for c in df.columns if c.endswith(".PEP.Quantity")],
                lambda c: smap[int(re.match(r"\[(\d+)\]", c).group(1))], "left and right ventricle")

df = read("PXD057325__report.pg_matrix.tsv")
meta = pd.read_excel(PR / "PXD057325__LV_Polypharmacy_AgeSex_Metadata.xlsx")
mid = {str(r.Mouse_ID): f"{r.Treatment}|{r.Age}" for r in meta.itertuples()}


def g57(c):
    b = c.replace("\\", "/").split("/")[-1]
    hits = [v for k, v in mid.items() if re.search(re.escape(k) + r"(?![0-9])", b)]
    return hits[0] if len(hits) == 1 else "unmapped"


protein_dataset("PXD057325", "mouse", df, "Genes", list(df.columns[5:]), g57, "left ventricle")

df = read("PXD054712__peptides.txt")
cols = [c for c in df.columns if c.startswith("Intensity ") and not c.startswith(("Intensity L", "Intensity H"))]
peptide_dataset("PXD054712", "mouse", 10090, list(df["Sequence"].astype(str)), df, cols,
                lambda c: "vehicle" if "Control" in c else "treated", "infarct border zone")

df = read("PXD061636__report.pr_matrix.tsv")
cols = diann_runs(df)
peptide_dataset("PXD061636", "mouse", 10090, list(df["Stripped.Sequence"].astype(str)), df, cols, lambda c: "all",
                "heart")

# ---------------------------------------------------------------- summaries
R = pd.DataFrame(rows)
R.sort_values(["dataset", "sample"]).to_csv(RES / "proteome_samples.tsv", sep="\t", index=False, float_format="%.6g")
out = []
for (ds, sp, lvl), g in R.groupby(["dataset", "species", "level"], sort=True):
    for grp, gg in [("ALL", g)] + sorted(g.groupby("group"), key=lambda t: str(t[0])):
        v = gg["share"].dropna()
        out.append(dict(dataset=ds, species=sp, level=lvl, group=grp, n_samples=len(gg),
                        n_both=int(((gg.ATP2B1 > 0) & (gg.ATP2B4 > 0)).sum()),
                        only_ATP2B4=int(((gg.ATP2B4 > 0) & ~(gg.ATP2B1 > 0)).sum()),
                        only_ATP2B1=int(((gg.ATP2B1 > 0) & ~(gg.ATP2B4 > 0)).sum()),
                        median_share=v.median() if len(v) else float("nan"),
                        min_share=v.min() if len(v) else float("nan"), max_share=v.max() if len(v) else float("nan"),
                        note=notes.get(ds, "")))
S = pd.DataFrame(out)
S.to_csv(RES / "proteome_datasets.tsv", sep="\t", index=False, float_format="%.6g")
M = pd.DataFrame(myh)
M.sort_values(["dataset", "sample"]).to_csv(RES / "proteome_myh_control.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(S.drop(columns="note").round(3).to_string(index=False))
print(M.groupby(["dataset", "group"])["share"].agg(["count", "median", "min", "max"]).round(3).to_string())
for k, v in notes.items():
    print(k, "::", v)
