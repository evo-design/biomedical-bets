"""Step 08. Exposure: ClinVar (GRCh38 VCF, release 2026-12-15) single-nucleotide variants at the bases of regime and
matched exons, by clinical significance, with the 2023 primate phyloP and the corrected primate phyloP at each variant base.
Classes: conflicting if the significance mentions conflicting; P/LP if it mentions pathogenic and not benign; VUS if
uncertain; B/LB if benign. Writes results/clinvar_table.tsv (aggregate counts only)."""
import numpy as np, pandas as pd, pysam, pyBigWig
from common import OWN, RES, REF, TRACKS

sc = pd.read_csv(OWN / "sets.tsv.gz", sep="\t")
S = sc[sc.regime | sc.matched].copy()
S["grp"] = np.where(S.regime, "regime", "matched")
b23, b26 = pyBigWig.open(str(TRACKS["prim2023"])), pyBigWig.open(str(TRACKS["prim2026"]))
c26 = "chr1" in b26.chroms()


def cls(sig):
    s = sig.lower()
    if "conflicting" in s:
        return "conflicting"
    if "pathogenic" in s and "benign" not in s:
        return "P/LP"
    if "uncertain" in s:
        return "VUS"
    if "benign" in s:
        return "B/LB"
    return "other"


cv = pysam.TabixFile(str(REF / "clinvar_20261215.vcf.gz"), encoding="utf-8")
rows = []
for r in S.itertuples():
    for line in cv.fetch(r.chrom.replace("chr", ""), r.start - 1, r.end):
        f = line.split("\t")
        if len(f[3]) != 1 or any(len(a) != 1 for a in f[4].split(",")):
            continue
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        p = int(f[1]) - 1
        rows.append(dict(grp=r.grp, exon_id=r.exon_id, cls=cls(info.get("CLNSIG", "")),
                         prim2023=b23.values(r.chrom, p, p + 1)[0],
                         prim2026=b26.values(r.chrom if c26 else f"hg38.{r.chrom}", p, p + 1)[0]))
C = pd.DataFrame(rows)
if C.empty:
    raise RuntimeError("no ClinVar variants found in the exon sets")
agg = C.groupby(["grp", "cls"]).agg(n=("exon_id", "size"), n_exons=("exon_id", "nunique"),
                                    n_neg23=("prim2023", lambda x: int(np.sum(x < 0))),
                                    n_le_m2_23=("prim2023", lambda x: int(np.sum(x <= -2))),
                                    n_neg26=("prim2026", lambda x: int(np.sum(x < 0)))).reset_index()
# paired: negative in the 2023 track and not negative in the corrected 2026 track
C["neg23_not26"] = (C.prim2023 < 0) & ~(C.prim2026 < 0)
agg = agg.merge(C.groupby(["grp", "cls"]).neg23_not26.sum().astype(int).rename("n_neg23_not26").reset_index(),
                on=["grp", "cls"])
agg["frac_neg23"] = agg.n_neg23 / agg.n
agg["frac_neg26"] = agg.n_neg26 / agg.n
agg.to_csv(RES / "clinvar_table.tsv", sep="\t", index=False, float_format="%.6f")
print(agg.round(4).to_string())
