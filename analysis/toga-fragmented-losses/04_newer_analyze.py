"""Newer-assembly check: are genes that TOGA calls lost in older assemblies intact in a newer assembly of the species?

A gene is intact in the newer assembly when its best miniprot alignment (highest score) covers at least 90% of the
human protein with no frameshift and no in-frame stop. Loss genes must also reach an identity floor, the 5th
percentile of identity among intact control genes. Two versions of the excess rescue are reported:
  rule as first applied   intact share of old loss genes (with the floor) minus the control miss rate without floor
  consistent floor        the same, with the floor applied to the control genes too (more conservative)
Writes results/newer_summary.tsv and results/newer_status_counts.tsv.
"""
import numpy as np
import pandas as pd

from common import DL, HERE, RES

T = pd.read_csv(HERE / "newer_assemblies.tsv", sep="\t")
A = pd.read_csv(RES / "assemblies.tsv", sep="\t").set_index("assembly")
POS = {"ENSG00000109424": "UCP1", "ENSG00000129455": "KLK8", "ENSG00000262406": "MMP12"}
summ, counts = [], []
for t in T.itertuples(index=False):
    hits, pend = [], None
    with open(DL / "newer" / f"{t.target}.miniprot.gff") as fh:
        for line in fh:
            if line.startswith("##PAF"):
                a = line.rstrip("\n").split("\t")
                tags = {x.split(":")[0]: x.split(":")[-1] for x in a[13:] if x.count(":") >= 2}
                pend = dict(gene=a[1], qlen=int(a[2]), qs=int(a[3]), qe=int(a[4]),
                            fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)), score=int(tags.get("AS", 0)))
            elif "\tmRNA\t" in line and pend is not None:
                attr = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
                pend["identity"] = float(attr.get("Identity", "nan"))
                hits.append(pend)
                pend = None
    H = pd.DataFrame(hits)
    if H.empty:
        raise SystemExit(f"no miniprot alignments parsed for {t.target}")
    H["cov"] = (H.qe - H.qs) / H.qlen
    H["intact"] = (H["cov"] >= 0.9) & (H.fs == 0) & (H.st == 0)
    best = H.sort_values(["gene", "score"], ascending=[True, False], kind="stable").groupby("gene").head(1).set_index("gene")
    Q = pd.read_csv(DL / "newer" / f"{t.target}.query.tsv", sep="\t").dropna(subset=["ensp"]).set_index("gene")
    Q = Q.join(best[["cov", "fs", "st", "identity", "intact"]], how="left")
    Q["status"] = np.where(Q["cov"].isna(), "no hit", np.where(Q.intact.fillna(False).astype(bool), "intact",
                  np.where((Q.fs > 0) | (Q.st > 0), "frameshift or stop", "partial")))
    ic, lo = Q[Q.group == "I_ctrl"], Q[Q.group == "L_old"]
    spec = (ic.status == "intact").mean()
    floor = ic.loc[ic.status == "intact", "identity"].quantile(0.05)
    spec_floor = ((ic.status == "intact") & (ic.identity >= floor)).mean()
    n_li = int(((lo.status == "intact") & (lo.identity >= floor)).sum())
    olds = t.old_assemblies.split(",")
    pos = ";".join(f"{POS[g]}:{Q.at[g, 'status']}" for g in POS if g in Q.index)
    summ.append(dict(target=t.target, label=t.label, accession=t.base.split("_")[0] + "_" + t.base.split("_")[1],
                     old_assemblies=t.old_assemblies, old_max_contig_n50=float(np.nanmax(A.loc[olds, "n50"].values)),
                     old_min_contig_n50=float(np.nanmin(A.loc[olds, "n50"].values)),
                     n_loss_genes=len(lo), n_loss_intact=n_li, loss_intact_frac=n_li / len(lo),
                     n_controls=len(ic), control_intact=spec, control_intact_floor=spec_floor, identity_floor=floor,
                     excess_first_rule=n_li / len(lo) - (1 - spec), excess_consistent=n_li / len(lo) - (1 - spec_floor),
                     positive_controls=pos))
    c = lo.status.value_counts()
    counts.append(dict(target=t.target, **{k: int(c.get(k, 0)) for k in ["intact", "frameshift or stop", "partial", "no hit"]}))
S = pd.DataFrame(summ)
S.to_csv(RES / "newer_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(counts).to_csv(RES / "newer_status_counts.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(S.drop(columns=["accession", "old_assemblies"]).to_string())
