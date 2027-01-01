"""Alignment check: are the polecat's TOGA loss genes intact in the domestic ferret long-read assembly?

A gene is intact in the ferret assembly when its best miniprot alignment (highest score) covers at least 90% of the
human protein with no frameshift and no in-frame stop. Loss genes must also reach an identity floor, the 5th
percentile of identity among intact control genes. Two versions of the excess are reported:
  rule as first applied   intact share of the loss genes (with the floor) minus the control miss rate without floor
  consistent floor        the same, with the floor applied to the control genes too (more conservative)
The TOGA class of each loss gene in the ferret assembly (HLmusFur2, the same accession) is joined for comparison.
Writes results/ferret_summary.tsv and results/ferret_calls.tsv.
"""
import numpy as np
import pandas as pd

from common import CLASSES, DL, RES, load_matrix

hits, pend = [], None
with open(DL / "ferret" / "ferret.miniprot.gff") as fh:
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
    raise SystemExit("no miniprot alignments parsed")
H["cov"] = (H.qe - H.qs) / H.qlen
H["intact"] = (H["cov"] >= 0.9) & (H.fs == 0) & (H.st == 0)
best = H.sort_values(["gene", "score"], ascending=[True, False], kind="stable").groupby("gene").head(1).set_index("gene")
Q = pd.read_csv(DL / "ferret" / "ferret.query.tsv", sep="\t").set_index("gene")
Q = Q.join(best[["cov", "fs", "st", "identity", "intact"]], how="left")
Q["status"] = np.where(Q["cov"].isna(), "no hit", np.where(Q.intact.fillna(False).astype(bool), "intact",
              np.where((Q.fs > 0) | (Q.st > 0), "frameshift or stop", "partial")))
ic, lo = Q[Q.group == "I_ctrl"], Q[Q.group == "L_old"]
spec = (ic.status == "intact").mean()
floor = ic.loc[ic.status == "intact", "identity"].quantile(0.05)
spec_floor = ((ic.status == "intact") & (ic.identity >= floor)).mean()
Q["intact_floor"] = (Q.status == "intact") & (Q.identity >= floor)
lo = Q[Q.group == "L_old"]
n_li = int(lo.intact_floor.sum())
m, W = load_matrix()
Q["toga_HLmusFur2"] = [CLASSES[W.at[g, "HLmusFur2"]] if W.at[g, "HLmusFur2"] >= 0 else "none" for g in Q.index]
lo = Q[Q.group == "L_old"]
agree_toga = (lo.loc[lo.intact_floor, "toga_HLmusFur2"] == "I").mean()
S = pd.DataFrame([dict(n_loss_genes=len(lo), n_loss_intact=n_li, loss_intact_frac=n_li / len(lo),
                       loss_intact_no_floor=(lo.status == "intact").mean(), n_controls=len(ic), control_intact=spec,
                       control_intact_floor=spec_floor, identity_floor=floor,
                       excess_first_rule=n_li / len(lo) - (1 - spec), excess_consistent=n_li / len(lo) - (1 - spec_floor),
                       intact_also_toga_I=agree_toga,
                       **{f"loss_{k.replace(' ', '_')}": int((lo.status == k).sum())
                          for k in ["intact", "frameshift or stop", "partial", "no hit"]})])
S.to_csv(RES / "ferret_summary.tsv", sep="\t", index=False, float_format="%.6g")
Q.to_csv(RES / "ferret_calls.tsv", sep="\t", float_format="%.6g")
pd.set_option("display.width", 250)
print(S.T.to_string())
