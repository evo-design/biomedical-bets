"""Stranded short-read RNA-seq (ENCODE): which strand carries the signal over PTER's annotated last exon?

For each experiment in inputs/encode_short_tracks.tsv, the plus- and minus-strand "signal of unique reads" tracks
(window extracts from fetch_bigwig_regions.py) are summed over (GRCh38, 1-based inclusive)
  I          chr10:16,511,046-16,513,733   GTEx v11 PTER exon 6, covered by the last exon of C1QL3 (minus strand)
  PTER 3-5   chr10:16,484,337-16,484,816, 16,486,352-16,486,617, 16,505,020-16,505,160   PTER-only exons (control)
  C1QL3 ex1  chr10:16,520,478-16,521,885   C1QL3 first exon (minus strand)
The minus share is sum|minus| / (sum|minus| + sum|plus|). Output: results/encode_shares.tsv.
Also copies two small reference tables into results/ for the numbers step: the accessions of all released human DLPFC
total RNA-seq experiments in the ENCODE portal (encode_dlpfc_pool.tsv) and the exons of the Ensembl C1QL3 model
ENST00000718439.2 (c1ql3_ensembl_exons.tsv).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
BW = DATA / "pter-cortex-antisense" / "encode_bw"
RES = A / "results"
RES.mkdir(exist_ok=True)
W = {"I": [(16511046, 16513733)],
     "pter345": [(16484337, 16484816), (16486352, 16486617), (16505020, 16505160)],
     "c1ql3_ex1": [(16520478, 16521885)]}


def sums(acc):
    d = pd.read_csv(BW / f"{acc}.tsv", sep="\t")
    a, b, v = d.start0.to_numpy(), d.end0.to_numpy(), np.abs(d.value.to_numpy())
    out = {}
    for name, wins in W.items():
        s = 0.0
        for lo, hi in wins:
            ov = np.clip(np.minimum(b, hi) - np.maximum(a, lo - 1), 0, None)
            s += float((ov * v).sum())
        out[name] = s
    return out


tr = pd.read_csv(A / "inputs" / "encode_short_tracks.tsv", sep="\t")
rows = []
for t in tr.itertuples(index=False):
    p, m = sums(t.plus_acc), sums(t.minus_acc)
    share = lambda k: m[k] / (m[k] + p[k]) if m[k] + p[k] > 0 else float("nan")  # noqa: E731
    len345 = sum(hi - lo + 1 for lo, hi in W["pter345"])
    len_c1 = W["c1ql3_ex1"][0][1] - W["c1ql3_ex1"][0][0] + 1
    rows.append(dict(set=t.set, experiment=t.experiment, term=t.term, life=t.life, assay=t.assay,
                     strand_spec=t.strand_spec, plus_acc=t.plus_acc, minus_acc=t.minus_acc,
                     minus_I=m["I"], plus_I=p["I"], minus_share_I=share("I"),
                     minus_share_pter345=share("pter345"), pter345_plus_mean=p["pter345"] / len345,
                     c1ql3_ex1_minus_mean=m["c1ql3_ex1"] / len_c1))
out = pd.DataFrame(rows)
if out.minus_share_I.isna().any():
    print("WARNING: experiments without signal over I:", list(out[out.minus_share_I.isna()].experiment), file=sys.stderr)
out.to_csv(RES / "encode_shares.tsv", sep="\t", index=False, float_format="%.8g")
for s, g in out.groupby("set"):
    print(s, len(g), "median minus share", round(g.minus_share_I.median(), 5), "min", round(g.minus_share_I.min(), 5),
          "max", round(g.minus_share_I.max(), 5), "minus-dominant", int((g.minus_share_I > 0.5).sum()))

# reference tables for 09_numbers.py, which reads results/ only
pool = sorted({x["accession"] for x in json.loads((DATA / "pter-cortex-antisense" / "encode" /
                                                    "dlpfc_total_rnaseq_released.json").read_text())["@graph"]})
pd.DataFrame({"accession": pool}).to_csv(RES / "encode_dlpfc_pool.tsv", sep="\t", index=False)
gm = json.loads((DATA / "pter-cortex-antisense" / "ensembl" / "C1QL3_gene.json").read_text())
tx = [t for t in gm["Transcript"] if t["id"] == "ENST00000718439" and t["version"] == 2]
if len(tx) != 1:
    raise ValueError("ENST00000718439.2 not found in ensembl/C1QL3_gene.json")
pd.DataFrame(sorted(((e["start"], e["end"]) for e in tx[0]["Exon"]), reverse=True), columns=["start", "end"]).to_csv(
    RES / "c1ql3_ensembl_exons.tsv", sep="\t", index=False)
print("ENCODE DLPFC pool", len(pool), "; C1QL3 ENST00000718439.2 exons", len(tx[0]["Exon"]))
