"""Step 04: what the common alanine-raising variant rs3817269-A does to SLC25A34 RNA in GTEx v8.

Reads the GTEx portal API responses saved by fetch_data.sh: significant expression QTLs (eQTLs) and splicing QTLs
(sQTLs) of rs3817269 in any gene and tissue, gene-level effects computed by the portal for skeletal muscle, liver, and
kidney cortex, and median SLC25A34 expression by tissue, plus the Ensembl exons of the canonical transcript, which
place the skeletal-muscle sQTL intron (the exons it skips and the residues they encode). GTEx effects (NES) are for the
alternate allele, A, which is the alanine-raising allele. Writes results/gtex_eqtl.tsv, results/gtex_sqtl.tsv, results/gtex_median.tsv, and
results/expression.json.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "slc25a34-alanine" / "dl" / "gtex"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
E = {}

eq = pd.DataFrame(json.load(open(DL / "eqtl_rs3817269.json"))["data"])
if len(eq) == 0:
    raise RuntimeError("no GTEx eQTL rows for rs3817269")
eq = eq[["geneSymbol", "gencodeId", "tissueSiteDetailId", "nes", "pValue"]].sort_values(["geneSymbol", "tissueSiteDetailId"])
eq.to_csv(RES / "gtex_eqtl.tsv", sep="\t", index=False, float_format="%.6g")
s = eq[eq.geneSymbol == "SLC25A34"]
E["eqtl_slc25a34_n_tissues"] = int(len(s))
E["eqtl_slc25a34_n_negative"] = int((s.nes < 0).sum())
E["eqtl_slc25a34_nes_min"] = float(s.nes.min())
E["eqtl_slc25a34_nes_max"] = float(s.nes.max())
E["eqtl_slc25a34_p_min"] = float(s.pValue.min())
E["eqtl_slc25a34_top_tissue"] = s.loc[s.pValue.idxmin(), "tissueSiteDetailId"]
E["eqtl_slc25a34_top_nes"] = float(s.loc[s.pValue.idxmin(), "nes"])
E["eqtl_other_genes"] = {g: {"n": int(len(x)), "n_neg": int((x.nes < 0).sum())} for g, x in eq[eq.geneSymbol != "SLC25A34"].groupby("geneSymbol")}

sq = pd.DataFrame(json.load(open(DL / "sqtl_rs3817269.json"))["data"])
sq = sq[["geneSymbol", "tissueSiteDetailId", "phenotypeId", "nes", "pValue"]].sort_values(["geneSymbol", "tissueSiteDetailId", "phenotypeId"])
sq.to_csv(RES / "gtex_sqtl.tsv", sep="\t", index=False, float_format="%.6g")
m = sq[(sq.geneSymbol == "SLC25A34") & (sq.tissueSiteDetailId == "Muscle_Skeletal")]
E["sqtl_slc25a34_muscle"] = None if len(m) == 0 else {"n": int(len(m)), "nes": float(m.loc[m.pValue.idxmin(), "nes"]),
                                                      "p": float(m.pValue.min()), "intron": m.loc[m.pValue.idxmin(), "phenotypeId"]}
E["sqtl_by_gene"] = {g: {"n": int(len(x)), "n_tissues": int(x.tissueSiteDetailId.nunique())} for g, x in sq.groupby("geneSymbol")}

# where the muscle sQTL intron falls on the canonical transcript (Ensembl; the GTEx intron runs from the last base of
# one exon to the first base of the next joined exon). A positive NES means the A allele raises the use of this junction.
tx = json.load(open(DATA / "slc25a34-alanine" / "dl" / "ensembl" / "ENST00000294454.json"))
if tx["strand"] != 1:
    raise RuntimeError("expected SLC25A34 on the forward strand")
exons = sorted((int(x["start"]), int(x["end"])) for x in tx["Exon"])
cds_lo, cds_hi = int(tx["Translation"]["start"]), int(tx["Translation"]["end"])
_, i_lo, i_hi = E["sqtl_slc25a34_muscle"]["intron"].split(":")[:3]
i_lo, i_hi = int(i_lo), int(i_hi)
donor = [k for k, (s, e) in enumerate(exons) if e == i_lo]
acceptor = [k for k, (s, e) in enumerate(exons) if s == i_hi]
if len(donor) != 1 or len(acceptor) != 1:
    raise RuntimeError(f"muscle sQTL intron {i_lo}-{i_hi} does not join two canonical exons")
skipped = list(range(donor[0] + 1, acceptor[0]))
coding_before = sum(max(0, min(e, cds_hi) - max(s, cds_lo) + 1) for s, e in exons[:skipped[0]])
coding_skipped = sum(max(0, min(e, cds_hi) - max(s, cds_lo) + 1) for s, e in exons[skipped[0]:skipped[-1] + 1])
E["sqtl_slc25a34_muscle"].update({
    "donor_exon": donor[0] + 1, "acceptor_exon": acceptor[0] + 1, "skipped_exons": [k + 1 for k in skipped],
    "skipped_residue_first": coding_before // 3 + 1, "skipped_residue_last": (coding_before + coding_skipped) // 3,
    "skipped_in_frame": coding_skipped % 3 == 0, "n_exons": len(exons), "protein_length": int(tx["Translation"]["length"])})
if coding_before % 3 or not (E["sqtl_slc25a34_muscle"]["skipped_residue_first"] <= 233 <= E["sqtl_slc25a34_muscle"]["skipped_residue_last"]):
    raise RuntimeError("unexpected frame or residue range for the skipped exons")

for t in ["Muscle_Skeletal", "Liver", "Kidney_Cortex"]:
    d = json.load(open(DL / f"dyneqtl_rs3817269_{t}.json"))
    E[f"dyn_{t}"] = {"nes": float(d["nes"]), "p": float(d["pValue"]), "n": int(len(d["genotypes"])), "maf": float(d["maf"])}

med = pd.DataFrame(json.load(open(DL / "median_slc25a34.json"))["data"])[["tissueSiteDetailId", "median"]]
med = med.sort_values("median", ascending=False).reset_index(drop=True)
med.to_csv(RES / "gtex_median.tsv", sep="\t", index=False, float_format="%.6g")
mm = med.set_index("tissueSiteDetailId")["median"]
E["median_tpm"] = {t: float(mm[t]) for t in ["Muscle_Skeletal", "Liver", "Kidney_Cortex"]}
E["median_top"] = {"tissue": med.tissueSiteDetailId[0], "tpm": float(med["median"][0])}
E["median_muscle_rank"] = int((med["median"] > mm["Muscle_Skeletal"]).sum() + 1)
json.dump(E, open(RES / "expression.json", "w"), indent=1, sort_keys=True)
print(json.dumps(E, indent=1))
