"""How much human and mouse cells need each RNF113 gene in genome-wide CRISPR knockout screens.

  Human: DepMap 24Q4 Chronos gene effect (sign reversed) and dependency probability for RNF113A and RNF113B, and
         DepMap's inferred common essential list; Sanger Project Score binary dependency calls and Bayes factors,
         scaled 0 = median of nonessential controls, 1 = median of common essential controls (DepMap control lists).
  Mouse: the 22 genome-wide screens of 12 lines in BioGRID ORCS 2.0.19 (mouse_screens.py), scaled with mouse
         one-to-one orthologues of the same controls, for Rnf113a1 and Rnf113a2. A line counts as depleting a gene
         when its scaled score is at least 0.5 (half the median common essential gene).

Writes results/human.tsv, results/human_by_model.tsv, results/mouse_screens.tsv, results/mouse_lines.tsv, and
results/mouse_screens_excluded.tsv (essential-gene recall of the one screen that meets the selection rule but is left
out; see mouse_screens.py).
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from mouse_screens import excluded_recall, score_genes  # noqa: E402

DL = DATA / "rnf113a-ortholog-pairing"
D = DL / "depmap"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
COLS = {"RNF113A": "RNF113A (7737)", "RNF113B": "RNF113B (140432)"}
DEPLETES = 0.5
out = []


def add(measure, value, note=""):
    out.append(dict(measure=measure, value=value, note=note))
    print(f"{measure}: {value} {note}", flush=True)


# ---------------------------------------------------------------- DepMap CRISPR
pick = lambda c: c == "" or c.startswith("Unnamed") or c in COLS.values()
eff = pd.read_csv(D / "CRISPRGeneEffect.csv", index_col=0, usecols=pick)
dep = pd.read_csv(D / "CRISPRGeneDependency.csv", index_col=0, usecols=pick)
ce = set(pd.read_csv(D / "CRISPRInferredCommonEssentials.csv").iloc[:, 0])
for g, c in COLS.items():
    e = -eff[c].dropna()
    p = dep[c].dropna()
    add(f"depmap_{g}_n_models", len(e))
    add(f"depmap_{g}_median", e.median(), "sign-reversed gene effect; 1 = median common essential gene")
    add(f"depmap_{g}_n_dependent", int((p >= 0.5).sum()), f"of {len(p)}")
    add(f"depmap_{g}_frac_dependent", (p >= 0.5).mean())
    add(f"depmap_{g}_common_essential", c in ce)
pd.DataFrame({g: -eff[c] for g, c in COLS.items()}).dropna(how="all").sort_index().to_csv(
    RES / "human_by_model.tsv", sep="\t", float_format="%.6f")

# ---------------------------------------------------------------- Sanger Project Score
ref_e = pd.read_csv(D / "AchillesCommonEssentialControls.csv").iloc[:, 0]
ref_n = pd.read_csv(D / "AchillesNonessentialControls.csv").iloc[:, 0]
bn = pd.read_csv(DL / "sanger" / "04_binaryDepScores.tsv", sep="\t", index_col=0)
bf = pd.read_csv(DL / "sanger" / "02a_BayesianFactors.tsv", sep="\t", index_col=0)
bE = bf.loc[bf.index.intersection(set(ref_e.str.split(" ").str[0]))].median(axis=0)
bN = bf.loc[bf.index.intersection(set(ref_n.str.split(" ").str[0]))].median(axis=0)
for g in COLS:
    if g not in bf.index:
        add(f"sanger_{g}_median_scaled_bf", float("nan"), "not in the Bayes factor matrix")
        continue
    add(f"sanger_{g}_median_scaled_bf", ((bf.loc[g] - bN) / (bE - bN)).dropna().median())
    if g in bn.index:
        b = bn.loc[g].dropna()
        add(f"sanger_{g}_n_dependent", int(b.sum()), f"of {len(b)}")
        add(f"sanger_{g}_n_lines", len(b))
pd.DataFrame(out).to_csv(RES / "human.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- mouse screens
R, L = score_genes(DL / "orcs" / "BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz",
                   DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", D / "AchillesCommonEssentialControls.csv",
                   D / "AchillesNonessentialControls.csv", {"Rnf113a1": "69942", "Rnf113a2": "66381"})
L["a1_depletes"] = L.Rnf113a1 >= DEPLETES
L["a2_depletes"] = L.Rnf113a2 >= DEPLETES
L["neither"] = ~(L.a1_depletes | L.a2_depletes)
R.to_csv(RES / "mouse_screens.tsv", sep="\t", index=False, float_format="%.6f")
L.to_csv(RES / "mouse_lines.tsv", sep="\t", index=False, float_format="%.6f")
X = excluded_recall(DL / "orcs" / "BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz",
                    DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", D / "AchillesCommonEssentialControls.csv",
                    D / "AchillesNonessentialControls.csv")
X.to_csv(RES / "mouse_screens_excluded.tsv", sep="\t", index=False, float_format="%.6f")
pd.set_option("display.width", 250)
print(R[["screen", "line", "lab", "score", "time_point", "recall", "Rnf113a1", "Rnf113a2"]].round(3).to_string(index=False))
print(L.round(3).to_string(index=False))
