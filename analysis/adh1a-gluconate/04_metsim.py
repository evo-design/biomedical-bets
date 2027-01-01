"""Step 4: METSIM metabolome-wide scans of the two ADH1A alleles and ADH1B Arg48His (public PheWeb, Yin et al. 2022).

Reads the PheWeb variant pages (every metabolite, with beta, SE, and P for the alternative allele): rs138883026-A
(Gly294Trp), rs28364331-G (the splice-region allele), and rs1229984 (alternative allele C, Arg48; z is flipped to the
T allele, His48, to match the other tables). Classifies metabolites as in step 1 and writes every row with its
metabolome-wide rank.
Outputs: results/metsim_rows.tsv, results/metsim_summary.json.
"""
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, METSIM, RES, write_tsv  # noqa: E402

CLASSES = [
    ("gluconate_family", r"gluconate|gluconic acid|gluconolactone|2-ketogluconic acid|2-keto-3-deoxy-gluconate"),
    ("aldonate", r"gulonate\*?|mannonate\*?|arabonate/xylonate|ribonate|ribonic acid|lyxonate|galactonate|"
                 r"threonate|erythronate\*?|erythronate/threonate|arabonate|xylonate"),
    ("alditol", r"mannitol/sorbitol|sorbitol|mannitol|arabitol/xylitol|arabitol|xylitol|ribitol|erythritol|threitol|"
                r"galactitol \(dulcitol\)|galactitol"),
    ("cyclic_polyol", r"myo-inositol|chiro-inositol|inositol|1,5-anhydroglucitol \(1,5-ag\)"),
    ("sugar", r"glucose|mannose|xylose|arabinose|ribose|fructose|galactose|sorbose|xylulose|ribulose/xylulose|"
              r"ribulose|lyxose|sedoheptulose"),
    ("control_acid", r"glucuronate"),
]
FLIP = {"ADH1B": -1}   # orient ADH1B to the His48 (T) allele


def classify(name):
    t = name.lower().strip()
    for cls, pat in CLASSES:
        if re.fullmatch("(" + pat + ")", t):
            return cls
    return ""


def main():
    rows = []
    for tag, v in METSIM.items():
        d = json.load(open(DL / "metsim" / f"api_{v}.json"))
        s = FLIP.get(tag, 1)
        for p in d["phenos"]:
            b, se, pv = p.get("beta"), p.get("sebeta"), p.get("pval")
            if b is None or se is None or pv is None:
                print(f"WARN {v}: {p.get('phenostring')} lacks beta, SE, or P; skipped")
                continue
            rows.append(dict(allele=tag, variant=v, metabolite=p["phenostring"], cls=classify(p["phenostring"]),
                             category=p.get("category", ""), beta=s * b, se=se, p=pv,
                             z=s * b / se if se else float("nan"), n=p.get("num_samples"), maf=p.get("maf")))
    df = pd.DataFrame(rows)
    if df.empty:
        raise SystemExit("no METSIM rows")
    df["rank"] = df.groupby("allele")["p"].rank(method="first").astype(int)
    df = df.sort_values(["allele", "rank"]).reset_index(drop=True)
    write_tsv(df, RES / "metsim_rows.tsv")
    summ = {}
    for tag, g in df.groupby("allele"):
        g = g.sort_values("rank")
        glu = g[g["metabolite"].str.lower() == "gluconate"].iloc[0]
        nxt = g[g["metabolite"].str.lower() != "gluconate"].iloc[0]
        bonf = 0.05 / len(g)
        summ[tag] = dict(n_metabolites=int(len(g)), bonferroni=bonf, n_below_bonferroni=int((g["p"] < bonf).sum()),
                         gluconate=dict(beta=float(glu["beta"]), se=float(glu["se"]), p=float(glu["p"]),
                                        z=float(glu["z"]), rank=int(glu["rank"]), n=int(glu["n"]), maf=float(glu["maf"])),
                         next=dict(metabolite=nxt["metabolite"], p=float(nxt["p"]), z=float(nxt["z"])),
                         neglog10_gap=float(-math.log10(glu["p"]) + math.log10(nxt["p"])))
        cl = g[g["cls"] != ""]
        summ[tag]["classes"] = {f"{r.cls}|{r.metabolite}": round(float(r.z), 4) for r in cl.itertuples()}
    with open(RES / "metsim_summary.json", "w") as fo:
        json.dump(summ, fo, indent=1, sort_keys=True)
    for tag, s in summ.items():
        print(tag, json.dumps({k: v for k, v in s.items() if k != "classes"}))


if __name__ == "__main__":
    main()
