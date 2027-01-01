"""Dsc3 mouse alleles: IMPC viability counts for the tm1b null and MGI's phenotype records for every Dsc3 allele.

    python3 -I analysis/dsc3-preimplantation-lethality/01_mouse.py

IMPC: the viability rows of the Dsc3<tm1b(EUCOMM)Wtsi> colony (primary screen before weaning; embryonic screens at
E12.5, E14.5-E15.5, and E18.5): genotype counts, dead embryos, gross defects, resorptions, and IMPC's outcome calls;
and the colony's significant phenotype calls by zygosity (genotype-phenotype core, impc/gp_dsc3.json).
Exploratory statistics: the homozygous fraction with an exact (Clopper-Pearson) 95% interval and a two-sided exact
binomial test against the Mendelian 25%. MGI: allele attributes (MGI_PhenotypicAllele.rpt) and the phenotype terms
of each Dsc3 genotype (MGI_GenePheno.rpt, MP names from VOC_MammalianPhenotype.rpt).
Writes results/impc_viability.tsv, results/mgi_dsc3.tsv, and results/mouse.json.
"""
import json
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "dsc3-preimplantation-lethality"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------- IMPC
docs = json.loads((DL / "impc/via_dsc3.json").read_text())["response"]["docs"]
if not docs:
    raise SystemExit("ERROR: no IMPC viability rows")
colonies = {(d["colony_id"], d["allele_symbol"], d["phenotyping_center"], d["strain_name"]) for d in docs}
if len(colonies) != 1:
    raise SystemExit(f"ERROR: expected one IMPC colony, found {colonies}")
colony = sorted(colonies)[0]
val = {}
for d in docs:
    key = (d["procedure_name"], d["parameter_name"])
    if key in val:
        raise SystemExit(f"ERROR: duplicate IMPC row {key}")
    val[key] = d.get("data_point", d.get("category"))

STAGES = [("Viability E12.5 Secondary Screen", "E12.5", "embryos"),
          ("Viability E14.5-E15.5 Secondary Screen", "E14.5-E15.5", "embryos"),
          ("Viability E18.5 Secondary Screen", "E18.5", "embryos"),
          ("Viability Primary Screen", "before weaning", "pups")]
rows = []
for proc, stage, unit in STAGES:
    wt, het, hom = (int(val[(proc, f"Total {unit} {g}")]) for g in ("WT", "heterozygous", "homozygous"))
    tot = int(val[(proc, f"Total {unit}")])
    if wt + het + hom != tot:
        raise SystemExit(f"ERROR: genotype counts do not sum to the total at {stage}")
    outcome = val[(proc, "Outcome" if unit == "embryos" else "Viability Outcome")]
    r = {"stage": stage, "total": tot, "wt": wt, "het": het, "hom": hom, "outcome": outcome,
         "hom_frac": hom / tot}
    ci = binomtest(hom, tot, 0.25).proportion_ci(method="exact")
    r["hom_ci_lo"], r["hom_ci_hi"] = ci.low, ci.high
    r["binom_p_vs_25"] = binomtest(hom, tot, 0.25).pvalue
    r["hom_expected"] = 0.25 * tot
    if unit == "embryos":
        r["dead_hom"] = int(val[(proc, "Total dead homozygous")])
        r["dead_all"] = int(val[(proc, "Total dead embryos")])
        r["gross_defect_hom"] = int(val[(proc, "Total gross defect at dissection (alive or dead) homozygous")])
        r["gross_defect_het"] = int(val[(proc, "Total gross defect at dissection (alive or dead) heterozygous")])
        r["gross_defect_wt"] = int(val[(proc, "Total gross defect at dissection (alive or dead) WT")])
        r["resorptions"] = int(val[(proc, "Number of reabsorptions")])
    rows.append(r)
V = pd.DataFrame(rows)

# IMPC's significant phenotype calls for the same colony (genotype-phenotype core)
gp = json.loads((DL / "impc/gp_dsc3.json").read_text())["response"]["docs"]
gp_hom = sorted({d["mp_term_name"] for d in gp if d["zygosity"] == "homozygote" and d["colony_id"] == colony[0]
                 and d["allele_symbol"] == colony[1]})
gp_het = sorted({d["mp_term_name"] for d in gp if d["zygosity"] == "heterozygote" and d["colony_id"] == colony[0]
                 and d["allele_symbol"] == colony[1]})
print("IMPC homozygous calls:", gp_hom)
if "preweaning lethality, complete penetrance" not in gp_hom:
    raise SystemExit("ERROR: IMPC no longer records preweaning lethality, complete penetrance for tm1b homozygotes")
V.to_csv(OUT / "impc_viability.tsv", sep="\t", index=False, float_format="%.6g")
print(V.to_string())
emb = V[V.stage != "before weaning"]

# ---------------------------------------------------------------- MGI
mp = {}
for line in open(DL / "mgi/VOC_MammalianPhenotype.rpt"):
    t = line.rstrip("\n").split("\t")
    mp[t[0]] = t[1]
alle = {}
for line in open(DL / "mgi/MGI_PhenotypicAllele.rpt"):
    if line.startswith("#"):
        continue
    t = line.rstrip("\n").split("\t")
    if len(t) > 7 and t[7] == "Dsc3":
        alle[t[1]] = {"allele_id": t[0], "type": t[3], "attributes": t[4], "pubmed": t[5]}
if not alle:
    raise SystemExit("ERROR: no Dsc3 alleles in MGI_PhenotypicAllele.rpt")
geno = []
for line in open(DL / "mgi/MGI_GenePheno.rpt"):
    t = line.rstrip("\n").split("\t")
    if len(t) > 6 and t[0].startswith("Dsc3<"):
        geno.append({"genotype": t[0], "background": t[3], "mp_id": t[4], "mp_name": mp[t[4]], "pubmed": t[5]})
G = pd.DataFrame(geno).sort_values(["genotype", "mp_id"]).reset_index(drop=True)
if G.empty:
    raise SystemExit("ERROR: no Dsc3 genotypes in MGI_GenePheno.rpt")
G.to_csv(OUT / "mgi_dsc3.tsv", sep="\t", index=False)
print(G.to_string())


def hom_terms(a):
    return sorted(G.loc[G.genotype == f"Dsc3<{a}>/Dsc3<{a}>", "mp_name"])


mgi = {a: {**alle[f"Dsc3<{a}>"], "hom_terms": hom_terms(a),
           "background": sorted(set(G.loc[G.genotype == f"Dsc3<{a}>/Dsc3<{a}>", "background"]))}
       for a in ("tm1Pko", "tm2Pko", "tm1b(EUCOMM)Wtsi")}
for a, m in mgi.items():
    print(a, m)
if "embryonic lethality before implantation, complete penetrance" not in mgi["tm1Pko"]["hom_terms"]:
    raise SystemExit("ERROR: MGI no longer records preimplantation lethality for tm1Pko")
if "preweaning lethality, complete penetrance" not in mgi["tm1b(EUCOMM)Wtsi"]["hom_terms"]:
    raise SystemExit("ERROR: MGI no longer records preweaning lethality, complete penetrance for tm1b homozygotes")

res = {"impc": {"colony": colony[0], "allele": colony[1], "center": colony[2], "strain": colony[3],
                "stages": {r["stage"]: {k: v for k, v in r.items() if k != "stage"} for r in rows},
                "embryos_total": int(emb.total.sum()), "embryos_hom": int(emb.hom.sum()),
                "embryos_dead_hom": int(emb.dead_hom.sum()), "embryos_dead_all": int(emb.dead_all.sum()),
                "e12_e15_hom": int(emb.hom.iloc[:2].sum()), "e12_e15_total": int(emb.total.iloc[:2].sum()),
                "gp_hom_terms": gp_hom, "gp_het_terms": gp_het},
       "mgi": mgi, "n_mgi_dsc3_alleles": len(alle)}
json.dump(res, open(OUT / "mouse.json", "w"), indent=1, sort_keys=True)
print("wrote mouse.json")
