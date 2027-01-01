"""Annotation enrichment of the rs56278466 hub proteins, the MRC1 region, and blood measures.

Inputs: results/hub_rows.tsv, results/panel.tsv, results/window_rows.tsv, results/unplaced_rows.tsv,
results/requests.tsv (01_sets.py);
DATA/mrc1-glycoprotein-hub/dl/uniprot/uniprot_human_sp.tsv.gz; DATA/.../dl/rows (fetch_data.sh rows);
DATA/.../dl/ensembl/rs56278466.json; DATA/.../dl/gtex/mrc1_spleen_rs56278466.json.
Outputs:
  results/panel_annotation.tsv   every Olink panel protein mapped to UniProt, its classes, and whether it is a hub protein
  results/enrichment.tsv         hub against the rest of the panel, for each class (Fisher's exact test, two-sided)
  results/enrichment_within.tsv  the same within glycoproteins and within secreted or membrane proteins
  results/hub_effects.tsv        hub proteins with their effect of G and class
  results/region_rows.tsv        curated rows within 250 kb, placed by the catalog or, for rows without a catalog
                                 position, by their rsID in the MRC1-region summary statistics
  results/region_variants.tsv    curated variants within 250 kb: effects on plasma MRC1, BCAN, and CNTN2
  results/mrc1_region_lead.tsv   the variant with the largest |z| for plasma MRC1 in the MRC1-region file
  results/point_rows.tsv         rs56278466-G in the MRC1, BCAN, CNTN2, and blood-measure files
  results/allele_frequencies.tsv G-allele frequency of rs56278466 in reference populations (Ensembl) and in GTEx v10
  results/gtex_spleen.tsv        the MRC1 eQTL in GTEx v10 spleen at rs56278466 (effect of G)
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

RES = A / "results"
DL = DATA / "mrc1-glycoprotein-hub" / "dl"
POS = 17833858
# "axon" but not "axoneme" (cilia); "synap" but not meiotic "synapsis" or "synaptonemal"
NEURAL = (r"axon(?!em)|synap(?!sis|tonemal)|neuron projection|nervous system development|dendrite|neurogenesis|"
          r"neuron differentiation")

# 1. Annotation classes from UniProt (reviewed human entries)
u = pd.read_csv(DL / "uniprot" / "uniprot_human_sp.tsv.gz", sep="\t", dtype=str).fillna("")
u = u[u["Gene Names (primary)"] != ""].drop_duplicates("Gene Names (primary)").set_index("Gene Names (primary)")


def ann(name):
    """Classes of a panel protein; names like 'AMY1A or AMY1B' use the first symbol found in UniProt."""
    for s in (x.strip() for x in name.split(" or ")):
        if s in u.index:
            r = u.loc[s]
            go = (r["Gene Ontology (biological process)"] + " " + r["Gene Ontology (cellular component)"]).lower()
            kw = r["Keywords"]
            neural = bool(re.search(NEURAL, go))
            adh = "cell adhesion" in r["Gene Ontology (biological process)"].lower() or "Cell adhesion" in kw
            pg = "Proteoglycan" in kw
            sig, tm = r["Signal peptide"] != "", r["Transmembrane"] != ""
            loc = (r["Subcellular location [CC]"] + " " + r["Gene Ontology (cellular component)"]).lower()
            cyto = (not sig) and (not tm) and ("cytoplasm" in loc or "cytosol" in loc)
            return dict(protein=name, uniprot=r["Entry"], glyco="Glycoprotein" in kw, neural=neural, adhesion=adh,
                        proteoglycan=pg, neural_adhesion=neural and (adh or pg), cytosolic=cyto,
                        secreted_or_membrane=sig or tm)
    return None


panel = pd.read_csv(RES / "panel.tsv", sep="\t", dtype=str)
hub = pd.read_csv(RES / "hub_rows.tsv", sep="\t")
rows = [ann(p) for p in sorted(set(panel.protein))]
pa = pd.DataFrame([r for r in rows if r is not None])
pa["hub"] = pa.protein.isin(set(hub.protein))
missing = sorted(set(hub.protein) - set(pa.protein))
if missing:
    sys.exit(f"hub proteins not mapped to UniProt: {missing}")
pa.to_csv(RES / "panel_annotation.tsv", sep="\t", index=False)
print(f"panel proteins {panel.protein.nunique()}, mapped to UniProt {len(pa)}; hub {pa.hub.sum()}")

CLASSES = ["glyco", "secreted_or_membrane", "neural", "adhesion", "neural_adhesion", "proteoglycan", "cytosolic"]


def enrich(df):
    out = []
    for c in CLASSES:
        a = int((df.hub & df[c]).sum()); b = int((df.hub & ~df[c]).sum())
        cc = int((~df.hub & df[c]).sum()); d = int((~df.hub & ~df[c]).sum())
        o, p = fisher_exact([[a, b], [cc, d]])
        out.append(dict(cls=c, hub_with=a, hub_total=a + b, hub_frac=a / (a + b), rest_with=cc, rest_total=cc + d,
                        rest_frac=cc / (cc + d), odds_ratio=o, p=p))
    return pd.DataFrame(out)


en = enrich(pa)
en.to_csv(RES / "enrichment.tsv", sep="\t", index=False, float_format="%.6g")
print(en.round(4).to_string(index=False))
within = []
for stratum in ["glyco", "secreted_or_membrane"]:
    e = enrich(pa[pa[stratum]])
    e.insert(0, "stratum", stratum)
    within.append(e[e.cls.isin(["neural", "adhesion", "neural_adhesion", "proteoglycan"])])
wi = pd.concat(within)
wi.to_csv(RES / "enrichment_within.tsv", sep="\t", index=False, float_format="%.6g")
print(wi.round(4).to_string(index=False))

he = hub.merge(pa.drop(columns="hub"), on="protein", how="left").sort_values("beta", ascending=False)
he.to_csv(RES / "hub_effects.tsv", sep="\t", index=False, float_format="%.6g")

# 2. MRC1 region: every curated variant within 250 kb, effects on plasma MRC1, BCAN, and CNTN2
rq = pd.read_csv(RES / "requests.tsv", sep="\t", dtype={"chrom": str})


def load(protein):
    r = rq[rq.protein == protein].iloc[0]
    d = pd.read_csv(DL / "rows" / f"{r.accession}__{r.chrom}_{r.start}_{r.end}.tsv", sep="\t",
                    dtype={"effect_allele": str, "other_allele": str})
    if d.empty:
        sys.exit(f"no rows for {protein}")
    return d


reg = {p: load(p) for p in ("MRC1", "BCAN", "CNTN2")}
m = reg["MRC1"].assign(z=reg["MRC1"].beta / reg["MRC1"].standard_error)
lead = m.loc[[m.z.abs().idxmax()], ["base_pair_location", "rs_id", "effect_allele", "other_allele",
                                    "effect_allele_frequency", "beta", "standard_error", "z", "p_value"]]
lead.to_csv(RES / "mrc1_region_lead.tsv", sep="\t", index=False, float_format="%.6g")
print("strongest MRC1 association in the region:", lead.to_dict("records")[0])
win = pd.read_csv(RES / "window_rows.tsv", sep="\t", dtype={"CHR_POS": str})
win["position_source"] = "catalog"
# Curated rows without a catalog position: place them by rsID (current or merged) in the MRC1-region file
unp = pd.read_csv(RES / "unplaced_rows.tsv", sep="\t", dtype={"CHR_POS": str})
m = reg["MRC1"]
where = {**dict(zip(m.rsid, m.base_pair_location)), **dict(zip(m.rs_id, m.base_pair_location))}
placed = unp[unp.SNPS.isin(where)].copy()
placed["CHR_ID"], placed["CHR_POS"] = "10", placed.SNPS.map(where).astype(int).astype(str)
placed["position_source"] = "summary statistics"
print(f"curated rows placed in the region by rsID: {len(placed)} ({sorted(set(placed.SNPS))})")
win = pd.concat([win, placed]).sort_values(["SNPS", "protein"])
win.to_csv(RES / "region_rows.tsv", sep="\t", index=False, float_format="%.6g")
print(f"proteins with a curated association within 250 kb: {win.protein.nunique()}; variants: {win.SNPS.nunique()}")
vs = win.groupby(["SNPS", "CHR_POS"]).protein.apply(lambda s: ";".join(sorted(set(s)))).reset_index()
vs["n_proteins"] = vs.protein.str.count(";") + 1
out = []
for _, v in vs.iterrows():
    pos = int(v.CHR_POS)
    b = reg["BCAN"][reg["BCAN"].base_pair_location == pos]
    if len(b) != 1:
        print(f"WARN {v.SNPS}: {len(b)} BCAN rows, skipped", file=sys.stderr)
        continue
    b = b.iloc[0]
    up, down = (b.effect_allele, b.other_allele) if b.beta > 0 else (b.other_allele, b.effect_allele)   # BCAN-raising
    rec = dict(rsid=v.SNPS, pos=pos, bcan_raising_allele=up, n_curated_proteins=int(v.n_proteins))
    for p, d in reg.items():
        x = d[(d.base_pair_location == pos) & (((d.effect_allele == up) & (d.other_allele == down)) |
                                               ((d.effect_allele == down) & (d.other_allele == up)))]
        if len(x) != 1:
            sys.exit(f"{v.SNPS}: {len(x)} {p} rows")
        x = x.iloc[0]
        s = 1 if x.effect_allele == up else -1
        rec[f"{p}_beta"], rec[f"{p}_z"] = s * x.beta, s * x.beta / x.standard_error
        if p == "MRC1":
            rec["freq"] = x.effect_allele_frequency if s == 1 else 1 - x.effect_allele_frequency
    out.append(rec)
rv = pd.DataFrame(out).sort_values("pos").reset_index(drop=True)
rv["pattern"] = np.select([(rv.MRC1_z <= -3) & (rv.BCAN_z >= 3), (rv.MRC1_z >= 3) & (rv.BCAN_z >= 3),
                           (rv.MRC1_z.abs() >= 3) & (rv.BCAN_z < 3), (rv.MRC1_z.abs() < 3) & (rv.BCAN_z >= 3)],
                          ["inverse", "same direction", "MRC1 only", "BCAN only"], "neither")
rv.to_csv(RES / "region_variants.tsv", sep="\t", index=False, float_format="%.6g")
print(rv[["rsid", "freq", "MRC1_beta", "MRC1_z", "BCAN_beta", "BCAN_z", "pattern"]].round(3).to_string(index=False))

# 3. rs56278466-G in each file
pr = []
for _, r in rq.iterrows():
    d = pd.read_csv(DL / "rows" / f"{r.accession}__{r.chrom}_{r.start}_{r.end}.tsv", sep="\t",
                    dtype={"effect_allele": str, "other_allele": str})
    x = d[(d.base_pair_location == POS) & (d.effect_allele.isin(["G", "T"])) & (d.other_allele.isin(["G", "T"]))]
    if len(x) != 1:
        sys.exit(f"{r.protein}: {len(x)} rows at rs56278466")
    x = x.iloc[0]
    s = 1 if x.effect_allele == "G" else -1
    pr.append(dict(measure=r.protein, accession=r.accession, beta=s * x.beta, se=x.standard_error,
                   z=s * x.beta / x.standard_error, p=x.p_value, freq_G=x.effect_allele_frequency if s == 1 else
                   1 - x.effect_allele_frequency, n=x.n))
pt = pd.DataFrame(pr).sort_values("measure")
pt.to_csv(RES / "point_rows.tsv", sep="\t", index=False, float_format="%.6g")
print(pt.round(4).to_string(index=False))

# 4. Reference allele frequencies (Ensembl variation endpoint)
ens = json.load(open(DL / "ensembl" / "rs56278466.json"))
af = []
for p in ens.get("populations", []):
    if p.get("allele") == "G" and p["population"] in ("gnomADg:nfe", "1000GENOMES:phase_3:EUR"):
        af.append(dict(population=p["population"], freq_G=float(p["frequency"])))

# 5. GTEx v10 spleen eQTL for MRC1 (variant chr10_17833858_T_G_b38: reference T, alternative G)
gt = json.load(open(DL / "gtex" / "mrc1_spleen_rs56278466.json"))
if gt["variantId"] != "chr10_17833858_T_G_b38" or gt["geneSymbol"] != "MRC1":
    sys.exit("unexpected GTEx record")
n = gt["homoRefCount"] + gt["hetCount"] + gt["homoAltCount"]
af.append(dict(population="GTEx v10 spleen donors", freq_G=(2 * gt["homoAltCount"] + gt["hetCount"]) / (2 * n)))
pd.DataFrame([dict(gene="MRC1", tissue="Spleen", nes_G=gt["nes"], p=gt["pValue"], n=n, TT=gt["homoRefCount"],
                   TG=gt["hetCount"], GG=gt["homoAltCount"])]).to_csv(RES / "gtex_spleen.tsv", sep="\t", index=False)
print(f"GTEx v10 spleen MRC1: NES {gt['nes']:.3f}, p {gt['pValue']:.2g}, n {n}")
af = pd.DataFrame(af).sort_values("population")
af.to_csv(RES / "allele_frequencies.tsv", sep="\t", index=False)
print(af.to_string(index=False))
