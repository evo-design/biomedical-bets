"""Step 2: look up every cis CTSH pQTL lead in the coronary outcomes, the SomaScan study, and 1000 Genomes.

Instruments are the leads of the Olink CTSH credible sets (UKB-PPP, Open Targets 26.12) on chromosome 15 within 1 Mb of
CTSH (Ensembl gene coordinates). For each lead:
  - Olink effect (Open Targets reported marginal beta and SE per alternative allele, in SD units), PIP, and EAF;
  - FinnGen R12 I9_CHD (GRCh38, log odds per alternative allele), matched on position and ref/alt (or swapped);
  - Pan-UK Biobank phecode 411.4 (coronary atherosclerosis; GRCh37 after liftover; EUR columns), matched the same way,
    and kept only if its European-control alt-allele frequency is within 0.05 of the Olink (UK Biobank) frequency;
  - eQTL Catalogue QTD000584 SomaScan aptamer CTSH.8465.52.3 (the aptamer Open Targets carries) where fetched;
  - r2 with rs7165139 and with the FinnGen CHD signal-2 lead rs147228279 among the 503 Europeans of 1000 Genomes
    phase 3 (phased genotypes, haplotype r2), where the variant is in that panel.

Outputs (results/): instruments.tsv (one row per lead), ld_1000g_eur.tsv (pairwise r2 among the fetched variants).
"""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import COLOC_LEAD, DL, OLINK, RES, lift, load_chain, read_region, write_tsv  # noqa: E402

CIS = 1_000_000

# ------------------------------------------------------------------ Olink CTSH leads within 1 Mb of CTSH
gene = json.loads((DL / "ensembl" / "gene_CTSH.json").read_text())
g0, g1 = int(gene["start"]), int(gene["end"])
sets = pd.read_csv(RES / "ot_ctsh_sets.tsv", sep="\t")
mem = pd.read_csv(RES / "ot_ctsh_members.tsv.gz", sep="\t")
ol = sets[(sets["studyId"] == OLINK) & (sets["chromosome"].astype(str) == "15")].copy()
ol["pos"] = ol["leadVariantId"].str.split("_").str[1].astype(int)
ol = ol[(ol["pos"] >= g0 - CIS) & (ol["pos"] <= g1 + CIS)].copy()
lead_rows = mem.merge(ol[["id", "leadVariantId"]], left_on=["credibleSetId", "variantId"],
                      right_on=["id", "leadVariantId"], how="inner")
if len(lead_rows) != len(ol):
    raise RuntimeError(f"lead member rows {len(lead_rows)} != sets {len(ol)}")
ins = ol[["id", "rank", "leadVariantId", "pos", "logBayesFactor"]].merge(
    lead_rows[["credibleSetId", "reportedBeta", "reportedStandardError", "pValueMantissa", "pValueExponent",
               "effectAlleleFrequency", "posteriorProbability"]],
    left_on="id", right_on="credibleSetId", how="left").drop(columns=["credibleSetId"])
ins = ins.rename(columns={"id": "credibleSetId", "leadVariantId": "variantId", "reportedBeta": "b_olink",
                          "reportedStandardError": "se_olink", "posteriorProbability": "pip_olink",
                          "effectAlleleFrequency": "eaf_olink"})
ins[["ref", "alt"]] = ins["variantId"].str.split("_", expand=True)[[2, 3]]
ins["palindromic"] = [{r, a} in ({"A", "T"}, {"C", "G"}) for r, a in zip(ins["ref"], ins["alt"])]
print(f"Olink CTSH leads within 1 Mb of CTSH ({g0}-{g1}): {len(ins)}")


def match(df, pos, ref, alt, beta, se, pcol=None, nlp=None, afcol=None):
    """Outcome row at pos with alleles ref/alt (or swapped). Returns beta per alt allele of the pQTL lead, se, P, AF."""
    m = df[(df["pos"] == pos) & (((df["ref"] == ref) & (df["alt"] == alt)) | ((df["ref"] == alt) & (df["alt"] == ref)))]
    if len(m) == 0:
        return None
    if len(m) > 1:
        raise RuntimeError(f"several rows at {pos} {ref}/{alt}")
    r = m.iloc[0]
    flip = r["ref"] == alt
    b = float(r[beta]) * (-1 if flip else 1)
    p = float(r[pcol]) if pcol else 10 ** (-float(r[nlp]))
    af = None
    if afcol is not None and pd.notna(r[afcol]):
        af = float(r[afcol])
        af = 1 - af if flip else af
    return b, float(r[se]), p, af, bool(flip)


# ------------------------------------------------------------------ FinnGen R12 I9_CHD (GRCh38)
fg = read_region(DL / "finngen" / "I9_CHD_15q25.tsv.gz")
fg["pos"] = fg["pos"].astype(int)
# ------------------------------------------------------------------ Pan-UK Biobank phecode 411.4 (GRCh37)
pk = read_region(DL / "panukb" / "phecode-411.4-both_sexes_15q25.tsv.gz")
pk["pos"] = pk["pos"].astype(int)
pk = pk[pk["beta_EUR"].notna()].copy()
pk["af_EUR"] = pd.to_numeric(pk["af_controls_EUR"])   # alt-allele frequency among European controls
blocks = load_chain(DL / "ucsc" / "hg38ToHg19.over.chain.gz", "chr15")
# ------------------------------------------------------------------ SomaScan (INTERVAL), aptamer CTSH.8465.52.3
so = pd.read_csv(DL / "eqtlcatalogue" / "QTD000584_CTSH_rows.tsv.gz", sep="\t")
so = so[so["molecular_trait_id"].str.startswith("CTSH.8465.52.3")].rename(columns={"position": "pos"})

rows = []
for _, r in ins.iterrows():
    out = r.to_dict()
    f = match(fg, r["pos"], r["ref"], r["alt"], "beta", "sebeta", pcol="pval", afcol="af_alt")
    if f:
        out.update(fg_beta=f[0], fg_se=f[1], fg_p=f[2], fg_af=f[3], fg_flip=f[4])
    chrom37, p37, strand = lift(blocks, int(r["pos"]))
    if chrom37 != "15" or strand != "+":
        raise RuntimeError(f"{r['variantId']} lifts to {chrom37}:{p37} ({strand})")
    out["pos37"] = p37
    k = match(pk, p37, r["ref"], r["alt"], "beta_EUR", "se_EUR", nlp="neglog10_pval_EUR", afcol="af_EUR")
    if k:
        out.update(pk_beta=k[0], pk_se=k[1], pk_p=k[2], pk_af=k[3], pk_flip=k[4])
    s = match(so, r["pos"], r["ref"], r["alt"], "beta", "se", pcol="pvalue")
    if s:
        out.update(soma_beta=s[0], soma_se=s[1], soma_p=s[2], soma_flip=s[4])
    rows.append(out)
ins = pd.DataFrame(rows)

# ------------------------------------------------------------------ allele-frequency check for Pan-UK Biobank
# Pan-UK Biobank and the Olink pQTLs both come from UK Biobank Europeans, so the same variant call should have the
# same alt-allele frequency. A row matched by position and alleles whose frequency differs by AF_TOL or more is not
# treated as the same variant: its effect is kept aside (pk_*_afdisc) and left out of every Pan-UK Biobank test.
AF_TOL = 0.05
ins["pk_af_diff"] = (ins["pk_af"] - ins["eaf_olink"]).abs()
disc = ins["pk_af_diff"] >= AF_TOL
ins["pk_af_concordant"] = np.where(ins["pk_beta"].notna(), ~disc, np.nan)
for c in ("beta", "se", "p"):
    ins[f"pk_{c}_afdisc"] = ins[f"pk_{c}"].where(disc)
    ins.loc[disc, f"pk_{c}"] = np.nan
print("Pan-UK Biobank rows left out for allele-frequency mismatch:")
print(ins.loc[disc, ["variantId", "eaf_olink", "pk_af", "pk_af_diff"]].to_string())

# ------------------------------------------------------------------ 1000 Genomes phase 3 Europeans: haplotype r2
panel = pd.read_csv(DL / "1000g" / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t", usecols=[0, 1, 2])
eur = set(panel.loc[panel["super_pop"] == "EUR", "sample"])
haps, ids = {}, {}
with gzip.open(DL / "1000g" / "chr15_leads.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        p = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = [i for i, s in enumerate(p) if s in eur]
            continue
        pos37, rsid, ref, alt = int(p[1]), p[2], p[3], p[4]
        if "," in alt:
            raise RuntimeError(f"multi-allelic 1000 Genomes row at {pos37}")
        h = np.array([int(a) for i in cols for a in p[i].split(":")[0].split("|")], dtype=float)
        haps[pos37] = (rsid, ref, alt, h)
print(f"1000 Genomes EUR samples: {len(cols)}; variants: {len(haps)}")
if len(cols) != 503:
    raise RuntimeError("expected 503 European samples")


def r2(a, b):
    x, y = haps[a][3], haps[b][3]
    return float(np.corrcoef(x, y)[0, 1] ** 2)


ld = []
keys = sorted(haps)
for i, a in enumerate(keys):
    for b in keys[i + 1:]:
        ld.append({"pos37_a": a, "rsid_a": haps[a][0], "pos37_b": b, "rsid_b": haps[b][0], "r2_eur": r2(a, b)})
ld = pd.DataFrame(ld)
P_COLOC = 79146243    # rs7165139 (GRCh37)
P_SIG2 = 79142159     # rs147228279, FinnGen CHD signal-2 lead (GRCh37)
ins["rsid_1000g"] = [haps[p][0] if p in haps else "" for p in ins["pos37"]]
ins["eaf_1000g_eur"] = [float(haps[p][3].mean()) if p in haps and haps[p][2] == a else np.nan
                        for p, a in zip(ins["pos37"], ins["alt"])]
ins["r2_coloc_lead"] = [r2(P_COLOC, p) if p in haps else np.nan for p in ins["pos37"]]
ins["r2_chd_signal2"] = [r2(P_SIG2, p) if p in haps else np.nan for p in ins["pos37"]]
if ins.loc[ins["variantId"] == COLOC_LEAD, "rsid_1000g"].item() != "rs7165139":
    raise RuntimeError("coloc lead not matched in 1000 Genomes")
ins = ins.sort_values("rank").reset_index(drop=True)
write_tsv(ins, RES / "instruments.tsv")
write_tsv(ld, RES / "ld_1000g_eur.tsv")

# ------------------------------------------------------------------ small extracts read by 04_numbers.py and 05_fig1.py
# (so that `run_all.sh figures` reads committed files only)
write_tsv(fg[["pos", "mlogp"]], RES / "finngen_chd_15q25.tsv.gz")   # FinnGen I9_CHD window, values as downloaded
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
genes = {}
for g in ("CTSH", "MORF4L1", "ADAMTS7", "RASGRF1"):
    d = json.loads((DL / "ensembl" / f"gene_{g}.json").read_text())
    genes[g] = {"id": f"{d['id']}.{d['version']}", "start": int(d["start"]), "end": int(d["end"])}
annot = {"finngen_I9_CHD": {"num_cases": int(man.loc["I9_CHD", "num_cases"]),
                            "num_controls": int(man.loc["I9_CHD", "num_controls"])},
         "n_1000g_eur": int((panel["super_pop"] == "EUR").sum()),
         "genes_grch38": genes}
with open(RES / "locus_annotation.json", "w") as f:
    json.dump(annot, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote results/locus_annotation.json", flush=True)
print(ins[["rank", "variantId", "rsid_1000g", "b_olink", "fg_beta", "pk_beta", "soma_beta", "r2_coloc_lead"]]
      .to_string())
