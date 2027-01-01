"""Step 4: the same locus in the UK Biobank Pharma Proteomics Project (UKB-PPP, Olink, about 33,000 donors).

Reads  Open Targets Platform 26.12 (study, credible_set), the HGNC complete set, UniProt (lengths), ST1 and
       results/hits.tsv.
Also reads Ensembl pairwise linkage disequilibrium (fetch_data.sh) between the LDH-lowering NINJ1 variant rs12342201
and the mass-spectrometry leads.
Writes results/ukbppp_targets.tsv    UKB-PPP proteins with a credible set led from chr9:92.9-93.4 Mb, with length
       results/ukbppp_assayed.tsv    UKB-PPP assayed proteins (background) with length
       results/numbers_04.json

Two questions: (1) Of the NINJ1-locus mass-spectrometry targets that Olink also measures in UKB-PPP, how many have a
credible set led from the locus? (2) Are the proteins that UKB-PPP does tie to the locus unusually small?
A protein's length is the UniProt canonical length of the first of its HGNC UniProt accessions found in Swiss-Prot.
"""
import json

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy.stats import mannwhitneyu

from common import DL, HGNC, OT, RES, UKB_HI, UKB_LO, uniprot, write_json

out = {}
up = uniprot()
hg = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id", "uniprot_ids"], dtype=str)
e2s = dict(zip(hg.ensembl_gene_id, hg.symbol))
e2u = dict(zip(hg.ensembl_gene_id, hg.uniprot_ids))


def to_pandas(tbl):
    """Arrow table to pandas, decoding dictionary-encoded columns (unsigned indices do not convert directly)."""
    cols = {n: (pc.cast(tbl[n], pa.string()) if pa.types.is_dictionary(tbl[n].type) else tbl[n])
            for n in tbl.column_names}
    return pa.table(cols).to_pandas()


def length(e):
    us = e2u.get(e)
    if not isinstance(us, str):
        return np.nan
    for a in us.split("|"):
        if a in up.index:
            return float(up.loc[a, "Length"])
    return np.nan


study_files = sorted((OT / "study").glob("*.parquet"))
if not study_files:
    raise FileNotFoundError(f"no study parquet files under {OT / 'study'}")
st = pd.concat([to_pandas(pq.read_table(f, columns=["studyId", "projectId", "studyType", "geneId", "nSamples"],
                                        filters=[("studyType", "==", "pqtl")]))
                for f in study_files])
u = st[(st.projectId == "UKB_PPP_EUR") & (st.studyType == "pqtl")]
out["ukbppp_n_min"] = float(u.nSamples.min())
out["ukbppp_n_max"] = float(u.nSamples.max())
out["ukbppp_n_median"] = float(u.nSamples.median())
bg = pd.DataFrame({"geneId": sorted(u.geneId.dropna().unique())})
bg["symbol"] = bg.geneId.map(e2s)
bg["aa"] = bg.geneId.map(length)
out["ukbppp_assayed"] = len(bg)
out["ukbppp_assayed_with_length"] = int(bg.aa.notna().sum())
out["ukbppp_assayed_median_aa"] = float(bg.aa.median())

cs_files = sorted((OT / "credible_set").glob("*.parquet"))
if not cs_files:
    raise FileNotFoundError(f"no credible_set parquet files under {OT / 'credible_set'}")
cs = pd.concat([to_pandas(pq.read_table(f, columns=["studyId", "studyType", "chromosome", "leadVariantId"],
                                        filters=[("studyType", "==", "pqtl"), ("chromosome", "==", "9")]))
                for f in cs_files])
cs["leadpos"] = cs.leadVariantId.str.split("_").str[1].astype(int)
reg = cs[cs.leadpos.between(UKB_LO, UKB_HI)].merge(st[["studyId", "projectId", "geneId"]], on="studyId", how="left")
reg = reg[reg.projectId == "UKB_PPP_EUR"].copy()
reg["symbol"] = reg.geneId.map(e2s)
out["ukbppp_region_credible_sets"] = len(reg)
genes = set(reg.geneId.dropna())
ninj1 = [e for e, s in e2s.items() if s == "NINJ1"]
if len(ninj1) != 1:
    raise ValueError(f"NINJ1 Ensembl ID not unique in HGNC: {ninj1}")
out["ukbppp_ninj1_cis"] = ninj1[0] in genes
targets = bg[bg.geneId.isin(genes - set(ninj1))].sort_values("aa")
rest = bg[~bg.geneId.isin(set(targets.geneId))]
out["ukbppp_targets"] = len(targets)
out["ukbppp_targets_median_aa"] = float(targets.aa.median())
out["ukbppp_rest_median_aa"] = float(rest.aa.median())
out["ukbppp_targets_le250"] = int((targets.aa <= 250).sum())
out["ukbppp_mwu_p"] = float(mannwhitneyu(targets.aa.dropna(), rest.aa.dropna()).pvalue)
out["ukbppp_target_symbols"] = targets.symbol.tolist()
print(f"UKB-PPP assayed {len(bg)} (median {bg.aa.median()}); NINJ1-locus targets {len(targets)} median "
      f"{targets.aa.median()} vs rest {rest.aa.median()} P {out['ukbppp_mwu_p']:.2g}")
targets.to_csv(RES / "ukbppp_targets.tsv", sep="\t", index=False)
bg.assign(target=bg.geneId.isin(genes - set(ninj1))).to_csv(RES / "ukbppp_assayed.tsv", sep="\t", index=False)

# The mass-spectrometry targets that UKB-PPP also measures, and whether any has a credible set at the locus
hits = pd.read_csv(RES / "hits.tsv", sep="\t", dtype=str, keep_default_na=False)
s2e = {s: e for e, s in e2s.items()}
hit_genes = {s2e.get(s) for s in hits.hgnc_symbol if s} - {None}
both = sorted(hit_genes & set(bg.geneId))
out["ms_targets_in_ukbppp"] = len(both)
out["ms_targets_in_ukbppp_with_locus_cs"] = len(set(both) & genes)
out["ms_targets_in_ukbppp_symbols"] = sorted(e2s[e] for e in both)
# the same question over every pQTL study in Open Targets (any platform)
reg_all = cs[cs.leadpos.between(UKB_LO, UKB_HI)].merge(st[["studyId", "geneId"]], on="studyId", how="inner")
any_assayed = hit_genes & set(st.geneId.dropna())
out["ms_targets_in_any_pqtl"] = len(any_assayed)
out["ms_targets_in_any_pqtl_with_locus_cs"] = len(any_assayed & set(reg_all.geneId))
print(f"NINJ1-locus MS targets measured in UKB-PPP: {len(both)}; with a credible set led from the locus: "
      f"{out['ms_targets_in_ukbppp_with_locus_cs']}")
# Which variants lead the UKB-PPP credible sets at the locus, and their linkage with the mass-spectrometry leads
LDH_VARIANT = "9_93132682_G_A"   # rs12342201, the NINJ1 intron variant reported to lower serum LDH
lead_counts = reg.groupby("leadVariantId").geneId.nunique().sort_values(ascending=False)
out["ukbppp_region_lead_variants"] = len(lead_counts)
out["ukbppp_top_lead_variant"] = lead_counts.index[0]
out["ukbppp_top_lead_proteins"] = int(lead_counts.iloc[0])
out["ukbppp_ldh_variant_proteins"] = int(reg[reg.leadVariantId == LDH_VARIANT].geneId.nunique())
out["ukbppp_ldh_variant_targets"] = int(reg[(reg.leadVariantId == LDH_VARIANT)
                                            & reg.geneId.isin(set(targets.geneId))].geneId.nunique())
print("UKB-PPP lead variants at the locus:", lead_counts.to_dict())
ld = {}
for f in sorted((DL / "ensembl").glob("ld_*.json")):
    rows = json.loads(f.read_text())
    if not isinstance(rows, list):
        raise ValueError(f"unexpected Ensembl response in {f}: {rows}")
    ld[f.stem] = float(rows[0]["r2"]) if rows else None
if not ld:
    raise FileNotFoundError(f"no Ensembl LD files under {DL / 'ensembl'}")
pairs_ldh = {k: v for k, v in ld.items() if k.startswith("ld_rs12342201_")}
out["ld_ldh_vs_ms_leads_pairs"] = len(pairs_ldh)
out["ld_ldh_vs_ms_leads_all_below_005"] = all(v is None for v in pairs_ldh.values())
out["ld_reporting_floor_r2"] = 0.05
LEADS = {"rs4744177", "rs3750555", "rs7875586"}
for pop in ("EUR", "SAS"):
    rows = json.loads((DL / "ensembl" / f"window_rs12342201_{pop}.json").read_text())
    if not rows:
        raise ValueError(f"no LD partners returned for rs12342201 ({pop})")
    partners = {r["variation2"] if r["variation1"] == "rs12342201" else r["variation1"] for r in rows}
    out[f"ld_window_partners_{pop.lower()}"] = len(rows)
    out[f"ld_window_min_r2_{pop.lower()}"] = min(float(r["r2"]) for r in rows)
    out[f"ld_window_leads_among_partners_{pop.lower()}"] = len(LEADS & partners)
out["ld_control_r2_eur"] = ld["ld_rs3750555_rs4744177_EUR"]
out["ld_control_r2_sas"] = ld["ld_rs3750555_rs4744177_SAS"]
print("Ensembl r2 (None = below 0.05):", ld)
write_json(out, RES / "numbers_04.json")
