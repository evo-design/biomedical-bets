"""Step 02: Open Targets Platform 26.12 credible sets for NT5C P68L, orotidine, orotate, and NT5C protein.

1. Every credible set (any study type) that contains P68L (17_75131253_G_A), with study type, trait and gene.
2. Orotidine credible sets whose lead lies in the window: lead, its z, and whether the lead is P68L or a European
   proxy (r^2 >= 0.8, results/proxies_r2_0.8.tsv) or the set contains P68L.
3. Orotate and dihydroorotate credible sets anywhere in the genome: how many contain P68L or lead in the window.
4. NT5C3A: orotate credible sets led by rs4316067 (7_33041902) and orotidine credible sets near it.
5. NT5C protein credible sets in the window (Olink and SomaScan studies).

Inputs: DATA/nt5c-orotidine/dl/opentargets_26.12/{study,credible_set,credible_set_variant}/*.parquet and
PUBLIC/raw/gencode_v44_annotation.gtf.gz. Writes results/ot_p68l_sets.tsv, results/ot_orotidine_window.tsv,
results/ot_orotate_sets.tsv, results/ot_nt5c_protein_sets.tsv and results/numbers_ot.json.
"""
import gzip

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

from common import CHROM, DL, PUBLIC, RESULTS, VARIANTS, WINDOW, dump

OT = DL / "opentargets_26.12"
num = {}
P68L = "17_75131253_G_A"
NT5C3A = "7_33041902"
prox = pd.read_csv(RESULTS / "proxies_r2_0.8.tsv", sep="\t")
prox_ids = {f"{CHROM}_{r.pos}_{r.ref}_{r.alt}" for r in prox.itertuples()} | {
    f"{CHROM}_{r.pos}_{r.alt}_{r.ref}" for r in prox.itertuples()}
if P68L not in prox_ids:
    raise SystemExit("P68L missing from the proxy list")


def to_df(tab):
    """pandas frame from an Arrow table, decoding dictionary-encoded columns first."""
    cols = {}
    for name in tab.column_names:
        c = tab.column(name)
        if pa.types.is_dictionary(c.type):
            c = c.cast(c.type.value_type)
        cols[name] = c
    return pa.table(cols).to_pandas()


def scan(path, columns, flt):
    """Filtered read in batches (keeps memory low on large parquet datasets)."""
    sc = ds.dataset(str(path), format="parquet").scanner(columns=columns, filter=flt, batch_size=65536)
    parts = [b for b in sc.to_batches() if b.num_rows]
    if not parts:
        raise SystemExit(f"no rows matched in {path}")
    return to_df(pa.Table.from_batches(parts))


# studies: GWAS of orotidine, orotate, dihydroorotate and NT5C protein, by trait name
st_all = scan(OT / "study", ["studyId", "studyType", "traitFromSource", "geneId", "projectId",
                             "publicationFirstAuthor", "nSamples"], pc.field("studyType").isin(["gwas", "pqtl"]))
tr = st_all.traitFromSource.fillna("")
is_otd = tr.str.contains("orotidine", case=False)
# orotate is also listed as "orotic acid"; DHODH protein studies ("dihydroorotate dehydrogenase") are not metabolites
is_ota = tr.str.contains("orotate|orotic acid", case=False) & ~tr.str.contains("dehydrogenase", case=False) & ~is_otd
is_nt5c = tr.str.contains(r"NT5C\b|NT5C\.|deoxyribonucleotidase, cytosolic", case=True, regex=True) & \
    ~tr.str.contains("NT5C1|NT5C2|NT5C3", regex=True)
nt5c_gene = st_all.geneId == "ENSG00000125458"          # NT5C (pQTL studies carry the gene identifier)
sel = st_all[is_otd | is_ota | is_nt5c | nt5c_gene].copy()
sel["kind"] = "nt5c_protein"
sel.loc[is_otd[sel.index], "kind"] = "orotidine"
sel.loc[is_ota[sel.index], "kind"] = "orotate_or_dho"
print(sel.groupby("kind").studyId.nunique())

# credible sets: all sets of the selected studies, and every set on chromosome 17 or 7 (for P68L membership)
cs = scan(OT / "credible_set", ["id", "studyId", "studyType", "leadVariantId", "chromosome", "fineMappingMethod"],
          pc.field("chromosome").isin([CHROM, "7"]) | pc.field("studyId").isin(sorted(sel.studyId)))
cs = cs.rename(columns={"id": "studyLocusId"})
lp = cs.leadVariantId.str.split("_", expand=True)
cs["leadChrom"], cs["leadPos"] = lp[0], pd.to_numeric(lp[1], errors="coerce")

v = scan(OT / "credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta",
                                       "reportedStandardError", "pValueMantissa", "pValueExponent"],
         pc.field("variantId").isin(sorted(prox_ids)) |
         pc.field("credibleSetId").isin(sorted(set(cs[cs.studyId.isin(set(sel.studyId))].studyLocusId))))
v = v.rename(columns={"credibleSetId": "studyLocusId"})
v["z"] = v.reportedBeta / v.reportedStandardError

# 1. every credible set containing P68L
need = sorted(set(cs[cs.studyLocusId.isin(set(v[v.variantId == P68L].studyLocusId))].studyId))
st = scan(OT / "study", ["studyId", "studyType", "traitFromSource", "geneId", "projectId", "publicationFirstAuthor"],
          pc.field("studyId").isin(need))
sym = {}
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        sym[p[8].split('gene_id "')[1].split('"')[0].split(".")[0]] = p[8].split('gene_name "')[1].split('"')[0]
st["gene"] = st.geneId.map(sym)
a = v[v.variantId == P68L][["studyLocusId", "posteriorProbability", "z"]].merge(
    cs[["studyLocusId", "studyId", "leadVariantId", "fineMappingMethod"]], on="studyLocusId").merge(st, on="studyId")
a = a.sort_values(["studyType", "traitFromSource", "studyId"]).reset_index(drop=True)
a.to_csv(RESULTS / "ot_p68l_sets.tsv", sep="\t", index=False, float_format="%.6g")
num["ot_p68l_n_studies"] = int(a.studyId.nunique())
for t, n in a.groupby("studyType").studyId.nunique().items():
    num[f"ot_p68l_n_studies_{t}"] = int(n)
gw = a[a.studyType == "gwas"]
num["ot_p68l_gwas_traits"] = sorted(set(gw.traitFromSource))
num["ot_p68l_gwas_orotidine_studies"] = int(gw[gw.traitFromSource.str.contains("orotidine", case=False)].studyId.nunique())
num["ot_p68l_molqtl_genes"] = sorted(set(a[a.studyType != "gwas"].gene.dropna()))

# 2. orotidine credible sets with a lead in the window
cs_sel = cs.merge(sel[["studyId", "kind", "traitFromSource", "publicationFirstAuthor", "projectId", "nSamples"]],
                  on="studyId")
lead_z = v.merge(cs_sel[["studyLocusId", "leadVariantId"]], left_on=["studyLocusId", "variantId"],
                 right_on=["studyLocusId", "leadVariantId"])[["studyLocusId", "z", "posteriorProbability"]]
cs_sel = cs_sel.merge(lead_z.rename(columns={"z": "lead_z", "posteriorProbability": "lead_pip"}), on="studyLocusId",
                      how="left")
has_p68l = set(v[v.variantId == P68L].studyLocusId)
cs_sel["contains_P68L"] = cs_sel.studyLocusId.isin(has_p68l)
cs_sel["lead_is_proxy"] = cs_sel.leadVariantId.isin(prox_ids)
inwin = (cs_sel.leadChrom == CHROM) & cs_sel.leadPos.between(*WINDOW)
o = cs_sel[(cs_sel.kind == "orotidine") & inwin].copy()
o["on_haplotype"] = o.contains_P68L | o.lead_is_proxy
o = o.sort_values(["on_haplotype", "lead_z"], ascending=[False, True]).reset_index(drop=True)
o.to_csv(RESULTS / "ot_orotidine_window.tsv", sep="\t", index=False, float_format="%.6g")
oh = o[o.on_haplotype]
num["ot_orotidine_sets_window"] = int(len(o))
num["ot_orotidine_sets_haplotype"] = int(len(oh))
num["ot_orotidine_studies_haplotype"] = int(oh.studyId.nunique())
num["ot_orotidine_authors_haplotype"] = sorted(set(oh.publicationFirstAuthor.dropna()))
num["ot_orotidine_haplotype_min_z"] = float(oh.lead_z.min())
num["ot_orotidine_haplotype_max_z"] = float(oh.lead_z.max())
num["ot_orotidine_haplotype_n_lead_P68L"] = int((oh.leadVariantId == P68L).sum())
for r in oh.itertuples():
    num[f"ot_orotidine_lead_z_{r.studyId}_{r.leadVariantId}"] = float(r.lead_z)
off = o[~o.on_haplotype]
num["ot_orotidine_sets_off_haplotype"] = int(len(off))

# 3. orotate and dihydroorotate credible sets (genome-wide)
q = cs_sel[cs_sel.kind == "orotate_or_dho"].copy()
q["lead_in_window"] = (q.leadChrom == CHROM) & q.leadPos.between(75_100_000, 75_250_000)
q["lead_nt5c3a"] = q.leadVariantId.str.startswith(NT5C3A + "_")
q = q.sort_values(["traitFromSource", "studyId", "leadVariantId"]).reset_index(drop=True)
q.to_csv(RESULTS / "ot_orotate_sets.tsv", sep="\t", index=False, float_format="%.6g")
num["ot_orotate_dho_sets"] = int(len(q))
num["ot_orotate_dho_studies"] = int(q.studyId.nunique())
num["ot_orotate_dho_sets_with_P68L"] = int(q.contains_P68L.sum())
num["ot_orotate_dho_sets_lead_in_window"] = int(q.lead_in_window.sum())

# 4. NT5C3A rs4316067: orotate sets it leads; orotidine sets near it
n3 = q[q.lead_nt5c3a]
num["ot_nt5c3a_orotate_studies"] = int(n3.studyId.nunique())
num["ot_nt5c3a_orotate_abs_z_min"] = float(n3.lead_z.abs().min())
num["ot_nt5c3a_orotate_abs_z_max"] = float(n3.lead_z.abs().max())
otd7 = cs_sel[(cs_sel.kind == "orotidine") & (cs_sel.leadChrom == "7") & cs_sel.leadPos.between(32_500_000, 33_500_000)]
num["ot_nt5c3a_orotidine_sets"] = int(len(otd7))
num["ot_orotidine_studies_total"] = int(sel[sel.kind == "orotidine"].studyId.nunique())
num["ot_orotidine_studies_with_sets"] = int(cs_sel[cs_sel.kind == "orotidine"].studyId.nunique())

# 5. NT5C protein credible sets in the window
pr = cs_sel[(cs_sel.kind == "nt5c_protein") & inwin].copy()
pr = pr.sort_values(["studyId", "leadPos"]).reset_index(drop=True)
pr.to_csv(RESULTS / "ot_nt5c_protein_sets.tsv", sep="\t", index=False, float_format="%.6g")
num["ot_nt5c_protein_sets_window"] = int(len(pr))
num["ot_nt5c_protein_studies_haplotype"] = int(pr[pr.contains_P68L | pr.lead_is_proxy].studyId.nunique())
for r in pr[pr.contains_P68L | pr.lead_is_proxy].itertuples():
    num[f"ot_nt5c_protein_lead_z_{r.projectId}_{r.studyId}"] = float(r.lead_z)
ukb = pr[pr.projectId.fillna("").str.contains("UKB_PPP", case=False)]
num["ot_ukbppp_nt5c_sets"] = int(len(ukb))
for r in ukb.itertuples():
    num[f"ot_ukbppp_lead_z_{r.leadVariantId}"] = float(r.lead_z)
    num[f"ot_ukbppp_contains_P68L_{r.leadVariantId}"] = bool(r.contains_P68L)
second = f"{CHROM}_{VARIANTS['rs78952063'][1]}"
sec = o[o.leadVariantId.str.startswith(second + "_")]
num["ot_orotidine_sets_led_by_rs78952063"] = int(len(sec))
dump(num, "numbers_ot.json")
print(a[["studyType", "traitFromSource", "gene", "publicationFirstAuthor", "leadVariantId", "z"]].to_string())
print(o[["studyId", "traitFromSource", "publicationFirstAuthor", "leadVariantId", "lead_z", "on_haplotype"]].to_string())
print(pr[["studyId", "traitFromSource", "projectId", "leadVariantId", "lead_z", "contains_P68L"]].to_string())
print(n3[["studyId", "traitFromSource", "publicationFirstAuthor", "leadVariantId", "lead_z"]].to_string())
