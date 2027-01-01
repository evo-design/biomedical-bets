"""Open Targets Platform 26.12 credible sets at 8q24.3.

1. Specificity: every credible set (any study type) that contains rs10094377 or one of its European proxies
   (r^2 >= 0.8, results/proxies_r2_0.8.tsv), with the study's type, trait and molecular-trait gene.
2. Fine-mapping at the locus: the lead variant and posterior inclusion probabilities of the credible sets of IAA-R,
   the unannotated feature X-11334, and S-1-pyrroline-5-carboxylate (P5C) whose lead lies in the window.

Inputs: DATA/naprt-imidazoleacetate/dl/opentargets_26.12/{study,credible_set,credible_set_variant}/*.parquet and
PUBLIC/raw/gencode_v44_annotation.gtf.gz (gene symbols for molecular-trait studies).
Writes results/ot_proxy_sets.tsv, results/ot_window_sets.tsv and results/numbers_ot.json.
"""
import gzip

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

from common import CHROM, DL, LEAD, PUBLIC, RESULTS, VARIANTS, WINDOW, dump

OT = DL / "opentargets_26.12"
num = {}

prox = pd.read_csv(RESULTS / "proxies_r2_0.8.tsv", sep="\t")
ids = sorted({f"{CHROM}_{r.pos}_{r.ref}_{r.alt}" for r in prox.itertuples()})
pos_lead, ea, oa = VARIANTS[LEAD]
lead_ids = {f"{CHROM}_{pos_lead}_{oa}_{ea}", f"{CHROM}_{pos_lead}_{ea}_{oa}"}
if not lead_ids & set(ids):
    raise SystemExit("lead variant missing from the proxy list")
num["n_proxy_ids"] = len(ids)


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


# credible sets on chromosome 8 (all sets that can contain a variant of the window)
cs = scan(OT / "credible_set", ["id", "studyId", "leadVariantId", "chromosome", "fineMappingMethod"],
          pc.field("chromosome") == CHROM)
cs = cs.rename(columns={"id": "studyLocusId"})
lp = cs.leadVariantId.str.split("_", expand=True)
cs["leadPos"] = pd.to_numeric(lp[1], errors="coerce")
win = cs[cs.leadPos.between(*WINDOW)]
win_ids = set(win.studyLocusId)

flt = pc.field("variantId").isin(ids) | pc.field("credibleSetId").isin(sorted(win_ids))
v = scan(OT / "credible_set_variant", ["credibleSetId", "variantId", "posteriorProbability", "reportedBeta",
                                       "reportedStandardError"], flt).rename(columns={"credibleSetId": "studyLocusId"})
print("credible-set variant rows read:", len(v))
need = sorted(set(cs[cs.studyLocusId.isin(set(v.studyLocusId))].studyId) | set(win.studyId))
st = scan(OT / "study", ["studyId", "studyType", "traitFromSource", "geneId", "projectId",
                         "publicationFirstAuthor", "nSamples"], pc.field("studyId").isin(need))

# gene symbols (GENCODE v44) for molecular-trait studies
sym = {}
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        gid = p[8].split('gene_id "')[1].split('"')[0].split(".")[0]
        sym[gid] = p[8].split('gene_name "')[1].split('"')[0]
st["gene"] = st.geneId.map(sym)

# 1. credible sets containing the lead or a proxy
pv = v[v.variantId.isin(ids)]
pv = pv.merge(cs[["studyLocusId", "studyId", "leadVariantId"]], on="studyLocusId", how="left")
pv = pv.merge(st, on="studyId", how="left")
pv["is_lead_variant"] = pv.variantId.isin(lead_ids)
agg = (pv.sort_values(["studyId", "posteriorProbability"], ascending=[True, False])
       .groupby(["studyId", "studyLocusId"], as_index=False)
       .agg(studyType=("studyType", "first"), trait=("traitFromSource", "first"), gene=("gene", "first"),
            author=("publicationFirstAuthor", "first"), project=("projectId", "first"),
            leadVariantId=("leadVariantId", "first"), n_proxies_in_set=("variantId", "nunique"),
            pip_sum_proxies=("posteriorProbability", "sum"), contains_lead=("is_lead_variant", "any")))
agg = agg.sort_values(["studyType", "trait", "studyId"]).reset_index(drop=True)
agg.to_csv(RESULTS / "ot_proxy_sets.tsv", sep="\t", index=False, float_format="%.6g")
by_type = agg.groupby("studyType").studyId.nunique()
for t, n in by_type.items():
    num[f"ot_proxy_studies_{t}"] = int(n)
gw = agg[agg.studyType == "gwas"]
num["ot_proxy_gwas_traits"] = sorted(set(gw.trait.dropna()))
num["ot_proxy_gwas_n_studies"] = int(gw.studyId.nunique())
iaar = gw[gw.trait.str.contains("imidazoleacetate", case=False, na=False)]
num["ot_proxy_gwas_iaar_studies"] = int(iaar.studyId.nunique())
mol = agg[agg.studyType != "gwas"]
num["ot_proxy_molqtl_genes"] = sorted(set(mol.gene.dropna()))
num["ot_proxy_pqtl_genes"] = sorted(set(agg[agg.studyType == "pqtl"].gene.dropna()))

# 2. window credible sets of IAA-R, X-11334 and P5C: lead variant and its posterior probability
w = win.merge(st, on="studyId", how="left")
key = w.traitFromSource.str.contains("imidazoleacetate|X-11334|pyrroline", case=False, na=False)
w = w[key & (w.studyType == "gwas")].copy()
lead_pp = v.merge(w[["studyLocusId", "leadVariantId"]], left_on=["studyLocusId", "variantId"],
                  right_on=["studyLocusId", "leadVariantId"])[["studyLocusId", "posteriorProbability"]]
w = w.merge(lead_pp.rename(columns={"posteriorProbability": "lead_pip"}), on="studyLocusId", how="left")
lead_pip_in = v[v.variantId.isin(lead_ids)][["studyLocusId", "posteriorProbability"]]
w = w.merge(lead_pip_in.rename(columns={"posteriorProbability": "pip_rs10094377"}), on="studyLocusId", how="left")
w = w[["studyId", "studyLocusId", "traitFromSource", "publicationFirstAuthor", "leadVariantId", "lead_pip",
       "pip_rs10094377", "fineMappingMethod"]].sort_values(["traitFromSource", "studyId"]).reset_index(drop=True)
w.to_csv(RESULTS / "ot_window_sets.tsv", sep="\t", index=False, float_format="%.6g")
k150n = {f"{CHROM}_{VARIANTS['rs2242090'][0]}_C_G", f"{CHROM}_{VARIANTS['rs2242090'][0]}_G_C"}
p5c = w[w.traitFromSource.str.contains("pyrroline", case=False)]
num["ot_p5c_sets"] = int(len(p5c))
num["ot_p5c_sets_lead_k150n"] = int(p5c.leadVariantId.isin(k150n).sum())
num["ot_p5c_min_lead_pip"] = float(p5c[p5c.leadVariantId.isin(k150n)].lead_pip.min())
x = w[w.traitFromSource.str.contains("X-11334", case=False)]
num["ot_x11334_sets"] = int(len(x))
num["ot_x11334_lead_is_rs10094377"] = int(x.leadVariantId.isin(lead_ids).sum())
if len(x[x.leadVariantId.isin(lead_ids)]):
    num["ot_x11334_lead_pip"] = float(x[x.leadVariantId.isin(lead_ids)].lead_pip.max())
ia = w[w.traitFromSource.str.contains("imidazoleacetate", case=False)]
num["ot_iaar_window_sets"] = int(len(ia))
num["ot_iaar_window_sets_lead_proxy"] = int(ia.leadVariantId.isin(set(ids)).sum())
dump(num, "numbers_ot.json")
print(agg[["studyType", "trait", "gene", "author", "leadVariantId", "contains_lead"]].to_string())
print(w.to_string())
