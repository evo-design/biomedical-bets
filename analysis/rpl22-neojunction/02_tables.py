#!/usr/bin/env python3
"""Per-sample RPL22 junction counts joined to sample metadata, for GTEx v8, TCGA and SRA (Snaptron compilations).

Writes DATA/rpl22-neojunction/intermediate/{gtex,tcga,sra}_per_sample.parquet. Every sample in each compilation's
sample table is kept (samples without reads at the locus get zeros).

SRA runs are labelled with two fixed keyword rules applied to the run's metadata text:
  - classes (ordered): cancer_or_line > stem_or_derived > engineered > PPN (putative primary normal), from study title,
    sample title, sample attributes, sample description and experiment title (study abstracts not used). These are the
    classes of the SRA test (04_sra.py).
  - LCL and skin sets for the independent lymphoblastoid-cell-line test (lymphoblastoid / LCL / EBV-transformed /
    GM, HG or NA sample ids / GEUVADIS / 1000 Genomes; skin / epidermis / dermis / keratinocyte), with exclusion terms.
Mate length = the SRA-reported average length of the first read listed for each spot, rounded down."""
import polars as pl

from rpl import INTER, SNAP, per_sample

INTER.mkdir(parents=True, exist_ok=True)


def zeros(df):
    cols = ["donor_all", "c", "canon", "accNJ_all", "accCAN_all", "D_canon", "D_donor", "D_proj", "D_accC"]
    return df.with_columns([pl.col(c).fill_null(0) for c in cols])


def read_samples(comp, cols):
    d = pl.read_csv(SNAP / f"{comp}_samples.tsv", separator="\t", infer_schema_length=0, quote_char=None, columns=cols)
    d = d.with_columns(pl.col("rail_id").cast(pl.Int64))
    if d["rail_id"].n_unique() != d.height:
        raise SystemExit(f"{comp}: duplicate rail_ids in sample table")
    return d


# ---------------- GTEx ----------------
gm = read_samples("gtexv2", ["rail_id", "SAMPID", "SUBJID", "SMTSD", "SMCENTER", "SMNABTCHT",
                             "star.average_input_read_length"])
gm = gm.rename({"star.average_input_read_length": "read_length"}).with_columns(pl.col("read_length").cast(pl.Float64))
gc = per_sample("gtexv2")
miss = gc.join(gm, on="rail_id", how="anti").height
if miss:
    raise SystemExit(f"gtexv2: {miss} samples with junction reads lack metadata")
g = zeros(gm.join(gc, on="rail_id", how="left", coalesce=True)).sort("rail_id")
g.write_parquet(INTER / "gtex_per_sample.parquet")
print("GTEx samples", g.height, "with any reads at the locus", gc.height, flush=True)

# ---------------- TCGA ----------------
tm = read_samples("tcgav2", ["rail_id", "gdc_cases.project.project_id", "gdc_cases.case_id",
                             "gdc_cases.samples.sample_type", "junction_coverage", "star.average_input_read_length"])
tm = tm.rename({"gdc_cases.project.project_id": "project", "gdc_cases.case_id": "case_id",
                "gdc_cases.samples.sample_type": "sample_type", "star.average_input_read_length": "read_length"})
tm = tm.with_columns(pl.col("project").str.replace("^TCGA-", ""), pl.col("junction_coverage").cast(pl.Float64),
                     pl.col("read_length").cast(pl.Float64))
kind = (pl.when(pl.col("sample_type") == "Solid Tissue Normal").then(pl.lit("adjacent_normal"))
          .when(pl.col("sample_type").is_in(["Primary Tumor", "Primary solid Tumor",
                                             "Primary Blood Derived Cancer - Peripheral Blood"]))
          .then(pl.lit("primary_tumour")).otherwise(pl.lit("other")))
tm = tm.with_columns(kind.alias("kind"))
tc = per_sample("tcgav2")
miss = tc.join(tm, on="rail_id", how="anti").height
if miss:
    raise SystemExit(f"tcgav2: {miss} samples with junction reads lack metadata")
t = zeros(tm.join(tc, on="rail_id", how="left", coalesce=True))
# one primary tumour per case: the sample with the highest junction coverage (rail_id breaks ties)
rep = (t.filter(pl.col("kind") == "primary_tumour")
        .sort(["case_id", "junction_coverage", "rail_id"], descending=[False, True, False])
        .unique("case_id", keep="first", maintain_order=True).select("rail_id"))
t = t.with_columns(pl.col("rail_id").is_in(rep["rail_id"]).alias("case_rep")).sort("rail_id")
t.write_parquet(INTER / "tcga_per_sample.parquet")
print("TCGA samples", t.height, "primary tumour cases", rep.height, flush=True)

# ---------------- SRA ----------------
CANCER = (r"cancer|carcinoma|tumou?r|adenocarcinoma|melanoma|lymphoma|leuka?emia|glioma|glioblastoma|sarcoma|neuroblastoma|"
          r"myeloma|blastoma|metasta|malignan|neoplas|oncogen|hela|mcf-?7|mda-?mb|a549|hepg2|k562|jurkat|hct-?116|sw480|sw620|"
          r"ht-?29|lncap|vcap|22rv1|pc-?3|du-?145|u-?2 ?os|u-?87|u-?251|saos|panc-?1|caco-?2|ovcar|skov|t47d|h1299|h460|calu|"
          r"kelly|sk-n-|imr-?32|thp-?1|hl-?60|molm|mv4|kasumi|raji|daudi|ramos|karpas|ccle|cell line|cell-line|immortali[sz]ed|"
          r"transformed|hek-?293|293t|\bhek\b|htert")
STEM = (r"embryonic stem|\bhesc|\besc\b|\besc-|ipsc|ips cell|ips-derived|induced pluripotent|pluripotent|embryo|blastocyst|"
        r"morula|zygote|organoid|xenograft|\bpdx\b|differentiated from|derived from (?:h?es|h?ips|pluripotent|stem)|"
        r"neural progenitor|neurosphere|embryoid")
ENGINEERED = (r"knock-?down|knock-?out|sh-?rna|si-?rna|crispr|cas9|over-?express|lentivir|retrovir|transduc|transfect|"
              r"doxycycline|dox-inducible|tet-on")
LCL = (r"(?i)lymphoblast|\bLCLs?\b|EBV[- ]?transformed|EBV[- ]?immortali|Epstein[- ]Barr virus[- ]transformed|"
       r"B[- ]?lymphoblast|\bGM\d{5}\b|\bHG\d{5}\b|\bNA\d{5}\b|geuvadis|1000 genomes")
SKIN = r"(?i)\bskin\b|epiderm|dermis|keratinocyte|\bdermal\b"
EXC_LCL = r"(?i)leuk|lymphoblastic|lymphoma|cancer|tumou?r|carcinoma|melanoma|knock ?down|knock ?out|crispr|shrna|sirna|" \
          r"overexpress|single[- ]cell|scrna"
EXC_SKIN = EXC_LCL + r"|cell line|stem|ipsc|organoid|xenograft|transduc|transfect|HaCaT|immortali"

cols = ["rail_id", "external_id", "study", "study_title", "study_abstract", "sample_title", "sample_attributes",
        "sample_description", "experiment_title", "sample_name", "library_name", "library_layout", "spot_length",
        "read_info"]
# streamed (lazy) so that only the derived columns are held in memory
sm = pl.scan_csv(SNAP / "srav3h_samples.tsv", separator="\t", infer_schema_length=0, quote_char=None).select(cols)
sm = sm.with_columns(pl.col("rail_id").cast(pl.Int64))
f = lambda c: pl.col(c).fill_null("")
cls_txt = pl.concat_str([f(c) for c in ["study_title", "sample_title", "sample_attributes", "sample_description",
                                        "experiment_title"]], separator=" | ")
hit_txt = pl.concat_str([f(c) for c in ["study_title", "study_abstract", "experiment_title", "sample_description",
                                        "sample_attributes", "sample_title", "sample_name", "library_name"]],
                        separator=" | ")
exc_txt = pl.concat_str([f(c) for c in ["study_title", "sample_title", "sample_attributes"]], separator=" | ")
sm = sm.with_columns(
    pl.when(cls_txt.str.contains("(?i)" + CANCER)).then(pl.lit("cancer_or_line"))
      .when(cls_txt.str.contains("(?i)" + STEM)).then(pl.lit("stem_or_derived"))
      .when(cls_txt.str.contains("(?i)" + ENGINEERED)).then(pl.lit("engineered"))
      .otherwise(pl.lit("PPN")).alias("cls"),
    hit_txt.str.contains(LCL).alias("lcl_hit"),
    hit_txt.str.contains(SKIN).alias("skin_hit"),
    exc_txt.str.contains(EXC_LCL).alias("exc_lcl"),
    exc_txt.str.contains(EXC_SKIN).alias("exc_skin"),
    pl.col("spot_length").cast(pl.Int64, strict=False).alias("spot_length"),
    pl.col("library_layout").str.to_lowercase().alias("library_layout"),
)
# mate length: the average length of the first read listed for each spot by SRA (read_info "index:N,...,average:L"),
# rounded down; spot_length is missing for most runs
sm = sm.with_columns(pl.col("read_info").str.extract(r"^index:\d+,[^|]*?average:([0-9.]+)", 1).cast(pl.Float64)
                       .floor().cast(pl.Int64).alias("mate_len"))
sm = sm.with_columns(
    (pl.col("lcl_hit") & ~pl.col("exc_lcl")).alias("lcl_set"),
    (pl.col("skin_hit") & ~pl.col("lcl_hit") & ~pl.col("exc_skin")).alias("skin_set"),
)
keep = ["rail_id", "external_id", "study", "cls", "lcl_set", "skin_set", "library_layout", "spot_length", "mate_len"]
sm = sm.select(keep).collect(streaming=True)
if sm["rail_id"].n_unique() != sm.height:
    raise SystemExit("srav3h: duplicate rail_ids in sample table")
sc = per_sample("srav3h")
miss = sc.join(sm, on="rail_id", how="anti").height
if miss:
    raise SystemExit(f"srav3h: {miss} runs with junction reads lack metadata")
s = zeros(sm.join(sc, on="rail_id", how="left", coalesce=True)).sort("rail_id")
s.write_parquet(INTER / "sra_per_sample.parquet")
print("SRA runs", s.height, "with any reads at the locus", sc.height, flush=True)
print(s.group_by("cls").len().sort("cls"), flush=True)
