#!/usr/bin/env python3
"""What the junctions depend on.

RAC1. The neojunction donor lies 16 nt inside exon 3b (the RAC1b exon), so every neojunction transcript first
includes exon 3b. Per sample group (TCGA tumour type, GTEx tissue) pooled ratios of junction reads:
  rac1b_index = exon 3 -> 3b / exon 5 -> 6          (exon 3b inclusion per RAC1 transcript; both junctions unique)
  nj_share    = nj / (nj + exon 5 -> 6)            (neojunction per RAC1 transcript)
  nj_per_3b   = nj / exon 3 -> 3b                  (neojunction per exon 3b-including transcript)
  d16_per_3b  = (3b+16 donor -> exon 4) / exon 3 -> 3b   (use of the same internal donor with the normal partner)
  pairing     = nj / (nj + 3b+16 donor -> exon 4)   (where the internal donor goes)
Tissues whose exon 3b inclusion matches tumours are the test of whether the neojunction merely follows RAC1b.
Bootstrap intervals resample samples (2,000 draws, seed 20261224).
The reading frames of Rac1, RAC1b, the internal-donor-to-exon-4 mRNA and the neojunction mRNA are translated from
the MANE CDS to find where each frame ends, relative to the junction and to the last exon-exon junction.

TPM1. Is the neojunction donor (chr15:63,048,986) part of a cassette exon spliced in from exon 2, or the donor of
an alternative first exon? Junction reads entering the region chr15:63,048,400-63,049,600 from upstream donors are
compared with the reads of the neojunction itself: a cassette exon needs one entry per exit."""
import gzip
import itertools

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from scipy.stats import spearmanr
from sjg import EXCLUDE_GTEX, INTER, PUBLIC, RES, meta, poisson_ci, tcga_one_per_patient, write_json

SEED = 20261224
t = pd.read_parquet(INTER / "tcga_RAC1_nj.parquet")
t = t[t.kind == "tumour"].copy()
g = pd.read_parquet(INTER / "gtex_RAC1_nj.parquet")
D16 = "6398678-6400125"
COLS = ["RAC1_nj", "host_e5e6", "RAC1_e3_e3b", D16, "6400189-6402002"]


def ratios(s):
    return dict(rac1b_index=s["RAC1_e3_e3b"] / s["host_e5e6"],
                nj_share=s["RAC1_nj"] / (s["RAC1_nj"] + s["host_e5e6"]),
                nj_per_3b=s["RAC1_nj"] / s["RAC1_e3_e3b"],
                d16_per_3b=s[D16] / s["RAC1_e3_e3b"],
                pairing=s["RAC1_nj"] / (s["RAC1_nj"] + s[D16]) if (s["RAC1_nj"] + s[D16]) else np.nan,
                e4_to_ex5int_share=s["6400189-6402002"] / s["host_e5e6"])


rows = []
for comp, d, grp in [("TCGA", t, "type"), ("GTEx", g, "tissue_detail")]:
    for name, x in d.groupby(grp):
        s = x[COLS].sum()
        rows.append(dict(comp=comp, group=name, n=len(x), nj_reads=int(s["RAC1_nj"]),
                         n_pos=int((x["RAC1_nj"] >= 2).sum()), **ratios(s)))
    s = d[COLS].sum()
    rows.append(dict(comp=comp, group="all", n=len(d), nj_reads=int(s["RAC1_nj"]),
                     n_pos=int((d["RAC1_nj"] >= 2).sum()), **ratios(s)))
grp = pd.DataFrame(rows).sort_values(["comp", "group"]).reset_index(drop=True)
grp.to_csv(RES / "rac1_by_group.tsv", sep="\t", index=False, float_format="%.6g")

# where the internal exon 3b donor goes, per GTEx tissue and in the matching tumour types. HI_INCL tissues: GTEx
# tissues with at least MIN_PARTNER reads of the donor-to-exon-4 junction and exon 3b inclusion of at least HI_INCL.
HI_INCL, MIN_PARTNER = 0.12, 100
pt = g.groupby("tissue_detail")[["RAC1_nj", D16, "RAC1_e3_e3b", "host_e5e6"]].sum()
pt["partner_reads"] = pt[D16]
pt["pairing"] = pt.RAC1_nj / (pt.RAC1_nj + pt[D16])
pt["rac1b_index"] = pt.RAC1_e3_e3b / pt.host_e5e6
pt = pt.sort_values("rac1b_index", ascending=False)
pt[["RAC1_nj", "partner_reads", "pairing", "rac1b_index"]].rename(columns={"RAC1_nj": "nj_reads"}).to_csv(
    RES / "rac1_gtex_pairing.tsv", sep="\t", float_format="%.6g")
hi = pt[(pt.partner_reads >= MIN_PARTNER) & (pt.rac1b_index >= HI_INCL)]
tt_pair = t.groupby("type")[["RAC1_nj", D16]].sum()
tt_pair = tt_pair.RAC1_nj / (tt_pair.RAC1_nj + tt_pair[D16])
skin = [x for x in pt.index if x.startswith("Skin - ")]
num_pair = dict(gtex_hi_incl_tissues=sorted(hi.index.tolist()), gtex_hi_incl_n=int(len(hi)),
                gtex_hi_incl_pairing_min=float(hi.pairing.min()), gtex_hi_incl_pairing_max=float(hi.pairing.max()),
                gtex_hi_incl_rac1b_min=float(hi.rac1b_index.min()), gtex_hi_incl_rac1b_max=float(hi.rac1b_index.max()),
                gtex_partner_reads=int(pt.partner_reads.sum()),
                gtex_partner_skin_eso_frac=float(pt.loc[skin + ["Esophagus - Mucosa"], "partner_reads"].sum()
                                                 / pt.partner_reads.sum()),
                gtex_pairing_stomach=float(pt.loc["Stomach", "pairing"]),
                gtex_pairing_colon_transverse=float(pt.loc["Colon - Transverse", "pairing"]),
                tcga_pairing_STAD=float(tt_pair["STAD"]), tcga_pairing_COAD=float(tt_pair["COAD"]))

# tissues with tumour-like exon 3b inclusion: GTEx tissues (>= 100 samples) whose rac1b_index is at least the
# median over tumour types (types with >= 100 tumours)
ty = grp[(grp.comp == "TCGA") & (grp.group != "all") & (grp.n >= 100)]
med_type = float(ty.rac1b_index.median())
hi = grp[(grp.comp == "GTEx") & (grp.group != "all") & (grp.n >= 100) & (grp.rac1b_index >= med_type)]
gh = g[g.tissue_detail.isin(hi.group)]


def boot_ratio(a, b, num, den, n=2000):
    rng = np.random.default_rng(SEED)
    A, B = a[[num, den]].values, b[[num, den]].values
    out = []
    for _ in range(n):
        x = A[rng.integers(0, len(A), len(A))].sum(0)
        y = B[rng.integers(0, len(B), len(B))].sum(0)
        out.append((y[0] / y[1]) / (x[0] / x[1]))
    return [float(v) for v in np.percentile(out, [2.5, 97.5])]


def pooled(d, num, den):
    return float(d[num].sum() / d[den].sum())


num = {}
num["rac1b_median_tumour_type"] = med_type
num["hi3b_tissues"] = sorted(hi.group.tolist())
num["hi3b_n_samples"] = int(len(gh))
num["hi3b_rac1b_index"] = pooled(gh, "RAC1_e3_e3b", "host_e5e6")
num["tumour_rac1b_index"] = pooled(t, "RAC1_e3_e3b", "host_e5e6")
num["tumour_nj_per_3b"] = pooled(t, "RAC1_nj", "RAC1_e3_e3b")
num["gtex_nj_per_3b"] = pooled(g, "RAC1_nj", "RAC1_e3_e3b")
num["hi3b_nj_per_3b"] = pooled(gh, "RAC1_nj", "RAC1_e3_e3b")
num["gtex_over_tumour_nj_per_3b"] = num["gtex_nj_per_3b"] / num["tumour_nj_per_3b"]
num["gtex_over_tumour_nj_per_3b_ci"] = boot_ratio(t, g, "RAC1_nj", "RAC1_e3_e3b")
num["hi3b_over_tumour_nj_per_3b"] = num["hi3b_nj_per_3b"] / num["tumour_nj_per_3b"]
num["hi3b_over_tumour_nj_per_3b_ci"] = boot_ratio(t, gh, "RAC1_nj", "RAC1_e3_e3b")
num["hi3b_over_tumour_rac1b_index"] = num["hi3b_rac1b_index"] / num["tumour_rac1b_index"]
num["tumour_d16_per_3b"] = pooled(t, D16, "RAC1_e3_e3b")
num["gtex_d16_per_3b"] = pooled(g, D16, "RAC1_e3_e3b")
num["tumour_pairing"] = float(t["RAC1_nj"].sum() / (t["RAC1_nj"].sum() + t[D16].sum()))
num["gtex_pairing"] = float(g["RAC1_nj"].sum() / (g["RAC1_nj"].sum() + g[D16].sum()))
num["tumour_e4_ex5int"] = pooled(t, "6400189-6402002", "host_e5e6")
num["gtex_e4_ex5int"] = pooled(g, "6400189-6402002", "host_e5e6")
# within tumours: does the neojunction track exon 3b inclusion? (tumours with >= 200 exon 5 -> 6 reads)
dd = t[t.host_e5e6 >= 200]
rho, p = spearmanr(dd["RAC1_nj"] / (dd["RAC1_nj"] + dd.host_e5e6), dd.RAC1_e3_e3b / dd.host_e5e6)
num.update(spearman_nj_vs_3b_rho=float(rho), spearman_nj_vs_3b_p=float(p), spearman_n=int(len(dd)))
# brain and blood tumours, which barely include exon 3b
low = t[t.type.isin(["GBM", "LGG", "LAML", "DLBC"])]
num["low3b_types_n"] = int(len(low))
num["low3b_types_pos"] = int((low.RAC1_nj >= 2).sum())
num["low3b_types_rac1b_index"] = pooled(low, "RAC1_e3_e3b", "host_e5e6")

# ---------------------------------------------------------------- TPM1: cassette exon or alternative first exon?
tm = tcga_one_per_patient(meta("tcgav2"))
tm = tm[tm.kind == "tumour"]
gm = meta("gtexv2")
gm = gm[~gm.tissue_detail.isin(EXCLUDE_GTEX)]
LO, HI = 63048400, 63049600
for comp, m in [("tcgav2", tm), ("gtexv2", gm)]:
    lg = pd.read_parquet(INTER / f"long_TPM1_{comp}.parquet")
    lg = lg[lg.rail_id.isin(m.rail_id)]
    entry = lg[(lg.end + 1 >= LO) & (lg.end + 1 <= HI) & (lg.start < LO)]
    exits = lg[(lg.start - 1 >= LO) & (lg.start - 1 <= HI) & (lg.end + 1 > HI)]
    nj = lg[(lg.start == 63048987) & (lg.end == 63056984)]
    key = "tcga" if comp == "tcgav2" else "gtex"
    num[f"tpm1_{key}_entry_reads"] = int(entry["count"].sum())
    num[f"tpm1_{key}_exit_reads"] = int(exits["count"].sum())
    num[f"tpm1_{key}_nj_reads"] = int(nj["count"].sum())
    num[f"tpm1_{key}_max_cassette_fraction"] = min(1.0, entry["count"].sum() / nj["count"].sum())
    # per tumour: among neojunction-positive samples (>= 2 reads), how many have no entry read at all
    pos = nj[nj["count"] >= 2].set_index("rail_id")["count"]
    ent = entry.groupby("rail_id")["count"].sum().reindex(pos.index).fillna(0)
    num[f"tpm1_{key}_nj_pos"] = int(len(pos))
    num[f"tpm1_{key}_nj_pos_without_entry"] = int((ent == 0).sum())
write_json(RES / "numbers_structure.json", num)
for k, v in num.items():
    print(k, v)

# ---------------------------------------------------------------- organ-matched tumour versus normal tissue
PAIRS = [("COAD", "Colon - Transverse"), ("READ", "Colon - Transverse"), ("STAD", "Stomach"),
         ("ESCA", "Esophagus - Mucosa"), ("LUAD", "Lung"), ("LUSC", "Lung"), ("BRCA", "Breast - Mammary Tissue"),
         ("OV", "Ovary"), ("UCEC", "Uterus"), ("PRAD", "Prostate"), ("THCA", "Thyroid"), ("PAAD", "Pancreas"),
         ("LIHC", "Liver"), ("KIRC", "Kidney - Cortex"), ("GBM", "Brain - Cortex")]


def boot_pooled_ratio(a, b, num_c, den_c, add_num=False, n=2000):
    """ratio (b over a) of pooled num / (num + den) if add_num else num / den; bootstrap over samples."""
    rng = np.random.default_rng(SEED)
    A, B = a[[num_c, den_c]].values.astype(float), b[[num_c, den_c]].values.astype(float)

    def f(v):
        return v[0] / (v[0] + v[1]) if add_num else v[0] / v[1]
    out = []
    for _ in range(n):
        num_, den_ = f(B[rng.integers(0, len(B), len(B))].sum(0)), f(A[rng.integers(0, len(A), len(A))].sum(0))
        out.append(num_ / den_ if den_ > 0 else np.inf)   # a resample with no normal reads has no finite ratio
    with np.errstate(invalid="ignore"):
        q = np.percentile(out, [2.5, 97.5])
    q = np.where(np.isnan(q), np.inf, q)   # interpolating between infinite resamples gives nan: the bound is infinite
    return (f(B.sum(0)) / f(A.sum(0)) if f(A.sum(0)) > 0 else np.inf), q


org = []
for ty, ti in PAIRS:
    a = g[g.tissue_detail == ti]
    b = t[t.type == ty]
    r3, ci3 = boot_pooled_ratio(a, b, "RAC1_e3_e3b", "host_e5e6")
    rn, cin = boot_pooled_ratio(a, b, "RAC1_nj", "host_e5e6", add_num=True)
    # with few or no normal reads the bootstrap is degenerate; use the exact Poisson bound when it is lower
    jt_, ht_, jn_, hn_ = b.RAC1_nj.sum(), b.host_e5e6.sum(), a.RAC1_nj.sum(), a.host_e5e6.sum()
    plo = (poisson_ci(int(jt_))[0] / (jt_ + ht_)) / (poisson_ci(int(jn_))[1] / (jn_ + hn_))
    cin = [min(cin[0], plo), cin[1] if jn_ > 0 else np.inf]
    org.append(dict(tumour=ty, normal=ti, n_tumour=len(b), n_normal=len(a),
                    rac1b_tumour=pooled(b, "RAC1_e3_e3b", "host_e5e6"), rac1b_normal=pooled(a, "RAC1_e3_e3b",
                                                                                             "host_e5e6"),
                    rac1b_ratio=r3, rac1b_lo=ci3[0], rac1b_hi=ci3[1],
                    nj_tumour=float(b.RAC1_nj.sum() / (b.RAC1_nj.sum() + b.host_e5e6.sum())),
                    nj_normal=float(a.RAC1_nj.sum() / (a.RAC1_nj.sum() + a.host_e5e6.sum())),
                    nj_reads_tumour=int(b.RAC1_nj.sum()), nj_reads_normal=int(a.RAC1_nj.sum()),
                    nj_ratio=rn, nj_lo=cin[0], nj_hi=cin[1]))
org = pd.DataFrame(org)
org.to_csv(RES / "rac1_organ_matched.tsv", sep="\t", index=False, float_format="%.6g")
carc = org[~org.tumour.isin(["GBM"])]
num2 = dict(organ_pairs=int(len(carc)),
            organ_nj_ratio_gt1_ci=int((carc.nj_lo > 1).sum()),
            organ_rac1b_ratio_median=float(carc.rac1b_ratio.median()),
            # a pair whose normal tissue has no neojunction reads has no finite ratio, so the median is taken over
            # the pairs with normal reads
            organ_nj_nonzero_normal=int((carc.nj_reads_normal > 0).sum()),
            organ_nj_ratio_median_nonzero_normal=float(carc[carc.nj_reads_normal > 0].nj_ratio.median()),
            organ_nj_ratio_min_nonzero_normal=float(carc[carc.nj_reads_normal > 0].nj_ratio.min()),
            organ_nj_ratio_max_nonzero_normal=float(carc[carc.nj_reads_normal > 0].nj_ratio.max()),
            organ_nj_zero_normal=int((carc.nj_reads_normal == 0).sum()),
            organ_nj_lo_min=float(carc.nj_lo.min()),
            organ_rac1b_ratio_min=float(carc.rac1b_ratio.min()), organ_rac1b_ratio_max=float(carc.rac1b_ratio.max()))
num.update(num2)
num.update(num_pair)

# reading frame of the neojunction mRNA (GENCODE v44 MANE exons 3, 4, 5 and the RAC1b exon 3b; + strand)
E3B, E4, E5 = (6398662, 6398718), (6400126, 6400188), (6401868, 6402027)
ND, NA = 6398677, 6402003                       # last base before the neojunction intron, first base after it
kept_3b = ND - E3B[0] + 1                        # exon 3b bases kept before the neojunction donor
lost_e5 = NA - E5[0]                             # exon 5 bases skipped before the neojunction acceptor
len_e3b, len_e4 = E3B[1] - E3B[0] + 1, E4[1] - E4[0] + 1
num.update(rac1_exon3b_len=len_e3b, rac1_exon4_len=len_e4, nj_donor_offset_in_3b=kept_3b,
           nj_acceptor_pos_in_e5=lost_e5 + 1,
           nj_net_vs_rac1=kept_3b - len_e4 - lost_e5, nj_net_vs_rac1b=kept_3b - len_e3b - len_e4 - lost_e5,
           nj_frame_vs_rac1=(kept_3b - len_e4 - lost_e5) % 3, nj_frame_vs_rac1b=(kept_3b - len_e3b - len_e4 - lost_e5) % 3)

# translation of the four RAC1 mRNAs that use exon 3b or its internal donor (MANE CDS from GENCODE v44, hg38):
# where each reading frame ends relative to the junction and to the last exon-exon junction (the 50-nt NMD rule)
cds = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for ln in f:
        if not ln.startswith("chr7\t"):
            continue
        p = ln.split("\t")
        if p[2] == "CDS" and 'gene_name "RAC1";' in p[8] and "MANE_Select" in p[8]:
            cds.append((int(p[3]), int(p[4])))
cds = sorted(cds)
cds[-1] = (cds[-1][0], cds[-1][1] + 3)                       # GENCODE CDS excludes the stop codon
assert len(cds) == 6 and cds[3] == E4 and cds[4] == E5, cds
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
CODE = dict(zip(("".join(c) for c in itertools.product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
ISO = {"rac1": cds, "rac1b": cds[:3] + [E3B] + cds[3:], "partner": cds[:3] + [(E3B[0], ND)] + cds[3:],
       "nj": cds[:3] + [(E3B[0], ND), (NA, E5[1])] + cds[5:]}
for name, segs in ISO.items():
    seq = "".join(fa["chr7"][a - 1:b] for a, b in segs)
    prot = "".join(CODE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))
    stop_end = 3 * (prot.index("*") + 1)                      # last nt of the first stop codon
    ends = list(itertools.accumulate(b - a + 1 for a, b in segs))
    num[f"{name}_cds_len"] = len(seq)
    num[f"{name}_stop_end_nt"] = stop_end
    num[f"{name}_stop_to_last_ej_nt"] = ends[-2] - stop_end   # negative: stop codon lies in the last exon
    if name in ("partner", "nj"):
        junction = ends[3]                                     # last nt before the internal exon 3b donor
        num[f"{name}_codons_after_junction_before_stop"] = (stop_end - 3 - junction) // 3
        num[f"{name}_stop_exon"] = ["e1", "e2", "e3", "e3b", "e4" if name == "partner" else "e5", "e5", "e6"][
            next(i for i, e in enumerate(ends) if e >= stop_end)]
assert num["rac1_stop_end_nt"] == num["rac1_cds_len"] and num["rac1b_stop_end_nt"] == num["rac1b_cds_len"]

# technical spread: TCGA RNA-seq plate and sequencing centre from the aliquot barcode
tt = t[~t.type.isin(["GBM", "LGG", "LAML", "DLBC"])].copy()
tt["plate"] = tt.barcode.str.split("-").str[5]
tt["centre"] = tt.barcode.str.split("-").str[6]
pl = tt.groupby("plate").agg(n=("RAC1_nj", "size"), pos=("RAC1_nj", lambda v: int((v >= 2).sum())))
ce = tt.groupby("centre").agg(n=("RAC1_nj", "size"), pos=("RAC1_nj", lambda v: int((v >= 2).sum())),
                              nj=("RAC1_nj", "sum"), host=("host_e5e6", "sum"))
num.update(tcga_plates=int(len(pl)), tcga_plates_with_pos=int((pl.pos > 0).sum()),
           tcga_plates_ge10=int((pl.n >= 10).sum()), tcga_plates_ge10_with_pos=int(((pl.n >= 10) & (pl.pos > 0)).sum()),
           tcga_centres={c: dict(n=int(r.n), pos=int(r.pos), pooled=float(r.nj / (r.nj + r.host)))
                         for c, r in ce.iterrows()})
write_json(RES / "numbers_structure.json", num)
print(org.round(5).to_string())
for k, v in num2.items():
    print(k, v)
