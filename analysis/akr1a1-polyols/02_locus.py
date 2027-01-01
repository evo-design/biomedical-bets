#!/usr/bin/env python3
"""The 1p34 erythritol and ribitol locus: LD with rs2229540, haplotype composition, and conditional association.

Inputs (DATA/akr1a1-polyols/dl/): 1000 Genomes 30x genotypes for chr1:44.5-47.0 Mb and the pedigree file; CLSA
erythritol (GCST90199667) and ribitol (GCST90199642) harmonised summary statistics for the same window.
PUBLIC/raw/gencode_v44_annotation.gtf.gz and PUBLIC/hg38/hg38.fa for gene positions and codon changes.

1. LD: r and r^2 between rs2229540 and every biallelic variant (minor allele frequency >= 0.5%) in European founders
   (CEU, TSI, FIN, GBR, IBS; samples whose parents are not in the panel), from phased genotypes.
2. Haplotype: variants with r^2 >= 0.9 to rs2229540, each placed on GENCODE v44 genes; variants in a coding exon are
   translated on every protein-coding transcript to call missense or synonymous.
3. Association: CLSA z (beta / se) aligned to the 1000 Genomes alternate allele; the lead of each trait; and an
   approximate conditional z on rs2229540, z_j|k = (z_j - r_jk z_k) / sqrt(1 - r_jk^2), using the 1000 Genomes LD.

Writes results/ld_rs2229540.tsv, results/region_assoc.tsv, results/region_plot.tsv, results/haplotype_variants.tsv, results/genes_region.tsv,
results/numbers_locus.json.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "akr1a1-polyols" / "dl"
KEY = 45566639                     # rs2229540 (AKR1A1 c.155A>G, p.Asn52Ser), GRCh38
WIN = (44500000, 47000000)
TRAITS = {"erythritol": "GCST90199667", "ribitol": "GCST90199642"}
MAF_MIN, R2_HAP = 0.005, 0.9
EUR = {"CEU", "TSI", "FIN", "GBR", "IBS"}


def load_genotypes():
    ped = pd.read_csv(DL / "kg30x" / "20130606_g1k_3202_samples_ped_population.txt", sep=r"\s+", dtype=str)
    eur = set(ped.loc[ped.Population.isin(EUR) & (ped.FatherID == "0") & (ped.MotherID == "0"), "SampleID"])
    rows, dos = [], []
    with gzip.open(DL / "kg30x" / "kg_chr1_44.5_47.0.vcf.gz", "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                keep = np.array([s in eur for s in samples])
                continue
            p = line.rstrip("\n").split("\t", 9)
            ref, alt = p[3], p[4]
            if "," in alt or alt.startswith("<") or max(len(ref), len(alt)) > 50:
                continue
            b = np.frombuffer(p[9].encode(), dtype=np.uint8)      # "0|1\t1|0\t..." (phased, GT only)
            if len(b) != 4 * len(keep) - 1:
                raise RuntimeError(f"unexpected genotype field at {p[1]}")
            d = ((b[0::4] - 48) + (b[2::4] - 48))[keep].astype(float)
            af = d.mean() / 2
            if min(af, 1 - af) < MAF_MIN:
                continue
            rows.append((int(p[1]), ref, alt, af, "SNV" if len(ref) == len(alt) == 1 else "indel"))
            dos.append(d)
    var = pd.DataFrame(rows, columns=["pos", "ref", "alt", "af_alt_eur", "type"])
    return var, np.vstack(dos), int(keep.sum())


def load_sumstats(acc):
    d = pd.read_csv(DL / "sumstats_region" / f"{acc}.tsv", sep="\t", dtype=str)
    d = d.drop_duplicates()
    for c in ("base_pair_location", "beta", "standard_error", "p_value", "effect_allele_frequency"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["beta", "standard_error"])
    d = d.rename(columns={"base_pair_location": "pos"})
    d["z"] = d.beta / d.standard_error
    return d[["pos", "rsid", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error",
              "z", "p_value"]]


def gencode_region():
    genes, cds, exons = [], [], []
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for line in f:
            if not line.startswith("chr1\t"):
                continue
            p = line.split("\t", 8)
            s, e = int(p[3]), int(p[4])
            if e < WIN[0] or s > WIN[1] or p[2] not in ("gene", "CDS", "exon"):
                continue
            a = p[8]
            att = {k: v.strip('"') for k, v in (x.strip().split(" ", 1) for x in a.strip().rstrip(";").split(";")
                                                  if x.strip() and " " in x.strip())}
            if p[2] == "gene":
                genes.append((att["gene_name"], att["gene_type"], s, e, p[6]))
            elif att.get("transcript_type") == "protein_coding":
                rec = (att["gene_name"], att["transcript_id"], s, e, p[6], "Ensembl_canonical" in a,
                       int(att.get("exon_number", 0)))
                (cds if p[2] == "CDS" else exons).append(rec)
    cols = ["gene", "transcript", "start", "end", "strand", "canonical", "exon_number"]
    return (pd.DataFrame(genes, columns=["gene", "gene_type", "start", "end", "strand"]),
            pd.DataFrame(cds, columns=cols), pd.DataFrame(exons, columns=cols))


COMP = str.maketrans("ACGT", "TGCA")
CODE = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def translate_snv(pos, ref, alt, tx_cds, fa):
    """Codon change of an SNV inside the CDS of one transcript (tx_cds: its CDS rows)."""
    strand = tx_cds.strand.iloc[0]
    coords = []
    for s, e in sorted(zip(tx_cds.start, tx_cds.end)):
        coords.extend(range(s, e + 1))
    if strand == "-":
        coords = coords[::-1]
    i = coords.index(pos)
    c0 = i - i % 3
    cpos = coords[c0:c0 + 3]
    seq = "".join(fa["chr1"][q - 1].seq.upper() for q in cpos)
    if strand == "-":
        seq = seq.translate(COMP)
    if fa["chr1"][pos - 1].seq.upper() != ref:
        raise RuntimeError(f"reference mismatch at {pos}")
    a_alt = alt if strand == "+" else alt.translate(COMP)
    alt_seq = seq[: i % 3] + a_alt + seq[i % 3 + 1:]
    aa_ref, aa_alt = CODE[seq], CODE[alt_seq]
    return f"{aa_ref}{c0 // 3 + 1}{aa_alt}", ("synonymous" if aa_ref == aa_alt else "missense"), seq, alt_seq


def main():
    var, G, n_eur = load_genotypes()
    k = var.index[(var.pos == KEY) & (var.ref == "A") & (var.alt == "G")]
    if len(k) != 1:
        raise RuntimeError("rs2229540 A>G not found once in the 1000 Genomes slice")
    k = k[0]
    gk = G[k] - G[k].mean()
    Gc = G - G.mean(1, keepdims=True)
    r = (Gc @ gk) / np.sqrt((Gc ** 2).sum(1) * (gk ** 2).sum())
    var["r"] = r
    var["r2"] = r ** 2
    var.sort_values(["pos", "ref", "alt"]).to_csv(RES / "ld_rs2229540.tsv", sep="\t", index=False, float_format="%.6g")

    # ---------------------------------------------------------------- association, aligned to the 1000G alt allele
    out = {"n_eur_founders": n_eur, "n_variants_ld": int(len(var)), "af_G_eur": float(var.loc[k, "af_alt_eur"])}
    merged, plot = None, []
    for trait, acc in TRAITS.items():
        s = load_sumstats(acc)
        # every CLSA variant in the window for the regional plot, with r^2 where the variant is in 1000 Genomes
        pl = s.merge(var[["pos", "ref", "alt", "r2"]], on="pos", how="left")
        ok = ((pl.effect_allele == pl.alt) & (pl.other_allele == pl.ref)) | ((pl.effect_allele == pl.ref) & (pl.other_allele == pl.alt))
        pl.loc[~ok, "r2"] = np.nan
        pl = pl.sort_values("r2", na_position="first").drop_duplicates(["pos", "effect_allele", "other_allele"], keep="last")
        plot.append(pl.assign(trait=trait)[["trait", "pos", "rsid", "effect_allele", "other_allele", "z", "p_value", "r2"]])
        out[f"{trait}_n_variants_window"] = int(len(s))
        lead = s.loc[s.z.abs().idxmax()]
        key = s[(s.pos == KEY) & (s.effect_allele == "G") & (s.other_allele == "A")]
        if len(key) != 1:
            raise RuntimeError(f"rs2229540 G/A not found once in {trait}")
        key = key.iloc[0]
        s_sorted = s.reindex(s.z.abs().sort_values(ascending=False).index).reset_index(drop=True)
        rank = int(s_sorted.index[(s_sorted.pos == KEY) & (s_sorted.effect_allele == "G")][0]) + 1
        out[trait] = {
            "acc": acc,
            "lead_rsid": lead.rsid, "lead_pos": int(lead.pos), "lead_effect_allele": lead.effect_allele,
            "lead_z": round(float(lead.z), 3), "lead_beta": float(lead.beta), "lead_se": float(lead.standard_error),
            "lead_p": float(lead.p_value),
            "rs2229540_beta": float(key.beta), "rs2229540_se": float(key.standard_error),
            "rs2229540_z": round(float(key.z), 3), "rs2229540_p": float(key.p_value),
            "rs2229540_eaf_G": float(key.effect_allele_frequency), "rs2229540_rank_abs_z": rank,
            "n_gws": int((s.p_value < 5e-8).sum()),
        }
        # align to 1000G
        m = s.merge(var[["pos", "ref", "alt", "r", "r2", "af_alt_eur", "type"]], on="pos")
        same = (m.effect_allele == m.alt) & (m.other_allele == m.ref)
        flip = (m.effect_allele == m.ref) & (m.other_allele == m.alt)
        m = m[same | flip].copy()
        m["z_alt"] = np.where(m.effect_allele == m.alt, m.z, -m.z)
        zk = float(key.z)              # the effect allele of rs2229540 (G) is the 1000 Genomes alternate allele
        sel = m.r2 < 0.98
        m["z_cond"] = np.nan
        m.loc[sel, "z_cond"] = (m.loc[sel, "z_alt"] - m.loc[sel, "r"] * zk) / np.sqrt(1 - m.loc[sel, "r2"])
        out[trait]["n_matched_1000G"] = int(len(m))
        out[trait]["lead_r2_with_rs2229540"] = float(m.loc[(m.pos == lead.pos), "r2"].iloc[0]) \
            if (m.pos == lead.pos).any() else None
        outside = m[m.r2 < 0.8]
        top = outside.loc[outside.z_cond.abs().idxmax()]
        out[trait]["cond_max_abs_z_r2lt0.8"] = round(float(abs(top.z_cond)), 3)
        out[trait]["cond_max_pos"] = int(top.pos)
        out[trait]["cond_max_rsid"] = top.rsid
        out[trait]["cond_max_r2"] = float(top.r2)
        out[trait]["cond_max_z_marginal"] = round(float(top.z_alt), 3)
        out[trait]["cond_max_af_ref"] = round(float(top.af_alt_eur if top.af_alt_eur < 0.5 else 1 - top.af_alt_eur), 4)
        eaf = float(top.effect_allele_frequency)
        out[trait]["cond_max_maf_study"] = round(min(eaf, 1 - eaf), 4)
        out[trait]["cond_max_r"] = round(float(top.r), 3)
        out[trait]["cond_max_z_expected"] = round(float(top.r * zk), 2)
        out[trait]["cond_max_p"] = float(2 * norm.sf(abs(top.z_cond)))
        out[trait]["n_cond_gws_r2lt0.8"] = int((2 * norm.sf(outside.z_cond.abs()) < 5e-8).sum())
        out[trait]["n_marginal_gws_r2lt0.8"] = int((outside.p_value < 5e-8).sum())
        cols = ["pos", "rsid", "ref", "alt", "type", "af_alt_eur", "r", "r2", "z_alt", "p_value", "z_cond"]
        mm = m[cols].rename(columns={"z_alt": f"z_{trait}", "p_value": f"p_{trait}", "z_cond": f"zcond_{trait}"})
        merged = mm if merged is None else merged.merge(
            mm[["pos", "ref", "alt", f"z_{trait}", f"p_{trait}", f"zcond_{trait}"]], on=["pos", "ref", "alt"],
            how="outer")
    pd.concat(plot).sort_values(["trait", "pos", "effect_allele", "other_allele"]).to_csv(
        RES / "region_plot.tsv", sep="\t", index=False, float_format="%.6g")
    merged = merged.drop_duplicates(["pos", "ref", "alt"]).sort_values(["pos", "ref", "alt"])
    merged.to_csv(RES / "region_assoc.tsv", sep="\t", index=False, float_format="%.6g")

    # ---------------------------------------------------------------- haplotype composition and coding consequences
    genes, cds, exons = gencode_region()
    genes.sort_values(["start", "gene"]).to_csv(RES / "genes_region.tsv", sep="\t", index=False)
    fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=False, sequence_always_upper=True)
    hap = var[var.r2 >= R2_HAP].copy().sort_values("pos")
    rs = merged.drop_duplicates("pos").set_index("pos")["rsid"]
    recs = []
    for _, v in hap.iterrows():
        g_in = genes[(genes.start <= v.pos) & (genes.end >= v.pos)]
        pc = g_in[g_in.gene_type == "protein_coding"].gene.tolist()
        in_cds = cds[(cds.start <= v.pos) & (cds.end >= v.pos)]
        ex = exons[(exons.start <= v.pos) & (exons.end >= v.pos)]
        near_splice = exons[((exons.start - v.pos).abs() <= 3) | ((exons.end - v.pos).abs() <= 3)]
        cons, change = "noncoding", ""
        if len(in_cds):
            if v.type != "SNV":
                cons = "coding indel"
            else:
                calls = set()
                for tx, t in cds.groupby("transcript"):
                    if tx in set(in_cds.transcript):
                        aa, c, _, _ = translate_snv(v.pos, v.ref, v.alt, t, fa)
                        calls.add((c, aa, t.gene.iloc[0], bool(t.canonical.iloc[0])))
                cons = "missense" if any(c[0] == "missense" for c in calls) else "synonymous"
                canon = [c for c in calls if c[3]] or sorted(calls)
                change = f"{canon[0][2]} {canon[0][1]}"
        elif len(ex):
            cons = "UTR or noncoding exon"
        if cons == "noncoding" and len(near_splice) and not len(in_cds):
            cons = "near splice site"
        recs.append(dict(pos=int(v.pos), rsid=rs.get(v.pos, ""), ref=v.ref, alt=v.alt, type=v.type,
                         af_alt_eur=round(float(v.af_alt_eur), 4), r2=round(float(v.r2), 4),
                         genes=";".join(pc) if pc else "intergenic", consequence=cons, protein_change=change))
    hp = pd.DataFrame(recs)
    hp.to_csv(RES / "haplotype_variants.tsv", sep="\t", index=False)
    snv = hp[hp.type == "SNV"]
    altering = hp[hp.consequence.isin(["missense", "coding indel", "near splice site"])]
    out["haplotype"] = {
        "r2_threshold": R2_HAP, "n_variants": int(len(hp)), "n_snv": int(len(snv)), "n_indel": int((hp.type == "indel").sum()),
        "span_start": int(hp.pos.min()), "span_end": int(hp.pos.max()),
        "span_mb": round((hp.pos.max() - hp.pos.min()) / 1e6, 2),
        "snv_span_start_mb": round(snv.pos.min() / 1e6, 2), "snv_span_end_mb": round(snv.pos.max() / 1e6, 2),
        "n_protein_altering": int(len(altering)),
        "protein_altering": altering[["pos", "rsid", "consequence", "protein_change"]].to_dict("records"),
        "genes": sorted(set(";".join(hp.genes).split(";")) - {"intergenic"}),
    }
    # r^2 of named variants (cohort leads) with rs2229540. Sources: rs72692616, CLSA erythritol lead (this window);
    # rs72690839, METSIM erythritol lead [6]; rs72686491, the urinary erythritol locus (TESK2) of the Maastricht Study,
    # named in the abstract of Buziau et al. 2026 [14]; rs72688441, CLSA ribitol lead and the INTERVAL/EPIC-Norfolk,
    # TwinsUK, and GCKD ribitol lead [4][5][7]; rs56174961, a second erythritol signal near TESK2 in CLSA.
    named = {"rs72692616": 45941615, "rs72690839": 45780448, "rs72686491": 45478434, "rs72688441": 45585381,
             "rs56174961": 45381678}
    out["r2_named"] = {}
    for nm, pos in named.items():
        row = var[var.pos == pos]
        if len(row) != 1:
            raise RuntimeError(f"{nm} at {pos} not found once in 1000G slice")
        out["r2_named"][nm] = round(float(row.r2.iloc[0]), 4)
    out["r2_lead_erythritol_3dp"] = round(out["r2_named"]["rs72692616"], 3)
    # marginal and conditional association of the named variants (CLSA)
    out["named_assoc"] = {}
    for nm, pos in named.items():
        row = merged[merged.pos == pos]
        if len(row) != 1:
            raise RuntimeError(f"{nm} at {pos} not found once in the merged association table")
        row = row.iloc[0]
        out["named_assoc"][nm] = {f"{c}_{t}": round(float(row[f"{c}_{t}"]), 2) for t in TRAITS for c in ("z", "zcond")
                                  if not pd.isna(row[f"{c}_{t}"])}
        out["named_assoc"][nm].update({f"p_{t}": float(row[f"p_{t}"]) for t in TRAITS})
    json.dump(out, open(RES / "numbers_locus.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
