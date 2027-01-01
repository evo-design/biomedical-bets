"""Collect every number shown on the page into numbers.json (rounding done here)."""
import csv
import json
import statistics as stt

from scipy import stats

from common import HERE, RES, LOCI, MIN_READS, HDBR_NON_CNS


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def r4(x):
    return round(float(x), 4)


def share_summary(units, kind="alt"):
    """units: list of (main, alt, local). kind 'alt' = alt/(alt+main); 'main_plus' = main/(main+alt);
    'main_local' = main/local. Informative = local >= MIN_READS."""
    vals, pm, pa, pl = [], 0, 0, 0
    for m, a, l in units:
        if l < MIN_READS:
            continue
        pm, pa, pl = pm + m, pa + a, pl + l
        if kind == "main_local":
            vals.append(m / l)
        elif m + a:
            vals.append(a / (m + a) if kind == "alt" else m / (m + a))
    out = dict(n=len(vals), median=r4(stt.median(vals)), n_gt_half=sum(v > 0.5 for v in vals),
               min=r4(min(vals)), q1=r4(stt.quantiles(vals, n=4)[0]), q3=r4(stt.quantiles(vals, n=4)[2]),
               pooled_main=pm, pooled_alt=pa, pooled_local=pl)
    out["pooled"] = r4(pa / (pa + pm) if kind == "alt" else (pm / (pa + pm) if kind == "main_plus" else pm / pl))
    out["pct_gt_half"] = round(100 * out["n_gt_half"] / out["n"], 1)
    return out


N = {}
# ---------------- GTEx ----------------
g = tsv("gtex_units.tsv")
gu = lambda lo: [(int(r["main"]), int(r["alt"]), int(r["local"])) for r in g if r["locus"] == lo]  # noqa: E731
N["gtex_ebf3"] = share_summary(gu("EBF3"))
N["gtex_ebf3"]["median_pct"] = round(100 * N["gtex_ebf3"]["median"], 1)
N["gtex_ebf3"]["pooled_pct"] = round(100 * N["gtex_ebf3"]["pooled"], 1)
N["gtex_ebf3"]["about_pct"] = int(round(N["gtex_ebf3"]["pooled_pct"], -1))   # "about 80%"
N["gtex_ebf3"]["long_pooled_pct"] = round(100 - N["gtex_ebf3"]["pooled_pct"], 1)
# expected upstream share in a heterozygous carrier if the variant allele used only the upstream donor
N["gtex_ebf3"]["carrier_if_spared_pct"] = round(100 * (N["gtex_ebf3"]["pooled"] + 1) / 2, 1)
N["gtex_ebf3"]["carrier_if_spared_about_pct"] = int(round(N["gtex_ebf3"]["carrier_if_spared_pct"], -1))
allm = sum(int(r["main"]) for r in g if r["locus"] == "EBF3")
alla = sum(int(r["alt"]) for r in g if r["locus"] == "EBF3")
N["gtex_ebf3_all_reads"] = dict(main=allm, alt=alla, share=r4(alla / (alla + allm)))
bytis = {}
for r in g:
    if r["locus"] == "EBF3":
        bytis.setdefault(r["tissue"], []).append((int(r["main"]), int(r["alt"]), int(r["local"])))
tis = {}
for t, us in bytis.items():
    inf = [u for u in us if u[2] >= MIN_READS]
    if len(inf) >= 5:
        tis[t] = share_summary(us)
N["gtex_tissues"] = dict(n_tissues=len(tis), n_majority=sum(v["median"] > 0.5 for v in tis.values()),
                         lowest_median=min(v["median"] for v in tis.values()),
                         lowest_tissue=min(tis, key=lambda t: tis[t]["median"]),
                         highest_median=max(v["median"] for v in tis.values()),
                         highest_tissue=max(tis, key=lambda t: tis[t]["median"]))
brain = [u for t, us in bytis.items() if t.startswith("Brain") for u in us]
# every GTEx brain donor x region unit in the sample table, with or without exon 8 junction reads
brain_all = {(x["donor"], x["tissue"]) for x in tsv("gtex_brain_units_all.tsv")}
N["gtex_brain"] = dict(n_units_all=len(brain_all), n_units=len(brain), n_informative=sum(u[2] >= MIN_READS for u in brain),
                       max_local_reads=max(u[2] for u in brain), n_regions=sum(t.startswith("Brain") for t in bytis))
N["gtex_brain"].update({f"informative_{k}": v for k, v in share_summary(brain).items()
                        if k in ("median", "n_gt_half", "min")})
N["gtex_brain"]["regions_informative"] = sorted({t.replace("Brain - ", "") for t, us in bytis.items()
                                                 if t.startswith("Brain") for u in us if u[2] >= MIN_READS})
with open(RES / "gtex_tissue_medians.tsv", "w") as o:
    o.write("tissue\tn_units\tmedian\tq1\tq3\n")
    for t in sorted(tis, key=lambda t: (tis[t]["median"], t)):
        o.write(f"{t}\t{tis[t]['n']}\t{tis[t]['median']}\t{tis[t]['q1']}\t{tis[t]['q3']}\n")
# controls
N["wt1_plus_kts"] = share_summary(gu("WT1"), kind="main_plus")
N["ebf3_exon7_main"] = share_summary(gu("EBF3_e7ctrl"), kind="main_local")

# ---------------- HDBR ----------------
h_all = tsv("hdbr_units.tsv")
for r in h_all:   # organism-part labels differ in capitalization in the metadata (one "Hindbrain" among "hindbrain")
    r["part"] = r["part"].lower()
h = [r for r in h_all if r["part"] not in HDBR_NON_CNS]   # prenatal central nervous system only
N["hdbr_non_cns_informative"] = sum(int(r["EBF3_local"]) >= MIN_READS for r in h_all if r["part"] in HDBR_NON_CNS)
hu = lambda rows, lo="EBF3": [(int(r[f"{lo}_main"]), int(r[f"{lo}_alt"]), int(r[f"{lo}_local"])) for r in rows]  # noqa: E731
N["hdbr_all"] = share_summary(hu(h))
N["hdbr_all"]["median_pct"] = round(100 * N["hdbr_all"]["median"], 1)
N["hdbr_individuals"] = len({r["individual"] for r in h if int(r["EBF3_local"]) >= MIN_READS})
N["hdbr_parts"] = {}
for part in sorted({r["part"] for r in h}):   # every part with at least 5 informative units, as for GTEx tissues
    rows = [r for r in h if r["part"] == part]
    if sum(int(r["EBF3_local"]) >= MIN_READS for r in rows) >= 5:
        N["hdbr_parts"][part] = share_summary(hu(rows))
N["hdbr_n_parts"] = len(N["hdbr_parts"])


def stage_bin(s):
    """HDBR stage label -> bin. Carnegie stages and "Late 8 post conception weeks" are up to 8 pcw; one unit
    labelled only "stage" is left out of the stage bins."""
    if s.startswith("Carnegie Stage") or s == "Late 8 post conception weeks":
        return "up to 8 pcw"
    if not s.endswith("post conception weeks"):
        return None
    w = int(s.split()[0])
    return "9-12 pcw" if w <= 12 else ("13-16 pcw" if w <= 16 else "17-21 pcw")


N["hdbr_stage"] = {}
for b in ("up to 8 pcw", "9-12 pcw", "13-16 pcw", "17-21 pcw"):
    rows = [r for r in h if stage_bin(r["stage"]) == b]
    if sum(int(r["EBF3_local"]) >= MIN_READS for r in rows):
        N["hdbr_stage"][b] = share_summary(hu(rows))

# ---------------- all SRA runs ----------------
s = tsv("sra_runs.tsv")
N["sra_runs"] = share_summary([(int(r["EBF3_main"]), int(r["EBF3_alt"]), int(r["EBF3_local"])) for r in s])
bys = {}
for r in s:
    m, a, l = int(r["EBF3_main"]), int(r["EBF3_alt"]), int(r["EBF3_local"])
    if l >= MIN_READS and m + a:
        bys.setdefault(r["study"], []).append(a / (m + a))
meds = {k: stt.median(v) for k, v in bys.items() if len(v) >= 5}
N["sra_studies"] = dict(n=len(meds), n_gt_half=sum(v > 0.5 for v in meds.values()), min=r4(min(meds.values())),
                        n_studies_any=len(bys))

# ---------------- population ----------------
dv = {r["hgvsc"]: r for r in tsv("donor_variants.tsv")}
gt = dv["c.781+1G>T"]
ex_ac, ex_an = int(gt["exome_ac"]), int(gt["exome_an"])
nfe_ac, nfe_an = int(gt["exome_nfe_ac"]), int(gt["exome_nfe_an"])
nu_ac, nu_an = int(gt["nonukb_exome_nfe_ac"]), int(gt["nonukb_exome_nfe_an"])
ukb_ac, ukb_an = nfe_ac - nu_ac, nfe_an - nu_an
aou_eur, aou_eur_an = int(gt["aou_eur_ac"]), int(gt["aou_eur_an"])
expected = nfe_ac / nfe_an * aou_eur_an
out_ac, out_an = nu_ac + aou_eur, nu_an + aou_eur_an
N["c781p1GT"] = dict(
    exome_ac=ex_ac, exome_an=ex_an, exome_filters=gt["exome_filters"], exome_nfe_ac=nfe_ac, exome_nfe_an=nfe_an,
    genome_ac=int(gt["genome_ac"]), genome_an=int(gt["genome_an"]), genome_pops=gt["genome_pops"],
    total_gnomad=ex_ac + int(gt["genome_ac"]),
    ukb_ac=ukb_ac, ukb_an=ukb_an, ukb_af=float(f"{ukb_ac / ukb_an:.3g}"), ukb_af_per_100k=round(1e5 * ukb_ac / ukb_an, 2),
    nonukb_ac=nu_ac, nonukb_an=nu_an,
    aou_ac=int(gt["aou_ac"]), aou_an=int(gt["aou_an"]), aou_afr_ac=int(gt["aou_afr_ac"]),
    aou_afr_an=int(gt["aou_afr_an"]), aou_eur_ac=aou_eur, aou_eur_an=aou_eur_an,
    # exact conditional test of two Poisson counts: given all European alleles in gnomAD exomes and All of Us, is the
    # All of Us share lower than its share of allele numbers? (allows for sampling error in the gnomAD count)
    aou_eur_expected=round(expected, 2),
    aou_eur_conditional_p=float(f"{stats.binomtest(aou_eur, nfe_ac + aou_eur, aou_eur_an / (nfe_an + aou_eur_an), alternative='less').pvalue:.2g}"),
    europe_outside_ukb_ac=out_ac, europe_outside_ukb_an=out_an,
    europe_outside_ukb_af=float(f"{out_ac / out_an:.3g}"),
    europe_outside_ukb_af_per_100k=round(1e5 * out_ac / out_an, 2),
    ukb_vs_outside_ratio=round((ukb_ac / ukb_an) / (out_ac / out_an), 1),
    aou_eur_af_per_100k=round(1e5 * aou_eur / aou_eur_an, 2),
    aou_afr_af_per_100k=round(1e5 * int(gt["aou_afr_ac"]) / int(gt["aou_afr_an"]), 2),
    nonukb_af_per_100k=round(1e5 * nu_ac / nu_an, 2))
ga = dv["c.781+1G>A"]
N["c781p1GA"] = dict(exome_ac=int(ga["exome_ac"]), genome_ac=int(ga["genome_ac"]))
sites = tsv("splice_site_alleles.tsv")
mane = [r for r in sites if not r["site"].startswith("short")]
N["sites"] = dict(n_sites=len(mane))
for src in ("gnomad_exome", "gnomad_genome", "aou"):
    tgt = int([r for r in mane if r["site"] == "donor_exon8"][0][src])
    tot = sum(int(r[src]) for r in mane)
    p = stats.binomtest(tgt, tot, 1 / len(mane), alternative="greater").pvalue
    nxt = max(int(r[src]) for r in mane if r["site"] != "donor_exon8")
    N["sites"][src] = dict(exon8_donor=tgt, total=tot, other=tot - tgt, next_highest_site=nxt,
                           binom_p=float(f"{p:.3g}"), pct=round(100 * tgt / tot))
N["sites"]["short_donor_alleles"] = sum(int(r[k]) for r in sites if r["site"].startswith("short")
                                        for k in ("gnomad_exome", "gnomad_genome", "aou"))
c = tsv("gnomad_constraint.tsv")[0]
N["constraint"] = dict(pli=round(float(c["pli"]), 2), loeuf=round(float(c["oe_lof_upper"]), 3),
                       obs_lof=int(c["obs_lof"]), exp_lof=round(float(c["exp_lof"]), 1))
gbal = tsv("genebass_plof_alleles.tsv")
N["genebass_alleles"] = dict(c781p1GT=int([r for r in gbal if r["variant"] == "10-129873451-C-A"][0]["allele_count"]),
                             all_hc_plof=sum(int(r["allele_count"]) for r in gbal), n_variants=len(gbal))
gbv = tsv("genebass_burden_variants.tsv")
inb = [r for r in gbv if r["in_burden_test"] == "True"]
top = min(inb, key=lambda r: float(r["ataxia_p"]))
N["genebass_burden_set"] = dict(
    n_variants=len(inb), alleles=sum(int(r["allele_count_qc"]) for r in inb),
    c781p1GT_in_test=any(r["variant"] == "10-129873451-C-A" for r in inb),
    ataxia_top_variant=top["variant"], ataxia_top_consequence=top["consequence"],
    ataxia_top_p=float(f"{float(top['ataxia_p']):.2g}"), ataxia_top_ac=int(float(top["ataxia_ac"])))
gbb = {r["label"]: r for r in tsv("genebass_burden.tsv")}
nt = int(gbb["Hereditary ataxia (G11)"]["n_phenome_tests"])
N["genebass_burden"] = dict(
    n_tests=nt, bonferroni=float(f"{0.05 / nt:.3g}"),
    ataxia_p=float(f"{float(gbb['Hereditary ataxia (G11)']['p_burden']):.2g}"),
    ataxia_beta=round(float(gbb["Hereditary ataxia (G11)"]["beta_burden"]), 2),
    ataxia_cases=int(gbb["Hereditary ataxia (G11)"]["n_cases_or_n"]),
    fluid_intelligence_skato_p=float(f"{float(gbb['Fluid intelligence score']['p_skato']):.1g}"),
    min_other_p=round(min(float(r["p_burden"]) for k, r in gbb.items()
                          if k not in ("Hereditary ataxia (G11)", "Fluid intelligence score")), 2))
N["genebass_burden_set"]["ataxia_top_case_alleles"] = round(float(top["ataxia_af_cases"]) * 2 * N["genebass_burden"]["ataxia_cases"])
az = tsv("az_gene_ataxia.tsv")
ptv = [r for r in az if r["model"] == "ptv"]
N["az"] = dict(ptv_ataxia_p_min=min(float(r["pvalue"]) for r in ptv), ptv_ataxia_p_max=max(float(r["pvalue"]) for r in ptv),
               ptv_max_carriers=max(int(r["qualifying_carriers"]) for r in ptv),
               c781p1GT_heterozygotes={r["dataset"]: int(r["max_heterozygotes_in_displayed_analyses"])
                                       for r in tsv("az_variant_carriers.tsv")})

# ---------------- structure ----------------
pl = {int(r["residue"]): float(r["plddt"]) for r in tsv("alphafold_plddt.tsv")}
seg = [pl[i] for i in range(252, 261)]
N["alphafold"] = dict(segment_mean=round(sum(seg) / len(seg), 1), segment_min=round(min(seg), 1),
                      segment_max=round(max(seg), 1),
                      flank_mean_200_251=round(stt.mean(pl[i] for i in range(200, 252)), 1),
                      flank_mean_261_340=round(stt.mean(pl[i] for i in range(261, 341)), 1))
N["segment_sequences"] = {r["sequence"]: r["after_RRLDPSE_to_ATPCIK"] for r in tsv("segment_sequences.tsv")}

# ---------------- splice models (predictions) ----------------
sm = tsv("splice_models.tsv")
ebf = [r for r in sm if r["variant"].startswith("EBF3 c.781")]
pick = lambda site, col: [float(r[col]) for r in ebf if r["site"] == site]  # noqa: E731
N["spliceai"] = dict(
    mane_donor_ref=float(ebf[0]["spliceai_ref"]),
    mane_donor_delta_min=min(pick("MANE donor (c.781)", "spliceai_delta")),
    mane_donor_delta_max=max(pick("MANE donor (c.781)", "spliceai_delta")),
    upstream_donor_ref=float([r for r in ebf if r["site"] == "upstream donor (c.754)"][0]["spliceai_ref"]),
    upstream_delta_min=min(pick("upstream donor (c.754)", "spliceai_delta")),
    upstream_delta_max=max(pick("upstream donor (c.754)", "spliceai_delta")),
    acceptor_delta_min=min(pick("exon 8 acceptor", "spliceai_delta")),
    other_max=max(float(r["spliceai_delta"]) for r in ebf if r["site"].startswith("largest")),
    n_variants=len({r["variant"] for r in ebf}))
N["pangolin"] = dict(
    mane_donor_brain_ref=float([r for r in ebf if r["site"] == "MANE donor (c.781)"][0]["pangolin_brain_ref"]),
    mane_donor_delta_least=max(float(r["pangolin_max_delta"]) for r in ebf if r["site"] == "MANE donor (c.781)"),
    mane_donor_delta_most=min(float(r["pangolin_min_delta"]) for r in ebf if r["site"] == "MANE donor (c.781)"),
    upstream_delta_min=min(float(r["pangolin_min_delta"]) for r in ebf if r["site"] == "upstream donor (c.754)"),
    upstream_delta_max=max(float(r["pangolin_max_delta"]) for r in ebf if r["site"] == "upstream donor (c.754)"))
wt = {(r["variant"], r["site"]): r for r in sm if r["variant"].startswith("WT1")}
N["spliceai_controls"] = {
    "frasier_plus4_kts_plus": float(wt[("WT1 intron 9 +4C>T (Frasier)", "+KTS donor")]["spliceai_delta"]),
    "frasier_plus5_kts_plus": float(wt[("WT1 intron 9 +5G>A (Frasier)", "+KTS donor")]["spliceai_delta"]),
    "frasier_plus4_kts_minus": float(wt[("WT1 intron 9 +4C>T (Frasier)", "-KTS donor")]["spliceai_delta"]),
    "frasier_plus5_kts_minus": float(wt[("WT1 intron 9 +5G>A (Frasier)", "-KTS donor")]["spliceai_delta"]),
    "ebf3_exon7_donor": float([r for r in sm if r["variant"] == "EBF3 exon 7 donor +1G>A"
                               and r["site"] == "exon 7 donor"][0]["spliceai_delta"])}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
