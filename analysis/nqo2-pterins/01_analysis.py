"""Do the alleles that raise NQO2 protein raise urinary pterin and isoxanthopterin, and only those pterins?

    python3 01_analysis.py

Inputs (fetch_data.sh): DL/rows/<accession>.tsv (the NQO2 window of ten harmonized files, inputs/studies.tsv), the
GWAS Catalog study and association tables, GTEx v8 NQO2 eQTLs, and Ensembl LD and VEP records.

Every effect is turned to the allele that raises NQO2 protein: in CSF (SomaScan aptamer 9754-33, Western et al. 2024)
for variants in that file, and in Icelandic serum (Gudjonsson et al. 2022, the catalog's lead row) for rs6913474.
z = beta / standard error. Approximate conditional z of variant 1 given variant 2: (z1 - r z2) / sqrt(1 - r^2), with
r^2 from 1000 Genomes Europeans (Ensembl). Ensembl gives r^2 and D' without the sign of r; with D' = 1, the
allele frequencies of the same panel fix it (only one of the two phases reproduces the reported r^2), and both signs
are written to conditional.tsv.
Writes results/named_variants.tsv, window_pairs.tsv, concordance.tsv, conditional.tsv, ld.json, gtex.tsv,
gtex_tissues.tsv (oriented effect per GTEx tissue), gtex_summary.json, catalog_rows.tsv, and studies.tsv.
"""
import csv
import io
import json
import math
import os
import sys
import zipfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "shared"))
from paths import DATA  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
os.makedirs(RES, exist_ok=True)
DL = DATA / "nqo2-pterins" / "dl"
studies = list(csv.DictReader(open(os.path.join(HERE, "inputs", "studies.tsv")), delimiter="\t"))
label = {s["accession"]: s["label"] for s in studies}

# ---------------------------------------------------------------- rows
rows = {}
for s in studies:
    d = {}
    skipped = 0
    for r in csv.DictReader(open(DL / "rows" / f"{s['accession']}.tsv"), delimiter="\t"):
        try:
            d[int(r["base_pair_location"])] = (r["effect_allele"], r["other_allele"], float(r["beta"]),
                                               float(r["standard_error"]), float(r["p_value"]))
        except ValueError:  # rows with NA statistics
            skipped += 1
    if skipped:
        print(f"warning: {s['accession']}: skipped {skipped} rows without numeric statistics", file=sys.stderr)
    if not d:
        raise SystemExit(f"{s['accession']}: no usable rows in the NQO2 window")
    rows[s["label"]] = d
print({k: len(v) for k, v in rows.items()})


def oriented(lab, pos, up, down):
    """beta, se, p, z for allele `up` (against `down`) at pos, or None if absent or alleles differ."""
    x = rows[lab].get(pos)
    if x is None:
        return None
    ea, oa, b, se, p = x
    if (ea, oa) == (up, down):
        s = 1
    elif (ea, oa) == (down, up):
        s = -1
    else:
        raise SystemExit(f"{lab} {pos}: alleles {ea}/{oa} differ from {up}/{down}")
    return s * b, se, p, s * b / se


# ---------------------------------------------------------------- variants: positions and consequences from VEP
vep = {v["id"]: v for v in json.load(open(DL / "ensembl" / "vep_nqo2_variants.json"))}
POS = {k: vep[k]["start"] for k in vep}
assert POS == {"rs1143684": 3010156, "rs12200513": 3001024, "rs3823096": 3014249, "rs2756078": 3009869}, POS
POS["rs6913474"] = 2996087
cons = {}
for k, v in vep.items():
    for t in v.get("transcript_consequences", []):
        if t.get("gene_symbol") == "NQO2" and t.get("canonical"):
            cons[(k, t["variant_allele"])] = (t["amino_acids"], t.get("protein_start")) if t.get("amino_acids") else "noncoding"

# ---------------------------------------------------------------- GWAS Catalog association rows
with zipfile.ZipFile(DL / "gwascat" / "gwas-catalog-associations_ontology-annotated-full.zip") as z:
    name = z.namelist()[0]
    with z.open(name) as fh:
        rd = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"), delimiter="\t")
        cat = [r for r in rd if r["STUDY ACCESSION"] in ("GCST90090801", "GCST90301166", "GCST90427898", "GCST90265420",
                                                          "GCST90265884")
               and r["SNPS"] in ("rs6913474", "rs12200513", "rs1143684")]
with open(os.path.join(RES, "catalog_rows.tsv"), "w") as fo:
    keys = ["STUDY ACCESSION", "FIRST AUTHOR", "PUBMEDID", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "STRONGEST SNP-RISK ALLELE",
            "P-VALUE", "OR or BETA", "95% CI (TEXT)"]
    fo.write("\t".join(keys) + "\n")
    for r in sorted(cat, key=lambda r: (r["STUDY ACCESSION"], r["SNPS"])):
        fo.write("\t".join(r[k] for k in keys) + "\n")
serum = [r for r in cat if r["STUDY ACCESSION"] == "GCST90090801" and r["SNPS"] == "rs6913474"][0]
assert serum["STRONGEST SNP-RISK ALLELE"] == "rs6913474-C" and "increase" in serum["95% CI (TEXT)"], serum
plasma = [r for r in cat if r["STUDY ACCESSION"] == "GCST90301166" and r["SNPS"] == "rs12200513"][0]
assert plasma["STRONGEST SNP-RISK ALLELE"] == "rs12200513-A" and "increase" in plasma["95% CI (TEXT)"], plasma

# ---------------------------------------------------------------- protein-raising allele of each named variant
up = {}
for k in ("rs1143684", "rs12200513", "rs3823096", "rs2756078"):
    ea, oa, b, se, p = rows["nqo2_protein"][POS[k]]
    up[k] = (ea, oa) if b > 0 else (oa, ea)
ea, oa, *_ = rows["isoxanthopterin"][POS["rs6913474"]]
up["rs6913474"] = ("C", "G")
assert {ea, oa} == {"C", "G"}
order = ["nqo2_protein", "isoxanthopterin", "pterin", "xanthopterin", "biopterin", "dihydrobiopterin", "neopterin",
         "dihydroneopterin", "csf_isoxanthopterin", "csf_dihydrobiopterin"]
with open(os.path.join(RES, "named_variants.tsv"), "w") as fo:
    fo.write("variant\tposition\tup_allele\tother_allele\tconsequence\tmeasure\tbeta\tse\tp\tz\n")
    for k in ("rs1143684", "rs12200513", "rs3823096", "rs2756078", "rs6913474"):
        u, d = up[k]
        c = cons.get((k, u), "")
        c = f"{c[0].split('/')[0]}{c[1]}{c[0].split('/')[1]}" if isinstance(c, tuple) else c
        for lab in order:
            x = oriented(lab, POS[k], u, d)
            if x is None:
                continue
            fo.write(f"{k}\t{POS[k]}\t{u}\t{d}\t{c}\t{lab}\t{x[0]:.6g}\t{x[1]:.6g}\t{x[2]:.6g}\t{x[3]:.4f}\n")
            if lab in ("nqo2_protein", "isoxanthopterin", "pterin", "xanthopterin", "csf_isoxanthopterin"):
                print(f"{k}-{u} {lab}: beta {x[0]:+.4f} se {x[1]:.4f} p {x[2]:.3g} z {x[3]:+.2f}")

# ---------------------------------------------------------------- concordance across the window
pairs = []
for pos, (ea, oa, b, se, p) in rows["nqo2_protein"].items():
    rec = {"position": pos, "protein_up": ea if b > 0 else oa, "protein_beta": abs(b), "protein_p": p}
    u, d = (ea, oa) if b > 0 else (oa, ea)
    for lab in ("isoxanthopterin", "pterin", "xanthopterin", "biopterin", "neopterin", "csf_isoxanthopterin"):
        x = oriented(lab, pos, u, d)
        rec[f"{lab}_beta"], rec[f"{lab}_p"] = (x[0], x[2]) if x else ("", "")
    pairs.append(rec)
pairs.sort(key=lambda r: r["position"])
with open(os.path.join(RES, "window_pairs.tsv"), "w") as fo:
    keys = list(pairs[0])
    fo.write("\t".join(keys) + "\n")
    for r in pairs:
        fo.write("\t".join(str(r[k]) for k in keys) + "\n")


def pearson(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(
        sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))


with open(os.path.join(RES, "concordance.tsv"), "w") as fo:
    fo.write("measure\tprotein_p_below\tmeasure_p_below\tn\tn_same_direction\tpearson_r\n")
    for lab in ("isoxanthopterin", "pterin"):
        for thr in (1e-50, 1e-100):
            sel = [r for r in pairs if r["protein_p"] < thr and r[f"{lab}_p"] != "" and r[f"{lab}_p"] < 1e-8]
            same = sum(r[f"{lab}_beta"] > 0 for r in sel)
            rr = pearson([r["protein_beta"] for r in sel], [r[f"{lab}_beta"] for r in sel])
            fo.write(f"{lab}\t{thr:g}\t1e-08\t{len(sel)}\t{same}\t{rr:.4f}\n")
            print(f"concordance {lab} protein p<{thr:g}: {same}/{len(sel)} r {rr:.3f}")
    csf = [r for r in pairs if r["csf_isoxanthopterin_p"] != ""]
    best = min(csf, key=lambda r: r["csf_isoxanthopterin_p"])
    fo.write(f"csf_isoxanthopterin_min_p_in_window\t\t\t{len(csf)}\t\t{best['csf_isoxanthopterin_p']}\n")
    print("CSF isoxanthopterin smallest P among", len(csf), "protein-file variants:", best["csf_isoxanthopterin_p"],
          best["position"])

# ---------------------------------------------------------------- conditional z: rs12200513-A given rs1143684-T
ld = {}
for other in ("rs12200513", "rs3823096"):
    rec = json.load(open(DL / "ensembl" / f"ld_rs1143684_{other}.json"))[0]
    ld[other] = (float(rec["r2"]), float(rec["d_prime"]))
r2 = ld["rs12200513"][0]
with open(os.path.join(RES, "conditional.tsv"), "w") as fo:
    fo.write("measure\tz_rs1143684_T\tz_rs12200513_A\tr2\tsign_r\tcond_z_rs12200513_given_rs1143684\t"
             "cond_z_rs1143684_given_rs12200513\n")
    for lab in ("nqo2_protein", "isoxanthopterin", "pterin"):
        zc = oriented(lab, POS["rs1143684"], *up["rs1143684"])[3]
        zn = oriented(lab, POS["rs12200513"], *up["rs12200513"])[3]
        for sgn in (1, -1):
            r = sgn * math.sqrt(r2)
            cn = (zn - r * zc) / math.sqrt(1 - r2)
            cc = (zc - r * zn) / math.sqrt(1 - r2)
            fo.write(f"{lab}\t{zc:.3f}\t{zn:.3f}\t{r2}\t{'+' if sgn > 0 else '-'}\t{cn:.3f}\t{cc:.3f}\n")
            print(f"conditional {lab} r{'+' if sgn > 0 else '-'}: z {zc:.1f}, {zn:.1f}; cond {cn:.1f}, {cc:.1f}")
ldout = {k: {"r2": v[0], "d_prime": v[1]} for k, v in ld.items()}
# phase of rs12200513 and rs1143684: with D' = 1 the r^2 implied by the EUR allele frequencies differs by phase
EUR = "1000GENOMES:phase_3:EUR"
frq = {}
for k in ("rs12200513", "rs1143684"):
    pops = json.load(open(DL / "ensembl" / f"variation_{k}.json"))["populations"]
    frq[k] = next(float(x["frequency"]) for x in pops if x["population"] == EUR and x["allele"] == up[k][0])
pa, pb = frq["rs12200513"], frq["rs1143684"]
den = pa * (1 - pa) * pb * (1 - pb)
r2_coupling = min(pa * (1 - pb), (1 - pa) * pb) ** 2 / den      # protein-raising alleles share haplotypes (r > 0)
r2_repulsion = min(pa * pb, (1 - pa) * (1 - pb)) ** 2 / den     # they never share one (r < 0)
assert ld["rs12200513"][1] > 0.99
phase = "+" if abs(r2_coupling - r2) < abs(r2_repulsion - r2) else "-"
assert min(abs(r2_coupling - r2), abs(r2_repulsion - r2)) < 0.01 < abs(r2_coupling - r2_repulsion)
ldout["phase_rs12200513_rs1143684"] = {"eur_freq_rs12200513_" + up["rs12200513"][0]: pa,
                                       "eur_freq_rs1143684_" + up["rs1143684"][0]: pb,
                                       "r2_if_coupling": r2_coupling, "r2_if_repulsion": r2_repulsion, "sign_r": phase}
print(f"phase: r2 {r2:.4f}; coupling {r2_coupling:.4f}, repulsion {r2_repulsion:.4f} -> r{phase}")
for other in ("rs12200513", "rs1143684"):
    rec = json.load(open(DL / "ensembl" / f"ld_rs6913474_{other}.json"))[0]
    ldout[f"rs6913474_{other}"] = {"r2": float(rec["r2"]), "d_prime": float(rec["d_prime"])}
json.dump(ldout, open(os.path.join(RES, "ld.json"), "w"), indent=1)

# ---------------------------------------------------------------- GTEx v8 NQO2 eQTLs at the named variants
gt = json.load(open(DL / "gtex" / "nqo2_singleTissueEqtl_v8.json"))["data"]
assert gt and all(r["geneSymbol"] == "NQO2" for r in gt)
with open(os.path.join(RES, "gtex_tissues.tsv"), "w") as fo:          # per-tissue effects for Fig. 2A
    fo.write("variant\tup_allele\ttissue\tnes_up\n")
    for k in ("rs12200513", "rs1143684"):
        u, d = up[k]
        for r in gt:
            if r["pos"] == POS[k]:
                ref, alt = r["variantId"].split("_")[2:4]
                assert {ref, alt} == {u, d}, (k, r["variantId"])
                fo.write(f"{k}\t{u}\t{r['tissueSiteDetailId']}\t{r['nes'] if alt == u else -r['nes']}\n")
with open(os.path.join(RES, "gtex.tsv"), "w") as fo:
    fo.write("variant\tup_allele\tn_tissues_significant\tn_up_allele_raises_rna\tmin_p\tmedian_nes_up\n")
    for k in ("rs1143684", "rs12200513", "rs3823096", "rs2756078"):
        u, d = up[k]
        hits = [r for r in gt if r["pos"] == POS[k]]
        nes = []
        for r in hits:
            ref, alt = r["variantId"].split("_")[2:4]
            assert {ref, alt} == {u, d}, (k, r["variantId"])
            nes.append(r["nes"] if alt == u else -r["nes"])
        nes.sort()
        med = nes[len(nes) // 2] if nes else ""
        fo.write(f"{k}\t{u}\t{len(hits)}\t{sum(x > 0 for x in nes)}\t{min((r['pValue'] for r in hits), default='')}\t{med}\n")
        print(f"GTEx {k}-{u}: {len(hits)} tissues, RNA up in {sum(x > 0 for x in nes)}")
n_tis = len({r["tissueSiteDetailId"] for r in gt})
json.dump({"n_tissues_with_nqo2_eqtl": n_tis}, open(os.path.join(RES, "gtex_summary.json"), "w"))
print("GTEx tissues with any NQO2 eQTL:", n_tis)

# ---------------------------------------------------------------- sample sizes
want = {s["accession"] for s in studies} | {"GCST90090801", "GCST90301166"}
with open(DL / "gwascat" / "gwas-catalog-download-studies-v1.0.3.1.tsv", encoding="utf-8") as fh, \
        open(os.path.join(RES, "studies.tsv"), "w") as fo:
    hdr = fh.readline().rstrip("\n").split("\t")
    ia, it, iz, ip, iu = (hdr.index(c) for c in ("STUDY ACCESSION", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "PUBMED ID",
                                                    "FIRST AUTHOR"))
    fo.write("accession\tlabel\tfirst_author\tpubmed\ttrait\tinitial_sample_size\n")
    seen = 0
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[ia] in want:
            fo.write(f"{f[ia]}\t{label.get(f[ia], '')}\t{f[iu]}\t{f[ip]}\t{f[it]}\t{f[iz]}\n")
            seen += 1
assert seen == len(want), (seen, len(want))
