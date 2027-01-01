"""Step 2. Effects of the marker alleles on N-acetyl-beta-alanine (NABA), N-acetyltaurine (NAT) and the control
N-acetylalanine in every study, the Wisconsin-only and the remaining CSF estimates, METSIM (PheWeb), and the curated
GWAS Catalog rows of three plasma studies without full summary statistics (with their LD to rs12572781-A).

Outputs: results/marker_effects.tsv, results/csf_split.tsv, results/metsim.tsv, results/curated_rows.tsv."""
import csv
import json

import numpy as np

from common import API, MARK, RES, STUDIES, dosage, get, load, panel, pval

RES.mkdir(exist_ok=True)
bp = next(csv.DictReader(open(RES / "b_proxy.tsv"), delimiter="\t"))
markers = dict(MARK)
markers["Bp"] = (int(bp["pos"]), bp["other_allele"], bp["proxy_allele"])

S = {k: load(k) for k in STUDIES}
rows = []
for k, (gcst, fluid, met, cohort, _) in STUDIES.items():
    for m, (pos, ref, alt) in markers.items():
        g = get(S[k], pos, ref, alt)
        if g is None:
            rows.append([k, gcst, fluid, met, cohort, m, pos, alt, "NA", "NA", "NA", "NA", "NA", "NA", "NA"])
            continue
        z = g["beta_alt"] / g["se"]
        # P from the file where given (more precise than recomputing from rounded beta and SE)
        p = g["p"] if g["p"] is not None else pval(z)
        # Direction follows the submitted effect allele: swap it when exactly one of the harmonisation and the
        # alignment to the named allele reversed the beta.
        dirn = g["direction"]
        if dirn and (g["flip"] != g["hm_flipped"]):
            dirn = dirn.translate(str.maketrans("+-", "-+"))
        rows.append([k, gcst, fluid, met, cohort, m, pos, alt, f"{g['beta_alt']:.6f}", f"{g['se']:.6f}", f"{z:.3f}",
                     f"{p:.4g}", "NA" if g["eaf_alt"] is None else f"{g['eaf_alt']:.4f}", f"{g['n']:.0f}", dirn or "NA"])
with open(RES / "marker_effects.tsv", "w") as fo:
    fo.write("study\tgcst\tfluid\tmetabolite\tcohort\tmarker\tpos\tallele\tbeta\tse\tz\tp\teaf\tn\tdirection\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")

# Wisconsin CSF alone, and the CSF meta-analysis with Wisconsin removed by inverse-variance subtraction (approximate:
# assumes the meta-analysis is a fixed-effect combination of its datasets; the remainder is the other five cohorts).
with open(RES / "csf_split.tsv", "w") as fo:
    fo.write("marker\tset\tbeta\tse\tz\tp\n")
    for m in ("A", "Bp"):
        g = get(S["CSF_NABA"], *markers[m])
        w = get(S["Wisc_NABA"], *markers[m])
        wm, ww = 1 / g["se"] ** 2, 1 / w["se"] ** 2
        bk = (wm * g["beta_alt"] - ww * w["beta_alt"]) / (wm - ww)
        sek = (wm - ww) ** -0.5
        for lab, b, s in (("meta", g["beta_alt"], g["se"]), ("Wisconsin", w["beta_alt"], w["se"]), ("meta minus Wisconsin", bk, sek)):
            fo.write(f"{m}\t{lab}\t{b:.6f}\t{s:.6f}\t{b / s:.3f}\t{pval(b / s):.4g}\n")

# METSIM PheWeb records (beta for the alternate allele of the variant id)
with open(RES / "metsim.tsv", "w") as fo:
    fo.write("marker\tvariant\tmetabolite\tbeta\tse\tp\tn\n")
    for m, v in (("A", "10-16441082-G-A"), ("D", "10-16513465-T-C")):
        d = json.load(open(API / f"metsim_{v}.json"))
        want = {"N-acetyl-beta-alanine": "NABA", "N-acetyltaurine": "NAT", "N-acetylalanine": "NAAla"}
        got = {}
        for ph in d["phenos"]:
            if ph["phenostring"] in want:
                got[want[ph["phenostring"]]] = ph
        if set(got) != set(want.values()):
            raise RuntimeError(f"METSIM {v}: missing {set(want.values()) - set(got)}")
        if d["alt"] != markers[m][2]:
            raise RuntimeError(f"METSIM {v}: alternate allele {d['alt']} is not the named allele {markers[m][2]}")
        for met in ("NABA", "NAT", "NAAla"):
            ph = got[met]
            fo.write(f"{m}\t{v}\t{met}\t{ph['beta']}\t{ph['sebeta']}\t{ph['pval']}\t{ph['num_samples']}\n")

# Curated GWAS Catalog rows in the region, with LD (1000 Genomes EUR dosage r) to the named marker alleles
variants, H = panel()
D = dosage(H).astype(float)
vpos = {}
for i, v in enumerate(variants):
    vpos.setdefault(v[0], []).append(i)
named = {}
for m, (pos, ref, alt) in markers.items():
    i = next(i for i in vpos[pos] if {variants[i][1], variants[i][2]} == {ref, alt})
    named[m] = D[i] if variants[i][2] == alt else 2 - D[i]
study_info = {"GCST90245316": "INTERVAL and EPIC-Norfolk", "GCST90245330": "INTERVAL and EPIC-Norfolk",
              "GCST90299720": "TOPMed (multi-ancestry)", "GCST90300141": "TOPMed (multi-ancestry)", "GCST90103076": "Hysi 2022 (European ancestry)", "GCST90103090": "Hysi 2022 (European ancestry)"}
out = []
for g, cohort in study_info.items():
    d = json.load(open(API / f"gwascat_assoc_{g}.json"))
    assoc = d.get("_embedded", {}).get("associations", [])
    if not assoc:
        raise RuntimeError(f"{g}: no curated associations returned")
    for a in assoc:
        for loc, sa in zip(a["locations"], a["snp_allele"]):
            ch, pos = loc.split(":")
            pos = int(pos)
            if ch != "10" or not 16300000 <= pos <= 16600000:
                continue
            ea = sa["effect_allele"]
            val, direction = a["beta"].split(" unit ")
            beta = float(val) * (-1 if direction.startswith("decrease") else 1)
            ii = [i for i in vpos.get(pos, []) if ea in (variants[i][1], variants[i][2])]
            if not ii:
                out.append([g, cohort, a["pubmed_id"], a["reported_trait"][0], sa["rs_id"], pos, ea, beta, a["p_value"], "NA", "NA", "NA"])
                continue
            i = ii[0]
            x = D[i] if variants[i][2] == ea else 2 - D[i]
            rA = float(np.corrcoef(x, named["A"])[0, 1])
            rB = float(np.corrcoef(x, named["B"])[0, 1])
            rD = float(np.corrcoef(x, named["D"])[0, 1])
            out.append([g, cohort, a["pubmed_id"], a["reported_trait"][0], sa["rs_id"], pos, ea, beta, a["p_value"],
                        f"{rA:+.4f}", f"{rB:+.4f}", f"{rD:+.4f}"])
out.sort(key=lambda r: (r[0], r[5]))
with open(RES / "curated_rows.tsv", "w") as fo:
    fo.write("gcst\tcohort\tpubmed\ttrait\trsid\tpos\teffect_allele\tbeta\tp\tr_with_A\tr_with_B\tr_with_D\n")
    for r in out:
        fo.write("\t".join(map(str, r)) + "\n")
print(f"marker effects: {len(rows)} rows; curated rows in region: {len(out)}")
