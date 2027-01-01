"""Haplotype structure of the 11q12.1 pineapple-identification lead in 1000 Genomes phase 3 (GRCh37).

Outputs (results/):
  haplotype_r2_by_population.tsv   r2 of the lead allele with carrying OR5M3 84F or 3S, per superpopulation
  lead_haplotypes_eur.tsv          European lead haplotypes grouped by the coding alleles they carry
  coding_tags_eur.tsv              every protein-altering variant (EUR AF >= 0.005) with r2 to the lead and to 3S
  gene_unions_eur.tsv              best union of two protein-altering alleles within each gene (r2 with the lead)
"""
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, VAR, corr, idx_of, load_haps  # noqa: E402

RES.mkdir(exist_ok=True)
d = load_haps()
H, sp = d["H"], d["superpop"]
I = {k: idx_of(d, k) for k in VAR if VAR[k][0] is not None}
iL, iF, iS = I["lead"], I["84F"], I["3S"]

# ---- r2 of the lead with the union of OR5M3 84F and 3S carriers, by superpopulation
rows = []
for pop in ["EUR", "EAS", "SAS", "AMR", "AFR"]:
    m = sp == pop
    L, F, S = H[iL, m], H[iF, m], H[iS, m]
    U = (F | S).astype(np.int8)
    rows.append(dict(pop=pop, n_hap=int(m.sum()), f_lead=L.mean(), f_84F=F.mean(), f_3S=S.mean(),
                     both_on_one_haplotype=int((F & S).sum()), r2_lead_84F=corr(L, F) ** 2, r2_lead_3S=corr(L, S) ** 2,
                     r2_lead_union=corr(L, U) ** 2, lead_haplotypes=int(L.sum()),
                     lead_without_either=int(((L == 1) & (U == 0)).sum()),
                     either_without_lead=int(((L == 0) & (U == 1)).sum()), r_lead_3S=corr(L, S), r_84F_3S=corr(F, S)))
with open(RES / "haplotype_r2_by_population.tsv", "w") as f:
    f.write("\t".join(rows[0]) + "\n")
    for r in rows:
        f.write("\t".join(f"{v:.6f}" if isinstance(v, float) else str(v) for v in r.values()) + "\n")

# ---- VEP: protein-altering consequence per matrix row (protein-coding transcripts; canonical preferred)
PA = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion",
      "inframe_deletion", "splice_donor_variant", "splice_acceptor_variant", "protein_altering_variant"}
vep = json.loads((DL / "ensembl" / "vep_cds_variants.json").read_text())
bypos = {}
for k, p in enumerate(d["pos"]):
    bypos.setdefault(int(p), []).append(k)
ann = {}
for v in vep:
    inp = v["input"].split()
    p0 = int(inp[1]); a = inp[3].split("/")
    k = None
    for c in bypos.get(p0, []) + bypos.get(p0 - 1, []):
        r_, a_ = str(d["ref"][c]), str(d["alt"][c])
        if len(r_) == 1 and len(a_) == 1 and a == [r_, a_] and int(d["pos"][c]) == p0:
            k = c
        elif (len(r_) != 1 or len(a_) != 1) and int(d["pos"][c]) == p0 - 1:
            k = c
    if k is None:
        continue
    best = None
    for t in v.get("transcript_consequences", []):
        if t.get("biotype") != "protein_coding":
            continue
        cs = set(t["consequence_terms"]) & PA
        if cs:
            aa = t.get("amino_acids", "")
            item = (t.get("canonical", 0), t.get("gene_symbol"), ",".join(sorted(cs)),
                    f"{aa.split('/')[0] if aa else ''}{t.get('protein_start', '')}{aa.split('/')[-1] if aa else ''}")
            if best is None or item[0] > best[0]:
                best = item
    if best:
        ann[k] = best

eur = sp == "EUR"
Le, Se = H[iL, eur], H[iS, eur]
tags = []
for k, (can, g, cs, aa) in ann.items():
    x = H[k, eur]
    af = x.mean()
    if af < 0.005 or af > 0.995:
        continue
    tags.append(dict(rsid=str(d["ids"][k]), pos=int(d["pos"][k]), ref=str(d["ref"][k])[:12], alt=str(d["alt"][k])[:12],
                     gene=g, consequence=cs, aa=aa, eur_af=af, r_lead=corr(Le, x), r2_lead=corr(Le, x) ** 2,
                     r2_3S=corr(Se, x) ** 2, k=k))
tags.sort(key=lambda t: (-t["r2_lead"], t["pos"]))
cols = ["rsid", "pos", "ref", "alt", "gene", "consequence", "aa", "eur_af", "r_lead", "r2_lead", "r2_3S"]
with open(RES / "coding_tags_eur.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for t in tags:
        f.write("\t".join(f"{t[c]:.6f}" if isinstance(t[c], float) else str(t[c]) for c in cols) + "\n")

# ---- best union of two protein-altering alleles within each gene (either allele orientation)
bygene = {}
for t in tags:
    bygene.setdefault(t["gene"], []).append(t)
pairs = []
for g in sorted(bygene):
    ts = bygene[g]
    best = None
    for a, b in itertools.combinations(ts, 2):
        for oa in (0, 1):
            for ob in (0, 1):
                xa = H[a["k"], eur] if oa == 0 else 1 - H[a["k"], eur]
                xb = H[b["k"], eur] if ob == 0 else 1 - H[b["k"], eur]
                r = corr(Le, xa | xb)
                if np.isnan(r):
                    continue
                if best is None or r * r > best[0] + 1e-12:
                    best = (r * r, a["rsid"], a["aa"], b["rsid"], b["aa"])
    single = max(ts, key=lambda t: t["r2_lead"])
    pairs.append(dict(gene=g, n_variants=len(ts), best_single=single["aa"], best_single_r2=single["r2_lead"],
                      best_pair_r2=best[0] if best else np.nan, pair=f"{best[2]}+{best[4]}" if best else ""))
pairs.sort(key=lambda p: (-(p["best_pair_r2"] if not np.isnan(p["best_pair_r2"]) else p["best_single_r2"]), p["gene"]))
with open(RES / "gene_unions_eur.tsv", "w") as f:
    f.write("gene\tn_variants\tbest_single\tbest_single_r2\tbest_pair_r2\tpair\n")
    for p in pairs:
        f.write(f"{p['gene']}\t{p['n_variants']}\t{p['best_single']}\t{p['best_single_r2']:.6f}\t{p['best_pair_r2']:.6f}\t{p['pair']}\n")

# ---- European lead haplotypes by coding alleles
names = ["84F", "3S", "M10_I313T", "M10_fs116", "M1_fs143", "M11_Y126X"]
m9 = [t for t in tags if t["gene"] == "OR5M9" and t["consequence"] == "missense_variant" and t["r2_3S"] > 0.99]
lead_h = np.where(Le == 1)[0]
combo = Counter()
for h in lead_h:
    key = tuple(int(H[I[n], eur][h]) for n in names) + (int(all(H[t["k"], eur][h] for t in m9)),)
    combo[key] += 1
with open(RES / "lead_haplotypes_eur.tsv", "w") as f:
    f.write("\t".join(["OR5M3_84F", "OR5M3_3S", "OR5M10_I313T", "OR5M10_fs116", "OR5M1_fs143", "OR5M11_Y126X",
                       f"OR5M9_missense_x{len(m9)}", "n_lead_haplotypes"]) + "\n")
    for key, n in sorted(combo.items(), key=lambda x: -x[1]):
        f.write("\t".join(map(str, key)) + f"\t{n}\n")
# ---- UniProt OR5M3 (Q8NGP4): predicted N-glycosylation site and length
txt = (DL / "uniprot" / "Q8NGP4.txt").read_text().splitlines()
carb = [l.split()[2] for l in txt if l.startswith("FT   CARBOHYD")]
length = [l.split()[2] for l in txt if l.startswith("SQ   SEQUENCE")]
assert carb == ["3"], carb
with open(RES / "uniprot_or5m3.tsv", "w") as f:
    f.write("accession\tcarbohyd_position\tlength\n")
    f.write(f"Q8NGP4\t{carb[0]}\t{length[0]}\n")

# ---- protein-coding olfactory receptor genes of the OR5M cluster (for the schematic)
feats = json.loads((DL / "ensembl" / "cds_features.json").read_text())
genes = sorted({(x["start"], x["end"], x["external_name"], x["strand"]) for x in feats if x["feature_type"] == "gene"
                and x.get("biotype") == "protein_coding" and 56_200_000 < x["end"] and x["start"] < 56_400_000})
with open(RES / "genes_or5m_cluster.tsv", "w") as f:
    f.write("start37\tend37\tgene\tstrand\n")
    for g in genes:
        f.write("\t".join(map(str, g)) + "\n")

# ---- protein-altering variants in other genes that travel with 3S (sub-haplotype B)
with open(RES / "coding_with_3S_eur.tsv", "w") as f:
    f.write("min_r2_with_3S\tn_variants_other_genes\tn_other_genes\n")
    for thr in (0.9, 0.5):
        sel = [t for t in tags if t["r2_3S"] >= thr and t["gene"] != "OR5M3"]
        f.write(f"{thr}\t{len(sel)}\t{len({t['gene'] for t in sel})}\n")
print((RES / "coding_with_3S_eur.tsv").read_text())
print((RES / "haplotype_r2_by_population.tsv").read_text())
print((RES / "lead_haplotypes_eur.tsv").read_text())
print("OR5M9 missense in perfect LD with 3S:", [t["aa"] for t in m9])
print("top non-OR5M3 coding tags:", [(t["gene"], t["aa"], round(t["r2_lead"], 3)) for t in tags if t["gene"] != "OR5M3"][:5])
print("top gene unions:", pairs[:4])
