#!/usr/bin/env python3
"""GENCODE v44 census of annotated truncating 3'-end isoforms (spliced ALE and composite IPA) and of annotated
poison exons in ClinGen HI=3 genes, with 3'-end-sequencing support from PolyASite 2.0 and PolyA_DB v3.

Definitions (canonical = Ensembl_canonical protein-coding transcript):
  eligible intron   canonical intron with >=25% of the canonical CDS downstream of it
  IPA/ALE isoform   another transcript of the gene (not tagged mRNA_end_NF) whose 3' end lies inside an eligible
                    intron (>=20 nt from both ends).  spliced_ALE: last exon entirely intronic;
                    composite_IPA: last exon starts in the upstream canonical exon and reads into the intron.
  PAS support       PolyASite 2.0 cluster (same strand) within 200 nt of the annotated 3' end; 'strong' = cluster
                    supported by >=2 sequencing protocols.  PolyA_DB v3 (lifted to hg38) site within 200 nt.
  poison exon       internal exon of a nonsense_mediated_decay transcript lying inside a canonical intron and joined
                    to the canonical donor upstream and the canonical acceptor downstream.
"""
import json, random
import numpy as np, pandas as pd, pyfaidx
from common import *

random.seed(0)
models = load_models()
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
genes = hi3.loc[hi3.canonical_protein_coding, "gene"].tolist()
extra = [g for g in ["KCNH2", "OPA1", "CSTF3", "PCF11", "FLT1", "CALCA", "SRSF2", "SRSF3", "SRSF6", "SRSF7", "TRA2B",
                     "MGA", "DICER1", "FOXN3", "CARD11", "CHST11"] if g not in genes]

pas = load_polyasite()
pidx = IntervalIndex(pas)
pdb = lift_polyadb()
didx = IntervalIndex(pdb)
fa = pyfaidx.Fasta(HG38)
W = 200


def pas_support(c, st, pos):
    q = pidx.query(c, st, pos - W, pos + W)
    q2 = didx.query(c, st, pos - W, pos + W)
    best = None if q is None or len(q) == 0 else q.sort_values("n_protocols", ascending=False).iloc[0]
    return {
        "polyasite_any": best is not None,
        "polyasite_strong": best is not None and best["n_protocols"] >= 2,
        "polyasite_id": None if best is None else best["id"],
        "polyasite_nprot": None if best is None else int(best["n_protocols"]),
        "polyasite_signal": None if best is None else str(best["signals"])[:60],
        "polyadb_any": q2 is not None and len(q2) > 0,
        "polyadb_maxpse": None if q2 is None or len(q2) == 0 else float(q2["PSE_num"].max()),
    }


iso_rows, pe_rows, bg_rows = [], [], []
for gname in genes + extra:
    g = models[gname]
    ctid, can = canonical(g)
    if can is None or not can["cds"]:
        continue
    introns = canonical_introns(can)
    st, c = can["strand"], can["chrom"]
    can_exons = can["exons"]
    # background: random positions inside eligible introns (for PAS-support base rate)
    for it in introns:
        if it["lost_frac"] >= 0.25 and it["e"] - it["s"] > 100 and gname in genes:
            for _ in range(5):
                pos = random.randint(it["s"] + 20, it["e"] - 20)
                bg_rows.append({"gene": gname, "pos": pos, **pas_support(c, st, pos)})
    for tid, t in g["tx"].items():
        if tid == ctid or t["chrom"] != c or t["strand"] != st or len(t["exons"]) < 1:
            continue
        # ----- poison exons
        if t["type"] == "nonsense_mediated_decay" and len(t["exons"]) >= 3:
            for j in range(1, len(t["exons"]) - 1):
                ex = t["exons"][j]
                for it in introns:
                    if it["s"] + 2 <= ex[0] and ex[1] <= it["e"] - 2:
                        up, dn = t["exons"][j - 1], t["exons"][j + 1]
                        up_end = up[1] if st == "+" else up[0]
                        dn_start = dn[0] if st == "+" else dn[1]
                        don_ok = (up_end + 1 == it["donor"]) if st == "+" else (up_end - 1 == it["donor"])
                        acc_ok = (dn_start - 1 == it["acceptor"]) if st == "+" else (dn_start + 1 == it["acceptor"])
                        if don_ok and acc_ok:
                            pe_acc = ex[0] if st == "+" else ex[1]
                            pe_don = ex[1] if st == "+" else ex[0]
                            pe_rows.append({"gene": gname, "tid": tid, "tname": t["name"], "intron_k": it["k"],
                                            "chrom": c, "strand": st, "pe_start": ex[0], "pe_end": ex[1],
                                            "pe_len": ex[1] - ex[0] + 1, "pe_acceptor": pe_acc, "pe_donor": pe_don,
                                            "can_s": it["s"], "can_e": it["e"], "lost_frac": it["lost_frac"]})
        # ----- truncating 3'-end isoforms
        if "mRNA_end_NF" in t["tags"]:
            continue
        L = t["exons"][-1]
        tes = L[1] if st == "+" else L[0]
        for k, it in enumerate(introns):
            if not (it["s"] + 20 <= tes <= it["e"] - 20):
                continue
            if it["lost_frac"] < 0.25:
                break
            up_can = can_exons[k]
            if it["s"] <= L[0] and L[1] <= it["e"]:
                kind = "spliced_ALE" if len(t["exons"]) >= 2 else "single_exon"
            elif L[0] <= up_can[1] and L[1] >= up_can[0]:
                kind = "composite_IPA"
            else:
                kind = "other"
            donor_match = None
            if kind == "spliced_ALE":
                P = t["exons"][-2]
                pend = P[1] + 1 if st == "+" else P[0] - 1
                donor_match = pend == it["donor"]
            iso_rows.append({"gene": gname, "tid": tid, "tname": t["name"], "ttype": t["type"],
                             "tags": ";".join(t["tags"]), "intron_k": it["k"], "n_can_introns": len(introns),
                             "lost_frac": round(it["lost_frac"], 3), "kind": kind, "chrom": c, "strand": st,
                             "tes": tes, "last_exon_start": L[0], "last_exon_end": L[1],
                             "donor_is_canonical": donor_match, "can_s": it["s"], "can_e": it["e"],
                             **pas_support(c, st, tes)})
            break

iso = pd.DataFrame(iso_rows)
pe = pd.DataFrame(pe_rows).drop_duplicates(["gene", "pe_start", "pe_end"])
bg = pd.DataFrame(bg_rows)
iso.to_csv(RES / "gencode_ipa_ale_isoforms.tsv", sep="\t", index=False)
pe.to_csv(RES / "gencode_poison_exons.tsv", sep="\t", index=False)

isoh = iso[iso.gene.isin(genes) & iso.kind.isin(["spliced_ALE", "composite_IPA"])]
num = {
    "hi3_genes_total": int(len(hi3)),
    "hi3_genes_canonical_pc": int(len(genes)),
    "gencode_isoforms_truncating_3end": int(len(isoh)),
    "gencode_genes_with_truncating_3end_isoform": int(isoh.gene.nunique()),
    "gencode_genes_with_spliced_ALE": int(isoh[isoh.kind == "spliced_ALE"].gene.nunique()),
    "gencode_genes_with_composite_IPA": int(isoh[isoh.kind == "composite_IPA"].gene.nunique()),
    "gencode_isoforms_polyasite_any_frac": round(float(isoh.polyasite_any.mean()), 3),
    "gencode_isoforms_polyasite_strong_frac": round(float(isoh.polyasite_strong.mean()), 3),
    "gencode_isoforms_polyadb_any_frac": round(float(isoh.polyadb_any.mean()), 3),
    "gencode_genes_with_pas_supported_isoform": int(isoh[isoh.polyasite_any | isoh.polyadb_any].gene.nunique()),
    "gencode_genes_with_strong_pas_supported_isoform": int(isoh[isoh.polyasite_strong].gene.nunique()),
    "background_intronic_positions": int(len(bg)),
    "background_polyasite_any_frac": round(float(bg.polyasite_any.mean()), 4),
    "background_polyasite_strong_frac": round(float(bg.polyasite_strong.mean()), 4),
    "background_polyadb_any_frac": round(float(bg.polyadb_any.mean()), 4),
    "gencode_poison_exons_hi3": int(pe[pe.gene.isin(genes)].shape[0]),
    "gencode_genes_with_poison_exon": int(pe[pe.gene.isin(genes)].gene.nunique()),
}

# Hexamer base rate: AATAAA/ATTAAA within 3 kb downstream of random intronic positions (same strand)
hexhit = 0
samp = bg.sample(n=min(4000, len(bg)), random_state=0)
for _, r in samp.iterrows():
    gm = models[r.gene]
    c, st = gm["chrom"], gm["strand"]
    if st == "+":
        s = str(fa[c][r.pos:r.pos + 3000]).upper()
    else:
        s = pyfaidx.complement(str(fa[c][max(0, r.pos - 3001):r.pos - 1]).upper())[::-1]
    hexhit += ("AATAAA" in s) or ("ATTAAA" in s)
num["background_hexamer_within3kb_frac"] = round(hexhit / len(samp), 3)
num["background_hexamer_n"] = int(len(samp))

for g in ["KCNH2", "OPA1", "CSTF3", "PCF11", "FLT1", "CALCA", "MGA", "DICER1", "FOXN3", "CARD11", "CHST11"]:
    sub = iso[iso.gene == g]
    num[f"calib_{g}_annotated_truncating_isoforms"] = int(len(sub))
    num[f"calib_{g}_pas_supported"] = int((sub.polyasite_any | sub.polyadb_any).sum())
json.dump(num, open(RES / "numbers_03.json", "w"), indent=1)
print(json.dumps(num, indent=1))
print(iso[iso.gene.isin(extra + ["KCNH2"])][["gene", "tname", "ttype", "kind", "intron_k", "tes", "lost_frac", "polyasite_any", "polyasite_nprot", "polyadb_any", "polyadb_maxpse"]].to_string())
print(isoh.groupby("ttype").size())
