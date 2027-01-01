"""Which gene does the HMTB locus act through? Expression, protein, linkage, and variant consequences.

Inputs: DATA/kyat3-hmtb/dl/api/ (GTEx v8, Ensembl LD, VEP, genes), dl/eqtlgen/kyat3_rows.tsv, results/cohort_panel.tsv.
Outputs (results/):
  gtex_kyat3.tsv      GTEx v8 significant single-tissue eQTLs of rs2765527, effect per HMTB-raising allele (T)
  eqtlgen_kyat3.tsv   eQTLGen whole-blood rows of the haplotype markers for KYAT3, z per HMTB-raising allele
  ld_vep.tsv          variants in LD with rs2765527 (r2 >= 0.8, EUR) and their consequences on canonical
                      transcripts for the alleles present in the CLSA summary statistics
  locus_genes.tsv     protein-coding genes overlapping the locus window (Ensembl), drawn in Fig. 2
  gene.json           summary values used by 05_numbers.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ANCHOR, DL, MARKERS, RES  # noqa: E402

PROTEIN_ALTERING = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
                    "inframe_insertion", "inframe_deletion", "splice_acceptor_variant", "splice_donor_variant",
                    "protein_altering_variant"}


def main():
    out = {}
    # GTEx: the alt allele of chr1_88960577_T_C_b38 is C, which lowers HMTB, so the HMTB-raising T has effect -NES.
    g = json.load(open(DL / "api" / f"gtex_eqtl_{ANCHOR}.json"))["data"]
    G = pd.DataFrame(g)
    if G.empty:
        raise RuntimeError("no GTEx eQTLs returned")
    G["nes_raise"] = -G.nes
    G = G.sort_values(["geneSymbol", "nes_raise", "tissueSiteDetailId"]).reset_index(drop=True)
    G[["geneSymbol", "tissueSiteDetailId", "nes", "nes_raise", "pValue"]].to_csv(RES / "gtex_kyat3.tsv", sep="\t",
                                                                               index=False, float_format="%.6g")
    K = G[G.geneSymbol == "KYAT3"]
    out["gtex"] = dict(n_tissues_kyat3=int(len(K)), n_neg=int((K.nes_raise < 0).sum()), n_pos=int((K.nes_raise > 0).sum()),
                       nes_raise_min=float(K.nes_raise.min()), nes_raise_max=float(K.nes_raise.max()),
                       nes_raise_median=float(K.nes_raise.median()), other_genes=sorted(set(G.geneSymbol) - {"KYAT3"}),
                       n_other=int((G.geneSymbol != "KYAT3").sum()),
                       liver_kidney=[t for t in ("Liver", "Kidney_Cortex") if t in set(K.tissueSiteDetailId)])

    # eQTLGen (GRCh37 positions; alleles are strand-independent here because the markers are not A/T or C/G)
    E = pd.read_csv(DL / "eqtlgen" / "kyat3_rows.tsv", sep="\t")
    rows = []
    for rs, (pos, up, other) in MARKERS.items():
        s = E[E.SNP == rs]
        for r in s.itertuples():
            if {r.AssessedAllele, r.OtherAllele} != {up, other}:
                raise RuntimeError(f"eQTLGen alleles of {rs}: {r.AssessedAllele}/{r.OtherAllele}")
            z = r.Zscore if r.AssessedAllele == up else -r.Zscore
            rows.append(dict(marker=rs, z_raise=z, p=r.Pvalue, n=r.NrSamples))
    Q = pd.DataFrame(rows).sort_values("marker").reset_index(drop=True)
    Q.to_csv(RES / "eqtlgen_kyat3.tsv", sep="\t", index=False, float_format="%.6g")
    top = E.sort_values("Pvalue").iloc[0]
    a = Q[Q.marker == ANCHOR].iloc[0]
    out["eqtlgen"] = dict(anchor_z=float(a.z_raise), anchor_n=int(a.n), min_z=float(Q.z_raise.min()),
                          max_z=float(Q.z_raise.max()), n_markers=int(len(Q)), top_snp=str(top.SNP),
                          top_abs_z=float(abs(top.Zscore)), all_negative=bool((Q.z_raise < 0).all()))

    # protein QTLs from the cohort panel
    P = pd.read_csv(RES / "cohort_panel.tsv", sep="\t")
    P = P[P.trait == "KYAT3 protein"]
    out["protein"] = [dict(acc=r.acc, study=r.study, sample_set=r.sample_set, fluid=r.fluid, marker=r.marker, z=r.z,
                           p=r.p, n=None if pd.isna(r.n) else int(r.n)) for r in P.itertuples()]

    # protein-coding genes of the locus window, for the gene track of Fig. 2
    genes = json.load(open(DL / "api" / "ensembl_genes_locus.json"))
    (pd.DataFrame([dict(id=g["id"], name=g.get("external_name") or g["id"], start=int(g["start"]), end=int(g["end"]))
                   for g in genes]).sort_values("start").to_csv(RES / "locus_genes.tsv", sep="\t", index=False))

    # linkage and consequences
    ld = json.load(open(DL / "api" / f"ensembl_ld_{ANCHOR}_EUR.json"))
    r2 = {x["variation2"]: float(x["r2"]) for x in ld}
    r2[ANCHOR] = 1.0
    vep = json.load(open(DL / "api" / "ensembl_vep_ld.json"))
    # VEP called by rsID reports every allele in dbSNP; keep only the alleles seen at that position in the HMTB summary
    # statistics (CLSA, GCKD, and Knight CSF windows, which cover the whole LD block), so that rare extra alleles at a
    # site are not counted. A variant absent from all three keeps every allele and is flagged.
    seen = {}
    for acc in ("GCST90200258", "GCST90264354", "GCST90318154"):
        W = pd.read_csv(DL / "rows" / f"{acc}.tsv", sep="\t", comment="#", dtype=str)
        for r in W.itertuples():
            seen.setdefault(int(r.base_pair_location), set()).update({r.effect_allele, r.other_allele})
    vrows = []
    for v in vep:
        alle = seen.get(int(v["start"]))
        if alle is None:
            alle = set(v["allele_string"].split("/"))
            print(f"WARN {v['id']} at {v['start']} is not in the HMTB windows; all alleles kept", file=sys.stderr)
        canon = [t for t in v.get("transcript_consequences", []) if t.get("canonical") and t.get("variant_allele") in alle]
        cons = sorted({c for t in canon for c in t["consequence_terms"]})
        genes = sorted({t.get("gene_symbol", "") for t in canon})
        prot = sorted({f"{t.get('gene_symbol')}:{t.get('amino_acids', '')}" for t in canon
                       if set(t["consequence_terms"]) & PROTEIN_ALTERING})
        syn = sorted({f"{t.get('gene_symbol')}:{t.get('amino_acids', '')}{t.get('protein_start', '')}" for t in canon
                      if "synonymous_variant" in t["consequence_terms"]})
        vrows.append(dict(rsid=v["id"], pos=int(v["start"]), r2=r2.get(v["id"], np.nan),
                          alleles="/".join(sorted(alle)), genes=",".join(g for g in genes if g),
                          consequences=",".join(cons), protein_altering=";".join(prot), synonymous=";".join(syn)))
    V = pd.DataFrame(vrows).sort_values("pos").reset_index(drop=True)
    V.to_csv(RES / "ld_vep.tsv", sep="\t", index=False, float_format="%.6g")
    in_kyat3 = V.genes.str.contains("KYAT3")
    missing = sorted(set(r2) - set(V.rsid))   # LD partners with no VEP record (retired identifiers)
    if missing:
        print(f"WARN no VEP record for {missing}", file=sys.stderr)
    out["ld"] = dict(n_partners=len(r2) - 1, n_haplotype=len(r2), no_vep=missing, n_variants=int(len(V)), span_kb=float((V.pos.max() - V.pos.min()) / 1000),
                     n_in_kyat3=int(in_kyat3.sum()), n_protein_altering=int((V.protein_altering != "").sum()),
                     protein_altering=[x for x in V.protein_altering if x], synonymous=[x for x in V.synonymous if x],
                     genes_touched=sorted({g for x in V.genes for g in x.split(",") if g}),
                     r2_markers={rs: r2.get(rs) for rs in MARKERS})
    json.dump(out, open(RES / "gene.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
