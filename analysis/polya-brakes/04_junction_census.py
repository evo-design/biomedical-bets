#!/usr/bin/env python3
"""One-sided junction census in GTEx v8 (Snaptron gtexv2) for ClinGen HI=3 genes.

For each canonical intron with >=25% of the CDS downstream, every junction that leaves the canonical donor and lands on
an acceptor X inside the same intron is an 'entry' junction.
  PAS support   nearest PolyASite 2.0 cluster (preferring clusters seen by >=2 protocols) or PolyA_DB v3 site on the
                same strand, downstream of X within 5 kb and before the canonical acceptor.
  exit reads    junction reads whose donor lies between X and the PAS (+50 nt), i.e. inside the putative terminal exon
                (2 kb window if no PAS). Whole-intron exits are also recorded.
  usage (PSI)   entry / (entry + canonical junction reads), pooled per GTEx tissue (SMTSD). The top tissue is chosen
                among tissues with >=20 samples with >=5 reads and >=200 reads in total, excluding testis and all GTEx
                'Cells -' entries (fibroblasts and EBV lymphocytes are reported separately as living-cell references).
  Alu           RepeatMasker Alu overlapping X +/- 25 nt.
  ischaemia     Spearman correlation of per-sample PSI (>=10 reads) with SMTSISCH in the top tissue, and pooled PSI in
                the lowest-ischaemia quartile of that tissue.
  RNA quality   the same for RIN (SMRIN): Spearman rho and pooled PSI in the highest-RIN quartile of the top tissue.
                (Short ALE transcripts place their junction near the poly(A) tail, so 3' bias in degraded, poly(A)-selected
                RNA inflates apparent ALE usage.)
Output: results/junction_candidates.tsv (entry junctions seen in >=20 samples) and BIG/tissue_psi.tsv.
Usage: 04_junction_census.py [GENE ...]   (genes given -> test mode, prints and exits)
"""
import gzip, json, sys
import numpy as np, pandas as pd
from scipy import stats
from common import *

MIN_SAMPLES = 20
WIN = 5000
EXCL = ("Testis", "Cells - Cultured fibroblasts", "Cells - EBV-transformed lymphocytes")
models = load_models()
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
genes = hi3.loc[hi3.canonical_protein_coding, "gene"].tolist()
extra = [g for g in ["KCNH2", "OPA1", "CSTF3", "PCF11", "FLT1", "CALCA", "MGA", "DICER1", "FOXN3", "CARD11", "CHST11",
                     "SRSF2", "SRSF3", "SRSF6", "SRSF7", "TRA2B"] if g not in genes]
iso = pd.read_csv(RES / "gencode_ipa_ale_isoforms.tsv", sep="\t")
ale_starts = {(r.gene, r.last_exon_start if r.strand == "+" else r.last_exon_end) for r in iso.itertuples() if r.kind == "spliced_ALE"}
pe = pd.read_csv(RES / "gencode_poison_exons.tsv", sep="\t")
pe_accs = {(r.gene, r.pe_acceptor) for r in pe.itertuples()}

sm = pd.read_csv(GTEX_SAMPLES, sep="\t", usecols=["rail_id", "SMTS", "SMTSD", "SMTSISCH", "SMRIN", "DTHHRDY"], low_memory=False)
sm = sm.set_index("rail_id")
tissue_of = sm["SMTSD"].to_dict()
isch_of = sm["SMTSISCH"].to_dict()
rin_of = sm["SMRIN"].to_dict()
lowq, highrin = set(), set()
for t, g in sm.groupby("SMTSD"):
    thr = g["SMTSISCH"].quantile(0.25)
    lowq |= set(g.index[g["SMTSISCH"] <= thr])
    thr2 = g["SMRIN"].quantile(0.75)
    highrin |= set(g.index[g["SMRIN"] >= thr2])

pas = load_polyasite(); pidx = IntervalIndex(pas)
pdb = lift_polyadb(); didx = IntervalIndex(pdb)
alu = load_alu()

TEST = sys.argv[1:]
rows, tis_rows = [], []
for gname in (TEST or genes + extra):
    f = SNAP / "gtexv2" / f"{gname}.tsv.gz"
    if not f.exists():
        print(f"WARNING: missing gtexv2 file for {gname}", flush=True)
        continue
    juncs = parse_snaptron(gzip.open(f, "rt").read())
    if not juncs:
        print(f"WARNING: no junctions for {gname}", flush=True)
        continue
    jd = {(j["start"], j["end"]): j for j in juncs}
    ctid, can = canonical(models[gname])
    st, c = can["strand"], can["chrom"]
    introns = canonical_introns(can)
    for it in introns:
        if it["lost_frac"] < 0.25:
            continue
        s, e = it["s"], it["e"]
        canj = jd.get((s, e))
        can_samples = canj["samples"] if canj else {}
        for j in juncs:
            if st == "+":
                if not (j["start"] == s and s + 50 < j["end"] < e - 50):
                    continue
                X = j["end"] + 1
                acc_motif = j["rm"].upper(); acc_ok = acc_motif in ("AG", "AC")
                pas_lo, pas_hi = X, min(X + WIN, e)
                dist_to_acc = e - X
            else:
                if not (j["end"] == e and s + 50 < j["start"] < e - 50):
                    continue
                X = j["start"] - 1
                acc_motif = j["lm"].upper(); acc_ok = acc_motif in ("CT", "GT")
                pas_lo, pas_hi = max(X - WIN, s), X
                dist_to_acc = X - s
            ent = j["samples"]
            if len(ent) < MIN_SAMPLES:
                continue
            # PAS support downstream of X within the intron
            q = pidx.query(c, st, pas_lo, pas_hi)
            q2 = didx.query(c, st, pas_lo, pas_hi)
            best = None
            if q is not None and len(q):
                q = q.assign(dist=(q["pos"] - X).abs())
                strong = q[q.n_protocols >= 2]
                best = (strong if len(strong) else q).sort_values("dist").iloc[0]
            pdb_best = None
            if q2 is not None and len(q2):
                q2 = q2.assign(dist=(q2["pos"] - X).abs())
                pdb_best = q2.sort_values("dist").iloc[0]
            if best is not None:
                pas_pos = int(best["pos"])
            elif pdb_best is not None:
                pas_pos = int(pdb_best["pos"])
            else:
                pas_pos = X + 2000 if st == "+" else X - 2000
            if st == "+":
                ex_w = [k for k in juncs if X < k["start"] <= pas_pos + 50]
                ex_i = [k for k in juncs if X < k["start"] < e]
            else:
                ex_w = [k for k in juncs if pas_pos - 50 <= k["end"] < X]
                ex_i = [k for k in juncs if s < k["end"] < X]
            entry_total = sum(ent.values())
            exit_w = sum(sum(k["samples"].values()) for k in ex_w)
            exit_i = sum(sum(k["samples"].values()) for k in ex_i)
            # per-tissue pooled PSI
            tsum, per_sample = {}, []
            for rid in set(ent) | set(can_samples):
                t = tissue_of.get(rid)
                if t is None:
                    continue
                a, b = ent.get(rid, 0), can_samples.get(rid, 0)
                d = tsum.setdefault(t, [0, 0, 0])
                d[0] += a; d[1] += a + b
                if a + b >= 5:
                    d[2] += 1
                per_sample.append((rid, t, a, b))
            tpsi = {t: (v[0] / v[1] if v[1] else np.nan, v[1], v[2]) for t, v in tsum.items()}
            ok_t = {t: v for t, v in tpsi.items() if v[2] >= MIN_SAMPLES and v[1] >= 200 and not t.startswith("Cells") and t != "Testis"}
            if ok_t:
                top_t = max(ok_t, key=lambda t: ok_t[t][0]); top_psi = ok_t[top_t][0]
            else:
                top_t, top_psi = None, np.nan
            rho = pval = lowq_psi = rrho = rpval = hirin_psi = np.nan
            if top_t is not None:
                ps = pd.DataFrame([x for x in per_sample if x[1] == top_t and x[2] + x[3] >= 10], columns=["rid", "t", "a", "b"])
                if len(ps) >= MIN_SAMPLES:
                    ps["psi"] = ps.a / (ps.a + ps.b)
                    ps["isch"] = ps.rid.map(isch_of)
                    ps2 = ps.dropna(subset=["isch"])
                    if len(ps2) >= MIN_SAMPLES and ps2.psi.nunique() > 1:
                        rho, pval = stats.spearmanr(ps2.psi, ps2.isch)
                    ps["rin"] = ps.rid.map(rin_of)
                    ps3 = ps.dropna(subset=["rin"])
                    if len(ps3) >= MIN_SAMPLES and ps3.psi.nunique() > 1:
                        rrho, rpval = stats.spearmanr(ps3.psi, ps3.rin)
                low = [x for x in per_sample if x[1] == top_t and x[0] in lowq]
                la, lb = sum(x[2] for x in low), sum(x[2] + x[3] for x in low)
                lowq_psi = la / lb if lb >= 100 else np.nan
                hi = [x for x in per_sample if x[1] == top_t and x[0] in highrin]
                ha, hb = sum(x[2] for x in hi), sum(x[2] + x[3] for x in hi)
                hirin_psi = ha / hb if hb >= 100 else np.nan

            def tp(name):
                v = tpsi.get(name)
                return (v[0] if v and v[1] >= 200 else np.nan)
            rows.append({
                "gene": gname, "chrom": c, "strand": st, "intron_k": it["k"], "n_introns": len(introns),
                "lost_frac": round(it["lost_frac"], 3), "can_s": s, "can_e": e, "junc_start": j["start"], "junc_end": j["end"],
                "acceptor_X": X, "dist_to_can_acceptor": dist_to_acc, "acc_motif": acc_motif, "acc_canonical": acc_ok,
                "snaptron_annotated": j["annotated"], "gencode_ALE_start": (gname, X) in ale_starts,
                "gencode_PE_acceptor": (gname, X) in pe_accs,
                "n_samples": len(ent), "entry_reads": entry_total, "exit_reads_window": exit_w, "exit_reads_intron": exit_i,
                "asym": entry_total / (exit_w + 1), "asym_intron": entry_total / (exit_i + 1),
                "canonical_reads": sum(can_samples.values()),
                "top_tissue": top_t, "top_psi": top_psi, "lowq_psi": lowq_psi, "isch_rho": rho, "isch_p": pval,
                "highrin_psi": hirin_psi, "rin_rho": rrho, "rin_p": rpval,
                "psi_testis": tp("Testis"), "psi_fibroblast": tp("Cells - Cultured fibroblasts"),
                "psi_lcl": tp("Cells - EBV-transformed lymphocytes"),
                "polyasite_hit": best is not None, "polyasite_id": None if best is None else best["id"],
                "polyasite_nprot": None if best is None else int(best["n_protocols"]),
                "polyasite_dist": None if best is None else int(best["dist"]),
                "polyasite_signal": None if best is None else str(best["signals"])[:80],
                "polyadb_hit": pdb_best is not None,
                "polyadb_dist": None if pdb_best is None else int(pdb_best["dist"]),
                "polyadb_pse": None if pdb_best is None else float(pdb_best["PSE_num"]),
                "pas_pos": pas_pos,
                "alu_acceptor": overlaps_alu(alu, c, X - 25, X + 25),
                "alu_pas": overlaps_alu(alu, c, pas_pos - 25, pas_pos + 25) if (best is not None or pdb_best is not None) else None,
            })
            eid = f"{gname}_i{it['k']}_{X}"
            for t, v in tpsi.items():
                tis_rows.append({"event": eid, "tissue": t, "psi": v[0], "denom": v[1], "n_expr": v[2]})
    print(f"{gname}: {sum(1 for r in rows if r['gene']==gname)} entry junctions", flush=True)

df = pd.DataFrame(rows)
df["event"] = df.gene + "_i" + df.intron_k.astype(str) + "_" + df.acceptor_X.astype(str)
if TEST:
    cols = ["event", "acc_motif", "gencode_ALE_start", "gencode_PE_acceptor", "n_samples", "entry_reads", "exit_reads_window",
            "exit_reads_intron", "asym", "dist_to_can_acceptor", "top_tissue", "top_psi", "lowq_psi", "isch_rho", "psi_testis",
            "psi_fibroblast", "polyasite_nprot", "polyasite_dist", "polyadb_dist", "alu_acceptor"]
    print(df.sort_values("entry_reads", ascending=False)[cols].head(30).to_string())
    sys.exit(0)
df.to_csv(RES / "junction_candidates.tsv", sep="\t", index=False)
pd.DataFrame(tis_rows).to_csv(BIG / "tissue_psi.tsv", sep="\t", index=False)
print(f"{len(df)} entry junctions in {df.gene.nunique()} genes")
