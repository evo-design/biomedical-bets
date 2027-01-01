#!/usr/bin/env python3
"""Lead-event evidence: truncated ORF, GTEx usage by tissue, disease-tissue artefact checks, and living-tissue usage.
Leads: NIPBL intron 11 ALE (brain; Cornelia de Lange syndrome) and PKP2 intron 1 ALE (heart; arrhythmogenic
cardiomyopathy). Output: results/leads.json, results/lead_tissue_psi.tsv
"""
import glob, gzip, json
import numpy as np, pandas as pd, pyfaidx
from scipy import stats
from common import *

LEADS = {
    "NIPBL_i11_36996472": {"disease_tissues": ["Brain - Frontal Cortex (BA9)", "Brain - Cortex"], "living": ["brain_surgical", "neurons"]},
    "PKP2_i1_32894778": {"disease_tissues": ["Heart - Left Ventricle", "Heart - Atrial Appendage"], "living": ["heart_surgical", "ipsc_cm"]},
}
CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
k = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[k]; k += 1

models = load_models()
fa = pyfaidx.Fasta(HG38)
cand = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t").set_index("event")
sm = pd.read_csv(GTEX_SAMPLES, sep="\t", usecols=["rail_id", "SMTSD", "SMTSISCH", "SMRIN"], low_memory=False).set_index("rail_id")
tis = pd.read_csv(BIG / "tissue_psi.tsv", sep="\t")
liv = pd.read_csv(RES / "living_psi.tsv", sep="\t") if (RES / "living_psi.tsv").exists() else None

# srav3h run metadata saved by 07_living_tissue.py (study-title searches): library selection and disease label per run
lib_of, disease_of = {}, {}
for f in sorted(glob.glob(str(SNAP / "living" / "study_title_*.tsv"))):
    for ln in open(f).read().split("\n")[1:]:
        p = ln.split("\t")
        if len(p) > 30:
            rid = int(p[2])
            lib_of[rid] = p[19]
            for kv in p[25].split("|"):
                k_, _, v_ = kv.partition(";;")
                if k_.strip().lower() in ("disease", "cardiac disease", "condition"):
                    disease_of[rid] = v_.strip()
if not lib_of:
    raise SystemExit("no srav3h living-cohort metadata found under SNAP/living/")


def seq(c, s, e, st):
    x = str(fa[c][s - 1:e]).upper()
    return x if st == "+" else pyfaidx.complement(x)[::-1]


out, per_sample = {}, []
for ev, cfg in LEADS.items():
    r = cand.loc[ev]
    g = models[r.gene]
    ctid, can = canonical(g)
    st, c = can["strand"], can["chrom"]
    k = int(r.intron_k)
    # CDS bases in exons 1..k (5'->3'), then ALE sequence from X downstream
    cds_seq = ""
    for (s0, e0) in can["cds"]:
        # keep CDS segments in exons 1..k
        for j, (xs, xe) in enumerate(can["exons"][:k]):
            lo, hi = max(s0, xs), min(e0, xe)
            if lo <= hi:
                cds_seq += seq(c, lo, hi, st)
    X = int(r.acceptor_X)
    ale = seq(c, X, X + 3000, "+") if st == "+" else seq(c, X - 3000, X, "-")
    full = cds_seq + ale
    prot = ""
    for i in range(0, len(full) - 2, 3):
        aa = CODON.get(full[i:i + 3], "X")
        if aa == "*":
            break
        prot += aa
    can_cds_len = sum(e - s + 1 for s, e in can["cds"])
    canon_aa = can_cds_len // 3   # GENCODE CDS features exclude the stop codon
    up_aa = len(cds_seq) // 3
    d = {"gene": r.gene, "canonical_tx": ctid, "intron_k": k, "acceptor_X": X, "chrom": c, "strand": st,
         "canonical_protein_aa": int(canon_aa), "ale_protein_aa": len(prot), "ale_protein_aa_from_canonical": int(up_aa),
         "ale_novel_aa": int(len(prot) - up_aa), "ale_protein_frac_of_canonical": round(len(prot) / canon_aa, 3),
         "acceptor_context": seq(c, X - 20, X + 9, "+") if st == "+" else seq(c, X - 9, X + 20, "-"),
         "entry_reads": int(r.entry_reads), "exit_reads_window": int(r.exit_reads_window), "asym": round(float(r.asym), 1),
         "gtex_samples_with_entry": int(r.n_samples),
         "polyasite_id": r.polyasite_id, "polyasite_nprot": int(r.polyasite_nprot), "polyasite_dist": int(r.polyasite_dist),
         "polyasite_signal": r.polyasite_signal, "polyadb_dist": None if pd.isna(r.polyadb_dist) else int(r.polyadb_dist),
         "polyadb_pse": None if pd.isna(r.polyadb_pse) else float(r.polyadb_pse)}
    # disease-tissue artefact checks from per-sample GTEx data
    juncs = parse_snaptron(gzip.open(SNAP / "gtexv2" / f"{r.gene}.tsv.gz", "rt").read())
    jd = {(j["start"], j["end"]): j["samples"] for j in juncs}
    ent, cn = jd[(int(r.junc_start), int(r.junc_end))], jd[(int(r.can_s), int(r.can_e))]
    for t in cfg["disease_tissues"]:
        rids = sm.index[sm.SMTSD == t]
        ps = pd.DataFrame({"a": [ent.get(x, 0) for x in rids], "b": [cn.get(x, 0) for x in rids]}, index=rids)
        ps["isch"] = sm.loc[rids, "SMTSISCH"]; ps["rin"] = sm.loc[rids, "SMRIN"]
        pool = ps.a.sum() / (ps.a.sum() + ps.b.sum())
        ps10 = ps[ps.a + ps.b >= 10].copy(); ps10["psi"] = ps10.a / (ps10.a + ps10.b)
        per_sample.append(ps10[["isch", "rin", "a", "b"]].rename(columns={"a": "entry", "b": "canonical"})
                          .assign(event=ev, tissue=t)[["event", "tissue", "isch", "rin", "entry", "canonical"]])
        lq = ps[ps.isch <= ps.isch.quantile(0.25)]; hr = ps[ps.rin >= ps.rin.quantile(0.75)]
        ri = stats.spearmanr(ps10.psi, ps10.isch, nan_policy="omit"); rr = stats.spearmanr(ps10.psi, ps10.rin, nan_policy="omit")
        key = t.replace("Brain - ", "brain_").replace("Heart - ", "heart_").split(" (")[0].replace(" ", "_").lower()
        d[f"{key}_n_samples"] = int(len(ps)); d[f"{key}_n10"] = int(len(ps10))
        d[f"{key}_psi"] = round(float(pool), 3)
        d[f"{key}_median_sample_psi"] = round(float(ps10.psi.median()), 3)
        d[f"{key}_psi_lowisch_q"] = round(float(lq.a.sum() / (lq.a.sum() + lq.b.sum())), 3)
        d[f"{key}_psi_highrin_q"] = round(float(hr.a.sum() / (hr.a.sum() + hr.b.sum())), 3)
        d[f"{key}_rho_isch"] = round(float(ri.statistic), 3); d[f"{key}_p_isch"] = float(ri.pvalue)
        d[f"{key}_rho_rin"] = round(float(rr.statistic), 3); d[f"{key}_p_rin"] = float(rr.pvalue)
    if liv is not None:
        for coh in ["heart_surgical", "ipsc_cm", "brain_surgical", "neurons"]:
            x = liv[(liv.event == ev) & (liv.cohort == coh)]
            if len(x):
                x = x.iloc[0]
                d[f"living_{coh}_psi"] = None if pd.isna(x.psi) else round(float(x.psi), 3)
                d[f"living_{coh}_median_sample_psi"] = None if pd.isna(x.median_sample_psi) else round(float(x.median_sample_psi), 3)
                d[f"living_{coh}_n_samples10"] = int(x.n_samples10)
                d[f"living_{coh}_entry"] = int(x.entry); d[f"living_{coh}_canonical"] = int(x.canonical)
    # Tissue in which the census post-mortem filter (F6) was evaluated: the event's highest-usage GTEx tissue
    # (04_junction_census.py). Recorded so that the page can say where the lead passed it.
    tt = r.top_tissue
    trow = tis[(tis.event == ev) & (tis.tissue == tt)].iloc[0]
    rids = sm.index[sm.SMTSD == tt]
    n10 = int(sum(1 for x in rids if ent.get(x, 0) + cn.get(x, 0) >= 10))
    d["f6_tissue"] = tt
    d["f6_tissue_psi"] = round(float(r.top_psi), 3)
    d["f6_tissue_reads"] = int(trow.denom)            # entry + canonical reads pooled over the tissue
    d["f6_tissue_n_expr"] = int(trow.n_expr)          # samples with >= 5 reads
    d["f6_tissue_n10"] = n10                          # samples with >= 10 reads (needed for the correlations)
    d["f6_tissue_rho_isch_computed"] = bool(pd.notna(r.isch_rho))
    # per-study pooled usage in living cohorts (study heterogeneity)
    coh_def = json.load(open(RES / "living_cohorts.json"))
    for coh, studies in coh_def.items():
        jm = {(j["start"], j["end"]): j["samples"] for j in parse_snaptron(gzip.open(SNAP / "srav3h_living" / f"{r.gene}.{coh}.tsv.gz", "rt").read())}
        inc, cn2 = jm.get((int(r.junc_start), int(r.junc_end)), {}), jm.get((int(r.can_s), int(r.can_e)), {})
        for sname, rails in studies.items():
            a = sum(inc.get(x, 0) for x in rails); b = sum(cn2.get(x, 0) for x in rails)
            d[f"study_{coh}_{sname}"] = {"entry": int(a), "canonical": int(b), "psi": round(a / (a + b), 3) if a + b >= 50 else None}
        if coh != cfg["living"][0]:
            continue
        # Sensitivity of the lead's main living-tissue estimate: share of entry reads from
        # each study, leave-one-study-out pooled usage, library selection, and usage by disease group within studies.
        A = {s: sum(inc.get(x, 0) for x in rl) for s, rl in studies.items()}
        B = {s: sum(cn2.get(x, 0) for x in rl) for s, rl in studies.items()}
        tot_a, tot_b = sum(A.values()), sum(B.values())
        d[f"sens_{coh}_reads_total"] = int(tot_a + tot_b)
        d[f"sens_{coh}_runs"] = int(sum(len(v) for v in studies.values()))
        ps = {s: A[s] / (A[s] + B[s]) for s in studies if A[s] + B[s] >= 50}
        d[f"sens_{coh}_study_psi_min"] = round(min(ps.values()), 3)
        d[f"sens_{coh}_study_psi_max"] = round(max(ps.values()), 3)
        big = max(studies, key=lambda s: A[s])
        d[f"sens_{coh}_largest_study"] = big
        d[f"sens_{coh}_largest_study_entry_share"] = round(A[big] / tot_a, 3)
        d[f"sens_{coh}_largest_study_runs"] = len(studies[big])
        for s, rl in studies.items():
            la, lb = tot_a - A[s], tot_b - B[s]
            d[f"sens_{coh}_without_{s}"] = {"entry": int(la), "canonical": int(lb), "reads": int(la + lb),
                                            "psi": round(la / (la + lb), 4)}
            libs = sorted({lib_of.get(x, "NA") for x in rl})
            d[f"sens_{coh}_library_{s}"] = ";".join(libs)
            groups = {}
            for x in rl:
                groups.setdefault(disease_of.get(x, "not stated"), []).append(x)
            if len(groups) > 1:
                for gname_, gr in sorted(groups.items()):
                    ga = sum(inc.get(x, 0) for x in gr); gb = sum(cn2.get(x, 0) for x in gr)
                    key = gname_.split(";")[0].strip().replace(" ", "_").replace("-", "_").lower()
                    d[f"sens_{coh}_group_{s}_{key}"] = {"runs": len(gr), "entry": int(ga), "canonical": int(gb), "reads": int(ga + gb),
                                                         "psi": round(ga / (ga + gb), 3) if ga + gb >= 50 else None}
    out[ev] = d
    print(json.dumps(d, indent=1))
json.dump(out, open(RES / "leads.json", "w"), indent=1)
tis[tis.event.isin(LEADS)].to_csv(RES / "lead_tissue_psi.tsv", sep="\t", index=False)
# per-sample GTEx values (samples with >= 10 reads) in the disease tissues, read by the figure script (Fig. S1E)
pd.concat(per_sample).to_csv(RES / "lead_gtex_samples.tsv", sep="\t", index=False)
