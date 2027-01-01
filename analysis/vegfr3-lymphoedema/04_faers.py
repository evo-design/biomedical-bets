#!/usr/bin/env python3
"""Disproportionality of lymphatic adverse-event reports for VEGFR3-active kinase inhibitors in FAERS.

    python3 -I analysis/vegfr3-lymphoedema/04_faers.py

Reads the deduplicated FAERS tables written by 01_build_faers.py (${BB_DATA:-data}/vegfr3-lymphoedema/faers/) and
writes to analysis/vegfr3-lymphoedema/results/:
  faers_ror.tsv                 every reporting odds ratio (ROR) with 2x2 counts, expected count and 95% Wald CI
  faers_lenvatinib_indication.tsv  lenvatinib reports with a lymphatic term, by indication
  faers_pt_breakdown.tsv        lymphatic preferred terms among reports for each VEGFR3-active drug
  faers_drug_strings.tsv        the most frequent FAERS drug strings matched to each drug (matching check)
  faers_counts.json             case counts, outcome definitions and frame sizes

Definitions
- Exposure: the drug is named as primary or secondary suspect (role PS or SS). A drug row matches when any of the
  drug's names (generic or brand) starts a word in its active-ingredient field or its drug-name field (upper case),
  so that sirolimus does not match temsirolimus, nor apatinib lapatinib.
- Class frame: eleven VEGFR3-active drugs (V) against all other reports, and against kinase inhibitors without
  meaningful VEGFR3 activity (K, excluding cases with any V, positive-control or excluded drug).
- Lymphatic composite (A): preferred terms containing lymphoedema or lymphangiectasia, plus chylothorax, chylous
  ascites, chylopericardium, chyluria, lymphorrhoea and lymphocele. Chylothorax (B) alone. Lymphoedema terms alone.
- Indication-matched frame (M): nine oncology VEGFR3-active drugs whose own drug entry carries one of thirteen
  indication terms (kidney, liver, thyroid, colorectal and endometrial cancer, gastrointestinal stromal tumour,
  soft-tissue sarcoma), against all other cases in which a suspect drug carries one of those indications, excluding
  any case that names a VEGF-pathway, mTOR, BCR-ABL or RET-selective drug, cabozantinib, docetaxel or nintedanib in
  any role.
  Outcome L: lymphoedema, chylothorax, chylous, chyluria, lymphorrhoea and lymphangiectasia terms (not lymphocele,
  lymphadenopathy, lymphoma), with and without the two chylomicron laboratory terms. Any edema or effusion: terms
  containing oedema, edema, effusion, ascites or fluid retention, except named conditions that do not describe
  fluid (for example Beckwith-Wiedemann syndrome, lipoedema, myxoedema, primary effusion lymphoma).
  The exclusion applies to the comparator only: exposed reports are kept whatever else they name (for example
  everolimus given with lenvatinib), which works against finding an excess.
- Lenvatinib by indication: reports grouped by indication terms (of any drug in the report) that name a cancer
  (cancer, carcinoma, neoplasm, tumour, sarcoma, malignant, metastatic) and endometrial or uterine, thyroid, liver or
  hepatocellular, or kidney or renal; reports naming more than one group are mixed.
- ROR = (a/b)/(c/d) with a 95% Wald interval on the log scale; 0.5 is added to every cell only if a cell is zero.
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

F = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA / "vegfr3-lymphoedema" / "faers"  # optional: a test build
OUT = Path(__file__).resolve().parent / "results"

# ------------------------------------------------------------------ drugs (names matched as upper-case substrings)
V = {  # VEGFR3-active multikinase inhibitors
    "sunitinib": ["SUNITINIB", "SUTENT"], "sorafenib": ["SORAFENIB", "NEXAVAR"],
    "pazopanib": ["PAZOPANIB", "VOTRIENT"], "axitinib": ["AXITINIB", "INLYTA"],
    "lenvatinib": ["LENVATINIB", "LENVIMA", "KISPLYX"], "regorafenib": ["REGORAFENIB", "STIVARGA"],
    "nintedanib": ["NINTEDANIB", "OFEV", "VARGATEF"], "fruquintinib": ["FRUQUINTINIB", "FRUZAQLA", "ELUNATE"],
    "tivozanib": ["TIVOZANIB", "FOTIVDA"], "vandetanib": ["VANDETANIB", "CAPRELSA"],
    "cabozantinib": ["CABOZANTINIB", "CABOMETYX", "COMETRIQ"],
}
K = {  # kinase inhibitors without meaningful VEGFR3 activity
    "erlotinib": ["ERLOTINIB", "TARCEVA"], "gefitinib": ["GEFITINIB", "IRESSA"], "afatinib": ["AFATINIB", "GILOTRIF", "GIOTRIF"],
    "osimertinib": ["OSIMERTINIB", "TAGRISSO"], "lapatinib": ["LAPATINIB", "TYKERB", "TYVERB"],
    "crizotinib": ["CRIZOTINIB", "XALKORI"], "alectinib": ["ALECTINIB", "ALECENSA"], "brigatinib": ["BRIGATINIB", "ALUNBRIG"],
    "lorlatinib": ["LORLATINIB", "LORBRENA", "LORVIQUA"], "ibrutinib": ["IBRUTINIB", "IMBRUVICA"],
    "acalabrutinib": ["ACALABRUTINIB", "CALQUENCE"], "palbociclib": ["PALBOCICLIB", "IBRANCE"],
    "ribociclib": ["RIBOCICLIB", "KISQALI"], "abemaciclib": ["ABEMACICLIB", "VERZENIO"],
}
BREAST_K = ["palbociclib", "ribociclib", "abemaciclib", "lapatinib"]
P = {  # positive controls: labelled lymphoedema (mTOR inhibitors) or chylothorax (RET-selective inhibitors, dasatinib)
    "sirolimus": ["SIROLIMUS", "RAPAMUNE", "FYARRO", "HYFTOR", "RAPAMYCIN"],
    "everolimus": ["EVEROLIMUS", "AFINITOR", "ZORTRESS", "CERTICAN", "VOTUBIA"],
    "selpercatinib": ["SELPERCATINIB", "RETEVMO"], "pralsetinib": ["PRALSETINIB", "GAVRETO"],
    "dasatinib": ["DASATINIB", "SPRYCEL"],
}
X = {  # known oedema or effusion liabilities, kept out of comparators
    "imatinib": ["IMATINIB", "GLEEVEC", "GLIVEC"], "nilotinib": ["NILOTINIB", "TASIGNA"],
    "bosutinib": ["BOSUTINIB", "BOSULIF"], "ponatinib": ["PONATINIB", "ICLUSIG"],
    "temsirolimus": ["TEMSIROLIMUS", "TORISEL"], "bevacizumab": ["BEVACIZUMAB", "AVASTIN"],
    "ramucirumab": ["RAMUCIRUMAB", "CYRAMZA"], "aflibercept": ["AFLIBERCEPT", "ZALTRAP"],
    "apatinib": ["APATINIB", "RIVOCERANIB"], "anlotinib": ["ANLOTINIB"], "docetaxel": ["DOCETAXEL", "TAXOTERE"],
}
GROUP = {**{d: "V" for d in V}, **{d: "K" for d in K}, **{d: "P" for d in P}, **{d: "X" for d in X}}
NAMES = {**V, **K, **P, **X}
V_MATCHED = [d for d in V if d not in ("nintedanib", "cabozantinib")]  # oncology drugs used in the matched frame
M_EXCLUDE = ["bevacizumab", "ramucirumab", "aflibercept", "apatinib", "anlotinib", "sirolimus", "everolimus",
             "temsirolimus", "imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib", "cabozantinib",
             "docetaxel", "nintedanib", "selpercatinib", "pralsetinib"]
IND_M = {"renal cell carcinoma", "renal cancer", "metastatic renal cell carcinoma", "hepatocellular carcinoma",
         "hepatic cancer", "thyroid cancer", "medullary thyroid cancer", "gastrointestinal stromal tumour",
         "colorectal cancer", "colorectal cancer metastatic", "colon cancer", "soft tissue sarcoma", "endometrial cancer"}

# ------------------------------------------------------------------ outcomes (preferred terms, lower case)
CHYL = {"chylothorax", "chylous ascites", "chylopericardium"}
A_EXTRA = CHYL | {"chyluria", "lymphorrhoea", "lymphorrhea", "lymphocele"}
RE_LYMPHOEDEMA = re.compile(r"lymphoedema|lymphedema")
RE_A = re.compile(r"lymphoedema|lymphedema|lymphangiectasia")
RE_L = re.compile(r"lymphoedema|lymphedema|chylothorax|chylous|chylo|chyluria|lymphorrh|lymphangiectas")
RE_LX = re.compile(r"lymphocele|lymphadeno|lymphoma")
OEDEMA_CTX = {"oedema peripheral", "peripheral swelling", "oedema", "generalised oedema", "fluid retention"}
RE_OED = re.compile(r"oedema|edema|effusion|ascites|fluid retention")
OED_NOT = {"beckwith-wiedemann syndrome", "lichen myxoedematosus", "myxoedema", "myxoedema coma", "oral leukoedema",
           "scleroedema", "lipoedema", "pseudopapilloedema", "primary effusion lymphoma",
           "serum ascites albumin gradient"}  # contain the strings but do not describe fluid accumulation


def log(*a):
    print(*a, flush=True)


def ror(a, b, c, d):
    hal = min(a, b, c, d) == 0
    A, B, C, D = (a + .5, b + .5, c + .5, d + .5) if hal else (a, b, c, d)
    r = (A / B) / (C / D)
    se = math.sqrt(1 / A + 1 / B + 1 / C + 1 / D)
    return r, math.exp(math.log(r) - 1.96 * se), math.exp(math.log(r) + 1.96 * se), hal


def files(t):
    fs = sorted((F / t).glob("*.parquet"))
    if not fs:
        raise RuntimeError(f"no {t} tables under {F}; run 01_build_faers.py first")
    return fs


def main():
    OUT.mkdir(exist_ok=True)
    build = json.loads((F / "build_summary.json").read_text())
    cases = pq.read_table(F / "cases.parquet", columns=["caseid"]).column("caseid").to_numpy()
    N = len(cases)
    log(f"cases: {N:,}")
    C = {"N_cases": N, "build_total_skipped_rows": build["total_skipped_rows"],
         "build_raw_unique_caseids": build["raw_unique_caseids"], "build_deleted_present": build["deleted_caseids_present"]}
    qs = sorted(build["quarters"])
    C["design"] = {"quarters": len(qs), "first_quarter": qs[0], "last_quarter": qs[-1], "drugs_V": len(V),
                   "drugs_matched": len(V_MATCHED), "drugs_K": len(K), "drugs_K_breast": len(BREAST_K),
                   "indications_matched": len(IND_M), "n_controls": len(P)}

    # ---------------------------------------------------------------- indications
    ind_parts = []
    want = r"breast|endometri|uterine|uterus|thyroid|hepatocellular|liver|hepatic|renal|kidney"
    for f in files("indi"):
        t = pq.read_table(f)
        m = pc.or_(pc.match_substring_regex(t["indi_pt"], want), pc.is_in(t["indi_pt"], value_set=pa.array(sorted(IND_M))))
        ind_parts.append(t.filter(m).to_pandas())
    ind = pd.concat(ind_parts, ignore_index=True)
    log(f"indication rows kept: {len(ind):,}")
    breast_cases = set(ind.loc[ind.indi_pt.str.contains("breast", regex=False), "caseid"])
    m_ind = ind[ind.indi_pt.isin(IND_M)][["caseid", "indi_drug_seq"]].drop_duplicates()
    m_ind = m_ind.rename(columns={"indi_drug_seq": "drug_seq"})
    m_case_ids = pa.array(sorted(set(m_ind.caseid)), pa.int64())
    C["n_cases_breast_indication"] = len(breast_cases)

    # ---------------------------------------------------------------- drugs
    regs = {d: re.compile("|".join(r"\b" + t for t in toks)) for d, toks in NAMES.items()}
    cache = {}  # drug string -> tuple of matched drugs (each distinct string is matched once)
    rows, m_roles, strings = [], [], {}
    for f in files("drug"):
        t = pq.read_table(f, columns=["caseid", "drug_seq", "role_cod", "drugname", "prod_ai"])
        # roles of every drug entry in cases with a matched-frame indication
        mt = t.filter(pc.is_in(t["caseid"], value_set=m_case_ids)).select(["caseid", "drug_seq", "role_cod"])
        m_roles.append(mt.to_pandas())
        txt = pc.binary_join_element_wise(t["prod_ai"], t["drugname"], " | ")
        enc = pc.dictionary_encode(txt).combine_chunks()
        vals = enc.dictionary.to_pylist()
        for v in vals:
            if v not in cache:
                cache[v] = tuple(d for d, rg in regs.items() if rg.search(v or ""))
        codes = enc.indices.to_numpy(zero_copy_only=False)
        cid = t["caseid"].to_numpy()
        seq = t["drug_seq"].to_numpy(zero_copy_only=False)
        role = np.asarray(t["role_cod"].to_pylist(), dtype=object)
        by_drug = {}
        for i, v in enumerate(vals):
            for d in cache[v]:
                by_drug.setdefault(d, []).append(i)
        for d, hit in by_drug.items():
            sel = np.isin(codes, np.asarray(hit))
            if not sel.any():
                continue
            rows.append(pd.DataFrame({"caseid": cid[sel], "drug_seq": seq[sel], "role": role[sel], "drug": d}))
            for code, n in zip(*np.unique(codes[sel], return_counts=True)):
                strings[(d, vals[code])] = strings.get((d, vals[code]), 0) + int(n)
        log(f"{f.stem}: drug rows {t.num_rows:,}; distinct strings so far {len(cache):,}")
    drug = pd.concat(rows, ignore_index=True)
    m_roles = pd.concat(m_roles, ignore_index=True)
    drug["susp"] = drug.role.isin(["PS", "SS"])
    susp = {d: set(drug.loc[drug.susp & (drug.drug == d), "caseid"]) for d in NAMES}
    anyrole = {d: set(drug.loc[drug.drug == d, "caseid"]) for d in NAMES}
    st = pd.DataFrame([(d, GROUP[d], s, n) for (d, s), n in strings.items()], columns=["drug", "group", "string", "rows"])
    st = st.sort_values(["group", "drug", "rows", "string"], ascending=[True, True, False, True])
    st.groupby("drug", sort=False).head(12).to_csv(OUT / "faers_drug_strings.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- reactions
    rparts = []
    for f in files("reac"):
        t = pq.read_table(f)
        rparts.append(t.filter(pc.match_substring_regex(t["pt"], r"lymph|chyl|oedema|edema|effusion|ascites|fluid retention|swelling")).to_pandas())
    reac = pd.concat(rparts, ignore_index=True).drop_duplicates()
    pts = sorted(reac.pt.unique())

    def outcome(keep, name):
        sel = sorted(p_ for p_ in pts if keep(p_))
        cs = set(reac.loc[reac.pt.isin(sel), "caseid"])
        C[f"outcome_{name}_pts"] = sel
        C[f"outcome_{name}_cases"] = len(cs)
        log(f"outcome {name}: {len(cs):,} cases; {len(sel)} terms")
        return cs

    O = {
        "A": outcome(lambda s: bool(RE_A.search(s)) or s in A_EXTRA, "A"),
        "A_no_lymphocele": outcome(lambda s: bool(RE_A.search(s)) or s in A_EXTRA - {"lymphocele"}, "A_no_lymphocele"),
        "B": outcome(lambda s: s in CHYL, "B"),
        "lymphoedema_terms": outcome(lambda s: bool(RE_LYMPHOEDEMA.search(s)), "lymphoedema_terms"),
        "lymphoedema_pt": outcome(lambda s: s == "lymphoedema", "lymphoedema_pt"),
        "oedema_context": outcome(lambda s: s in OEDEMA_CTX, "oedema_context"),
        "oedema_peripheral": outcome(lambda s: s == "oedema peripheral", "oedema_peripheral"),
        "pleural_effusion": outcome(lambda s: s == "pleural effusion", "pleural_effusion"),
        "L": outcome(lambda s: bool(RE_L.search(s)) and not RE_LX.search(s), "L"),
        "L_no_chylomicron": outcome(lambda s: bool(RE_L.search(s)) and not RE_LX.search(s) and "chylomicron" not in s,
                                    "L_no_chylomicron"),
        "oedema_type": outcome(lambda s: bool(RE_OED.search(s)) and s not in OED_NOT, "oedema_type"),
    }
    out = []

    def add(analysis, exposure, comparator, oname, E, Cset=None, n_all=None, o_all=None):
        """Cset: comparator case set; or, for 'all other reports', n_all and o_all give totals."""
        oc = O[oname] if o_all is None else o_all
        a = len(E & oc)
        b = len(E) - a
        if Cset is not None:
            Cset = Cset - E
            c = len(Cset & oc)
            d = len(Cset) - c
        else:
            c = len(oc) - a
            d = (n_all - len(E)) - c
        r, lo, hi, hal = ror(a, b, c, d)
        out.append(dict(analysis=analysis, exposure=exposure, comparator=comparator, outcome=oname, n_exp=a + b, a=a,
                        n_comp=c + d, c=c, expected_a=(a + b) * c / (c + d), ROR=r, lo=lo, hi=hi, haldane=hal))

    Vset = set().union(*[susp[d] for d in V])
    Xset = set().union(*[susp[d] for d in X])
    Pset = set().union(*[susp[d] for d in P])
    Kset = set().union(*[susp[d] for d in K]) - Vset - Xset - Pset
    Knb = set().union(*[susp[d] for d in K if d not in BREAST_K]) - Vset - Xset - Pset
    C.update({"n_V": len(Vset), "n_K": len(Kset), "n_K_nonbreast": len(Knb)})
    C["n_exposed"] = {d: len(susp[d]) for d in NAMES}

    # class frame: pooled, per drug, controls
    for o in ["A", "A_no_lymphocele", "B", "lymphoedema_terms", "oedema_context", "pleural_effusion"]:
        add("class", "V_pooled", "all_other", o, Vset, n_all=N)
        add("class", "V_pooled", "K", o, Vset, Cset=Kset)
        add("class", "V_pooled", "K_nonbreast", o, Vset, Cset=Knb)
        add("class", "K_pooled", "all_other", o, Kset, n_all=N)
        add("class", "K_nonbreast_pooled", "all_other", o, Knb, n_all=N)
    for d in V:
        for o in ["A", "B", "lymphoedema_terms", "lymphoedema_pt", "oedema_context"]:
            add("per_drug", d, "all_other", o, susp[d], n_all=N)
    for d in P:
        for o in ["A", "B", "lymphoedema_terms", "lymphoedema_pt"]:
            add("control", d, "all_other", o, susp[d], n_all=N)
    # without reports that carry a breast indication (exposed and comparator)
    Vnb = Vset - breast_cases
    for o in ["A", "lymphoedema_terms"]:
        add("nonbreast", "V_pooled", "all_other_nonbreast", o, Vnb, n_all=N - len(breast_cases), o_all=O[o] - breast_cases)
    C["n_V_nonbreast"] = len(Vnb)

    # indication-matched frame
    m_rows = m_ind.merge(m_roles, on=["caseid", "drug_seq"], how="left")
    m_frame = set(m_rows.loc[m_rows.role_cod.isin(["PS", "SS"]), "caseid"])
    vm = drug[drug.susp & drug.drug.isin(V_MATCHED)][["caseid", "drug_seq", "drug"]].merge(m_ind, on=["caseid", "drug_seq"])
    v_m = set(vm.caseid)
    excl = set().union(*[anyrole[d] for d in V_MATCHED + M_EXCLUDE])
    comp_m = m_frame - excl
    C.update({"n_matched_frame": len(m_frame), "n_matched_V": len(v_m), "n_matched_comp": len(comp_m - v_m)})
    for o in ["L", "L_no_chylomicron", "lymphoedema_terms", "oedema_peripheral"]:
        add("matched", "V9_matched", "matched_comparator", o, v_m, Cset=comp_m)
    oe = O["oedema_type"]
    add("matched_given_oedema", "V9_matched", "matched_comparator", "L", v_m & oe, Cset=comp_m & oe)
    add("matched_given_oedema", "V9_matched", "matched_comparator", "L_no_chylomicron", v_m & oe, Cset=comp_m & oe)

    res = pd.DataFrame(out)
    res.to_csv(OUT / "faers_ror.tsv", sep="\t", index=False, float_format="%.6g")

    # lenvatinib by indication of any drug in the report
    L = susp["lenvatinib"]

    cancer = re.compile(r"cancer|carcinom|neoplasm|tumou?r|sarcoma|malignan|metasta")

    def cls(s):
        """Cancer named by an indication term; terms without a cancer word (hypothyroidism, hepatic cirrhosis,
        adrenal insufficiency, ...) are not classed."""
        if not cancer.search(s):
            return None
        if "endometri" in s or "uterine" in s or "uterus" in s:
            return "endometrial"
        if "thyroid" in s:
            return "thyroid"
        if "hepatocellular" in s or "liver" in s or "hepatic" in s:
            return "liver"
        if re.search(r"\brenal|kidney", s):
            return "kidney"
        return None

    li = ind[ind.caseid.isin(L)].copy()
    li["cls"] = li.indi_pt.map(cls)
    li = li.dropna(subset=["cls"])
    lc = li.groupby("caseid").cls.agg(lambda x: sorted(set(x))[0] if len(set(x)) == 1 else "mixed")
    lrows = []
    for c in ["endometrial", "thyroid", "kidney", "liver", "mixed"]:
        cs = set(lc[lc == c].index)
        lrows.append(dict(indication=c, reports=len(cs), with_A=len(cs & O["A"])))
    other = L - set(lc.index)
    lrows.append(dict(indication="other_or_none", reports=len(other), with_A=len(other & O["A"])))
    lt = pd.DataFrame(lrows)
    lt["per_10k"] = 1e4 * lt.with_A / lt.reports
    lt.to_csv(OUT / "faers_lenvatinib_indication.tsv", sep="\t", index=False, float_format="%.6g")
    C["background_A_per_10k"] = 1e4 * len(O["A"]) / N

    # lymphatic preferred terms among reports for each VEGFR3-active drug
    ra = reac[reac.pt.isin(C["outcome_A_pts"])]
    br = []
    for d in V:
        s = ra[ra.caseid.isin(susp[d])].groupby("pt").caseid.nunique()
        for p_, n in s.items():
            br.append(dict(drug=d, pt=p_, cases=int(n)))
    s = ra[ra.caseid.isin(Vset)].groupby("pt").caseid.nunique()
    for p_, n in s.items():
        br.append(dict(drug="V_pooled", pt=p_, cases=int(n)))
    pd.DataFrame(br).sort_values(["drug", "cases", "pt"], ascending=[True, False, True]).to_csv(
        OUT / "faers_pt_breakdown.tsv", sep="\t", index=False)

    (OUT / "faers_counts.json").write_text(json.dumps(C, indent=1, sort_keys=True) + "\n")
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        log(res.round(3).to_string())
        log(lt.to_string())
    log("done")


if __name__ == "__main__":
    main()
