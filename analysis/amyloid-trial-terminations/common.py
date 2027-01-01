"""Shared paths, keyword rules and statistics for the amyloid-trial-terminations analysis."""
import re
import sys
from pathlib import Path

import numpy as np
from statsmodels.stats.contingency_tables import StratifiedTable

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "amyloid-trial-terminations"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
RAW = DATA / SLUG / "ctgov"
# a trial found by several condition queries is assigned to the first group in this order
DISEASES = ["ALS", "Huntingtons", "Alzheimers", "Parkinsons", "Genetic_Epilepsy_Neurogenetic"]

# ---- drug classes: keyword rules on brief title, official title and intervention names (lower case) ----
CLASS_RX = {
    "AB_mAb": r"aducanumab|biib037|lecanemab|ban2401|ban-2401|donanemab|ly3002813|gantenerumab|ro4909832|rg1450|"
              r"solanezumab|ly2062430|crenezumab|rg7412|mabt5102a|bapineuzumab|aab-001|aab-003|ponezumab|"
              r"pf-04360365|gsk933776|remternetug|ly3372993|trontinemab|rg6102|ro7126209|sabirnetug|acu193|"
              r"lu ab86|lu-ab86|bi 1034020|sar228810|medi1814|abbv-916|"
              r"anti-amyloid (?:beta )?(?:monoclonal )?antibod|anti-a(?:β|beta) (?:monoclonal )?antibod",
    "AB_vaccine": r"an-?1792|acc-001|vanutide|cad106|amilomotide|ub-311|abvac40|aci-24|affitope ad02|\bad02\b|v950|"
                  r"lu af20513",
    "AB_secretase": r"verubecestat|mk-8931|lanabecestat|azd3293|ly3314814|atabecestat|jnj-54861911|elenbecestat|"
                    r"e2609|umibecestat|cnp520|ly2886721|ly3202626|semagacestat|ly450139|avagacestat|bms-708163|"
                    r"begacestat|gsi-953|pf-06751979|rg7129|tarenflurbil|flurizan|r-flurbiprofen|chf5074|evp-0962|"
                    r"bace(?:1)? inhibitor|beta-secretase|γ-secretase|gamma[- ]secretase",
    "AB_other": r"tramiprosate|alzhemed|alz-801|valiltramiprosate|scyllo-inositol|elnd005|azd-103|pbt2|clioquinol|"
                r"posiphen|buntanetap|ann401",
    "tau": r"semorinemab|ro7105705|gosuranemab|biib092|tilavonemab|abbv-8e12|c2n-8e12|zagotenemab|ly3303560|"
           r"bepranemab|ucb0107|e2814|etalanetug|posdinemab|jnj-63733657|biib076|pnt001|aadvac1|aci-35|jnj-64042056|"
           r"biib080|bms-986446|lmtm|trx0237|leuco-methylthioninium|methylthioninium|rember|tideglusib|davunetide|"
           r"al-108|tpi-287|asn120290|ly3372689|ceperognastat|anti-tau|tau antibod|tau aggregation inhibitor",
    "synuclein": r"prasinezumab|prx002|ro7046015|cinpanemab|biib054|medi1341|tak-341|lu af82422|amlenetug|ub-312|"
                 r"pd01a|pd03a|affitope pd|aci-7104|minzasolmin|ucb0599|npt200-11|anle138b|biib101|ion464|"
                 r"anti-(?:alpha|α)-synuclein|(?:alpha|α)-synuclein antibod",
}
# assignment order when a record matches several classes: later wins
CLASS_ORDER = ["synuclein", "tau", "AB_other", "AB_vaccine", "AB_secretase", "AB_mAb"]
CLASS_LABEL = {"AB_mAb": "Aβ antibodies", "AB_secretase": "BACE/γ-secretase inhibitors", "AB_vaccine": "Aβ vaccines",
               "AB_other": "Other Aβ-directed", "tau": "Tau-directed", "synuclein": "α-Synuclein-directed"}

TRACER = (r"florbetapir|florbetaben|flutemetamol|flortaucipir|av-?45\b|av-?1451|mk-?6240|pi-?2620|nav4694|\bpib\b|"
          r"\[18f\]|18f-|f-18|radiotracer|\btracer\b|positron emission|\bpet (?:imaging|scan)|diagnostic")
AMYLOIDOSIS = (r"transthyretin|\bttr\b|tafamidis|patisiran|inotersen|vutrisiran|eplontersen|diflunisal|al amyloidosis|"
               r"light[- ]chain|myeloma|familial amyloid|amyloid polyneuropathy|cardiomyopathy")
SOC = re.compile(
    r"\b(levodopa|carbidopa|benserazide|pramipexole|ropinirole|rotigotine|apomorphine|rasagiline|selegiline|"
    r"safinamide|entacapone|opicapone|tolcapone|amantadine|istradefylline|pimavanserin|donepezil|rivastigmine|"
    r"galantamine|memantine|brexpiprazole|risperidone|quetiapine|olanzapine|botulinum|droxidopa|tetrabenazine|"
    r"deutetrabenazine|valbenazine|riluzole|edaravone|cannabidiol|clobazam|valproate|levetiracetam|topiramate|"
    r"lamotrigine|gabapentin|pregabalin|zolpidem|melatonin)\b", re.I)
SYMPT = (r"agitation|psychosis|psychotic|depress|apathy|sleep|insomnia|\bpain\b|dyskinesia|\boff\b|off[- ]episode|"
         r"off[- ]period|constipation|orthostatic|sialorrh|drooling|cramp|spasticity|anxiety|hallucinat|delirium|"
         r"fatigue|pseudobulbar|nocturia|freezing of gait|tremor|chorea|aggression|cognitive enhanc|symptomatic")
EXT = r"extension|long[- ]term|open[- ]label|follow[- ]up|\bole\b|rollover|continuation"

# a trial counts as on-disease when its conditions or titles name its disease group (the registry's condition search
# expands synonyms, so a query can return trials of other diseases, for example cancer trials of PD-1 antibodies
# for "Parkinson Disease")
DISEASE_RX = {
    "Alzheimers": r"alzheimer|dementia|cognitive|memory|amyloid",
    "Parkinsons": r"parkinson|lewy|synuclein|dyskinesia|multiple system atrophy",
    "ALS": r"amyotrophic|\bals\b|motor neuron|lou gehrig",
    "Huntingtons": r"huntington|chorea",
    "Genetic_Epilepsy_Neurogenetic": r"dravet|scn1a|kcnq2|tuberous|angelman|cdkl5|spinal muscular|\bsma\b|epilep|"
                                     r"seizure|lennox",
}
# sensitivity vocabulary: two spellings of secretase-directed drugs that the main rules miss
# (MPC-7869 is tarenflurbil; CHF 5074 written with a space)
SECRETASE_EXTRA = r"mpc-?7869|chf 5074"

# programme key: aliases of one drug merged
ALIAS = {"biib037": "aducanumab", "ban2401": "lecanemab", "ban-2401": "lecanemab", "ly3002813": "donanemab",
         "ro4909832": "gantenerumab", "rg1450": "gantenerumab", "ly2062430": "solanezumab", "rg7412": "crenezumab",
         "mabt5102a": "crenezumab", "aab-001": "bapineuzumab", "pf-04360365": "ponezumab",
         "ly3372993": "remternetug", "rg6102": "trontinemab", "ro7126209": "trontinemab", "acu193": "sabirnetug",
         "an1792": "an-1792", "vanutide": "acc-001", "mk-8931": "verubecestat", "azd3293": "lanabecestat",
         "ly3314814": "lanabecestat", "jnj-54861911": "atabecestat", "e2609": "elenbecestat", "cnp520": "umibecestat",
         "ly450139": "semagacestat", "bms-708163": "avagacestat", "flurizan": "tarenflurbil",
         "r-flurbiprofen": "tarenflurbil", "alzhemed": "tramiprosate", "alz-801": "valiltramiprosate",
         "azd-103": "elnd005", "scyllo-inositol": "elnd005", "ro7105705": "semorinemab", "biib092": "gosuranemab",
         "abbv-8e12": "tilavonemab", "c2n-8e12": "tilavonemab", "ly3303560": "zagotenemab", "ucb0107": "bepranemab",
         "jnj-63733657": "posdinemab", "trx0237": "lmtm", "leuco-methylthioninium": "lmtm",
         "methylthioninium": "lmtm", "rember": "lmtm", "al-108": "davunetide", "asn120290": "ceperognastat",
         "ly3372689": "ceperognastat", "prx002": "prasinezumab", "ro7046015": "prasinezumab", "biib054": "cinpanemab",
         "ucb0599": "minzasolmin", "lu af82422": "amlenetug", "mpc-7869": "tarenflurbil", "mpc7869": "tarenflurbil",
         "chf 5074": "chf5074"}
# a combination trial whose first keyword match is the partner drug, assigned to the programme it tested
PROGRAMME_OVERRIDE = {"NCT02565511": "umibecestat"}  # CAD106 and umibecestat, the umibecestat arm decided the stop


def mh(df, grp, strata=("disease", "phase"), outcome="term"):
    """Mantel-Haenszel odds ratio of outcome for grp==1 against grp==0, stratified; strata without both groups and
    both outcomes are skipped (they carry no information). Returns dict with counts, OR, 95% CI, p (corrected)."""
    tabs = []
    for _, g in df.groupby(list(strata)):
        a = int(((g[grp] == 1) & (g[outcome] == 1)).sum())
        b = int(((g[grp] == 1) & (g[outcome] == 0)).sum())
        c = int(((g[grp] == 0) & (g[outcome] == 1)).sum())
        e = int(((g[grp] == 0) & (g[outcome] == 0)).sum())
        if (a + b) and (c + e) and (a + c) and (b + e):
            tabs.append(np.array([[a, b], [c, e]], float))
    out = dict(ev1=int(df.loc[df[grp] == 1, outcome].sum()), n1=int((df[grp] == 1).sum()),
               ev0=int(df.loc[df[grp] == 0, outcome].sum()), n0=int((df[grp] == 0).sum()),
               n_strata=len(tabs))
    if not tabs:
        out.update(mh_or=np.nan, lo=np.nan, hi=np.nan, p=np.nan)
        return out
    st = StratifiedTable(tabs)
    lo, hi = st.oddsratio_pooled_confint()
    out.update(mh_or=float(st.oddsratio_pooled), lo=float(lo), hi=float(hi),
               p=float(st.test_null_odds(correction=True).pvalue))
    return out


def mh_from_tables(tabs):
    """Point MH odds ratio from an (n_strata, 4) array of a, b, c, d counts (fast path for resampling)."""
    a, b, c, d = tabs[:, 0], tabs[:, 1], tabs[:, 2], tabs[:, 3]
    n = a + b + c + d
    ok = ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
    num = (a * d / np.where(n > 0, n, 1))[ok].sum()
    den = (b * c / np.where(n > 0, n, 1))[ok].sum()
    return num / den if den > 0 else np.nan
