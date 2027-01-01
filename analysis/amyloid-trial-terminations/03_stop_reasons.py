#!/usr/bin/env python3
"""Code the registry's free-text "why stopped" field of every terminated trial in the frame.

    python3 -I analysis/amyloid-trial-terminations/03_stop_reasons.py

Keyword rules assign one primary reason per terminated trial, by precedence:
  safety > efficacy or futility > another trial's result or a programme decision > business or sponsor decision
  > enrollment or operations > other > not stated
and a separate flag, cites_other, for a stated reason that refers to another trial or to a programme-level decision
(a cascade). The trial's own identifiers (its NCT number, sponsor study code, acronym, and secondary IDs) are removed
from the text before matching, so a reason that names the trial itself does not count as citing another trial. Negated safety phrases ("not based on safety concerns") are removed before matching. The class trials'
codes are compared with a reading of every class record (stop_reason_review.tsv, written by a large language model,
Claude Opus 5.5, Anthropic). The rules were developed on the same records, so agreement is a consistency check.
Writes results/stop_reasons.tsv and results/stop_reason_review_check.tsv.
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES  # noqa: E402

NEG_SAFETY = re.compile(r"(?:\bnot\b|\bno\b|\bunrelated\b|\bwithout\b)[^.;]{0,60}?\bsafety\b[^.;]{0,40}|"
                        r"safety profile remained unchanged|well tolerated", re.I)
SAFETY = re.compile(r"safety (?:issue|concern|signal|information|reason|finding)|adverse event|toxicit|\bliver\b|"
                    r"hepat|transaminase|neuropathy|clinical hold|benefit[- /]risk|risk[- /]benefit|\bdeath|"
                    r"side effect", re.I)
EFFICACY = re.compile(r"futil|lack of (?:efficacy|benefit|effect)|insufficient (?:efficacy|scientific evidence)|"
                      r"did ?n.?t (?:meet|demonstrate|show)|not (?:likely|expected) to meet|unlikely (?:to|that)|"
                      r"no (?:evidence of )?(?:potential )?(?:clinical |survival )?(?:benefit|efficacy|tendency|"
                      r"treatment effect)|failed to (?:show|meet|demonstrate)|did not meet|not meet (?:its|the|any)|"
                      r"negative results?|low likelihood|meaningful (?:benefit|treatment effect)|showed no|"
                      r"unsuccessful|level of benefit|not support study endpoints|no significant difference|"
                      r"interim analysis (?:indicated|showed)|not have power|study outcomes", re.I)
OTHER_TRIAL = re.compile(r"\b(?:parent|core|feeder|lead-in|pivotal|phase 3|phase iii|other|another|prior|previous|"
                         r"initial|first|main|companion|placebo-controlled parent) (?:study|studies|trial|trials)\b|"
                         r"\bgraduate\b|rollover study|open label extension for|"
                         r"program(?:me)? (?:was |has been )?(?:discontinued|terminated|stopped)|"
                         r"(?:terminat|discontinu)\w* (?:of )?(?:the )?(?:clinical )?(?:development|program)|"
                         r"(?:development|program)\w* (?:of \S+ )?(?:has )?(?:ceased|discontinued)|"
                         r"discontinued the development|status of the drug program|stop the development|"
                         r"terminate development|overall development program", re.I)
# trial codes and registry numbers, matched case-sensitively
OTHER_TRIAL_CODE = re.compile(r"\bNCT ?O?\d{6,8}|\bEMERGE\b|\bENGAGE\b|\b(?:[Ss]tudy|[Tt]rial) [A-Z][A-Z0-9-]{4,}|"
                              r"\b[A-Z][A-Z0-9]{1,}-[A-Z0-9-]{3,} (?:study|trial)|\b[A-Z]{2}\d{5} study|"
                              r"\bmain [A-Z]{3,} study|results (?:of|from) (?:phase (?:\d|I+) )?[A-Z]{3,}[A-Z0-9-]*")
BUSINESS = re.compile(r"business|sponsor|company|corporate|strateg|portfolio|commercial|financ|\bfund|budget|"
                      r"acqui|merger|priorit|licens|resource|administrative|restructur|not being pursued|"
                      r"withdrew support", re.I)
ENROLL = re.compile(r"recruit|enrol|accrual|covid|pandemic|logistic|supply|stability|production|compliance|"
                    r"\birb\b|not enough subjects|target number|design|left |subjects|patients recruited", re.I)
ORDER = ["safety", "efficacy", "other_trial", "business", "enrollment", "other", "not_stated"]
LABEL = {"safety": "Safety", "efficacy": "Efficacy or futility",
         "other_trial": "Another trial or programme decision", "business": "Business or sponsor decision",
         "enrollment": "Enrollment or operations", "other": "Other", "not_stated": "Not stated"}


def strip_own(s, own_ids):
    """Remove the trial's own identifiers from its stop reason."""
    for i in sorted((x for x in str(own_ids).split("|") if len(x) >= 3), key=len, reverse=True):
        s = re.sub(rf"(?<![A-Za-z0-9-]){re.escape(i)}(?![A-Za-z0-9])", " ", s)
    return s


def code(text, own_ids=""):
    s = "" if pd.isna(text) else str(text).strip()
    if not s:
        return "not_stated", False
    if own_ids and not pd.isna(own_ids):
        s = strip_own(s, own_ids)
    s_pos = NEG_SAFETY.sub(" ", s)
    cites = bool(OTHER_TRIAL.search(s) or OTHER_TRIAL_CODE.search(s))
    if SAFETY.search(s_pos):
        return "safety", cites
    if EFFICACY.search(s):
        return "efficacy", cites
    if cites:
        return "other_trial", cites
    if BUSINESS.search(s):
        return "business", cites
    if ENROLL.search(s):
        return "enrollment", cites
    return "other", cites


def main():
    f = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
    t = f[f.term == 1].copy()
    out = [code(w, o) for w, o in zip(t.why_stopped, t.own_ids)]
    t["stop_reason"] = [o[0] for o in out]
    t["cites_other"] = [o[1] for o in out]
    t[["nct_id", "stop_reason", "cites_other", "why_stopped"]].sort_values("nct_id").to_csv(
        RES / "stop_reasons.tsv", sep="\t", index=False)
    g = t[t.in_frame]
    print(pd.crosstab(g.stop_reason, g.AS.map({1: "AB mAb + secretase", 0: "other"})).to_string())
    # agreement with the language-model reading of the class records
    rev = pd.read_csv(A / "stop_reason_review.tsv", sep="\t")
    m = rev.merge(t[["nct_id", "stop_reason", "cites_other"]], on="nct_id", how="left", validate="one_to_one")
    if m.stop_reason.isna().any():
        raise RuntimeError(f"reviewed trials missing from the coded set: {m[m.stop_reason.isna()].nct_id.tolist()}")
    cls_terms = set(g[g.AS == 1].nct_id)
    if cls_terms != set(rev.nct_id):
        raise RuntimeError(f"class terminations not in the model reading: {sorted(cls_terms - set(rev.nct_id))}; "
                           f"reviewed trials that are not class terminations: {sorted(set(rev.nct_id) - cls_terms)}")
    m["agree_reason"] = m.stop_reason == m.hand_reason
    m["agree_cites"] = m.cites_other == m.hand_cites_other
    m.sort_values("nct_id").to_csv(RES / "stop_reason_review_check.tsv", sep="\t", index=False)
    print(f"model reading vs keyword rules: reason agrees {int(m.agree_reason.sum())}/{len(m)}, "
          f"cascade flag agrees {int(m.agree_cites.sum())}/{len(m)}")
    for r in m[~(m.agree_reason & m.agree_cites)].itertuples():
        print(f"  disagreement {r.nct_id}: rules {r.stop_reason}/{r.cites_other}, model {r.hand_reason}/"
              f"{r.hand_cites_other}")


if __name__ == "__main__":
    main()
