"""Homozygous predicted loss-of-function carriers of DSC3 in gnomAD v4.1, and where each truncation falls relative to
the last exon-exon junction (nonsense-mediated decay, NMD).

    python3 -I analysis/dsc3-preimplantation-lethality/02_gnomad.py

Variants counted: high-confidence LOFTEE calls (lof == "HC") on the MANE Select transcript (ENST00000360428), with no
LOFTEE flags, no variant flags, and passing filters in the call set counted. NMD rule (standard 50-nt rule): a
premature stop in the last exon, or within the last 50 coding nucleotides of the penultimate exon, is predicted to
escape NMD; a stop further upstream is predicted to trigger it; canonical splice-site variants are left unclassified.
For frameshifts the stop codon is the one named in the HGVS protein term (p.XxxNNNYyyfsTerK: codon NNN + K - 1).
The published human nonsense allele p.Leu710X (c.2129T>G) is placed with the same exon map. UniProt Q14574 gives the
domain boundaries. Writes results/gnomad_plof.tsv, results/exons.tsv, and results/gnomad.json.
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "dsc3-preimplantation-lethality"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(exist_ok=True)

g = json.loads((DL / "gnomad/DSC3_gnomad_r4.json").read_text())["data"]["gene"]
mane = g["mane_select_transcript"]["ensembl_id"]
t = json.loads((DL / f"gnomad/DSC3_{mane}_exons.json").read_text())["data"]["transcript"]
strand = t["strand"]
cds = sorted(((e["start"], e["stop"]) for e in t["exons"] if e["feature_type"] == "CDS"), reverse=(strand == "-"))
if not cds:
    raise SystemExit("ERROR: no CDS segments for the MANE transcript")
# coding exons in transcript order, with the codon range each covers
ex, cum = [], 0
for i, (a, b) in enumerate(cds, 1):
    n = b - a + 1
    ex.append({"cds_exon": i, "start": a, "stop": b, "cds_nt": n, "first_nt": cum + 1, "last_nt": cum + n,
               "first_codon": cum // 3 + 1, "last_codon": (cum + n - 1) // 3 + 1})
    cum += n
E = pd.DataFrame(ex)
E.to_csv(OUT / "exons.tsv", sep="\t", index=False)
cds_codons = cum // 3
last_start_nt = E.first_nt.iloc[-1]  # first coding nucleotide of the last exon
penult_last_nt = E.last_nt.iloc[-2]


def exon_of_nt(nt):
    return int(E[(E.first_nt <= nt) & (E.last_nt >= nt)].cds_exon.iloc[0])


def stop_codon(hgvsp):
    m = re.match(r"p\.[A-Z][a-z]{2}(\d+)(?:[A-Z][a-z]{2})?fsTer(\d+)$", hgvsp)
    if m:
        return int(m.group(1)) + int(m.group(2)) - 1
    m = re.match(r"p\.[A-Z][a-z]{2}(\d+)(?:Ter|X|\*)$", hgvsp)
    if m:
        return int(m.group(1))
    raise SystemExit(f"ERROR: cannot parse stop position from {hgvsp}")


def nmd_class(stop):
    nt = 3 * stop  # last nucleotide of the stop codon
    if nt >= last_start_nt:
        return "last exon (escapes NMD)"
    if penult_last_nt - nt < 50 and nt <= penult_last_nt:
        return "within 50 nt of last junction (escapes NMD)"
    return "NMD predicted"


rows = []
for v in g["variants"]:
    if v["lof"] != "HC" or v["transcript_id"] != mane or v["lof_flags"] or v["flags"]:
        continue
    hom, an = 0, 0
    for cs in ("exome", "genome"):
        c = v[cs]
        if c and not c["filters"]:
            hom += c["homozygote_count"]
    if hom == 0:
        continue
    r = {"variant_id": v["variant_id"], "hgvsc": v["hgvsc"], "hgvsp": v["hgvsp"] or "", "consequence": v["consequence"],
         "hom": hom, "hom_exome": (v["exome"] or {}).get("homozygote_count", 0) or 0,
         "hom_genome": (v["genome"] or {}).get("homozygote_count", 0) or 0,
         "ac_exome": (v["exome"] or {}).get("ac", 0) or 0, "ac_genome": (v["genome"] or {}).get("ac", 0) or 0}
    if v["hgvsp"]:
        s = stop_codon(v["hgvsp"])
        r.update(stop_codon=s, stop_exon=exon_of_nt(3 * s), nmd=nmd_class(s),
                 residue=int(re.match(r"p\.[A-Z][a-z]{2}(\d+)", v["hgvsp"]).group(1)))
    else:
        cnt = int(re.match(r"c\.(\d+)", v["hgvsc"]).group(1))
        r.update(stop_codon=None, stop_exon=exon_of_nt(cnt), nmd="splice site (unclassified)", residue=(cnt - 1) // 3 + 1)
    rows.append(r)
V = pd.DataFrame(rows).sort_values("residue").reset_index(drop=True)
if V.empty:
    raise SystemExit("ERROR: no homozygous HC pLoF variants in DSC3")
V.to_csv(OUT / "gnomad_plof.tsv", sep="\t", index=False)
print(V.to_string())

pub = {"hgvsc": "c.2129T>G", "hgvsp": "p.Leu710Ter", "stop_codon": 710, "stop_exon": exon_of_nt(2129),
       "nmd": nmd_class(710)}
print("published p.Leu710X:", pub)

up = json.loads((DL / "uniprot/Q14574.json").read_text())
feat = [{"type": f["type"], "start": f["location"]["start"]["value"], "end": f["location"]["end"]["value"],
         "description": f.get("description", "")} for f in up["features"]
        if f["type"] in ("Signal", "Propeptide", "Domain", "Transmembrane")]
length = up["sequence"]["length"]
if length != cds_codons:  # gnomAD's CDS segments end before the stop codon
    raise SystemExit(f"ERROR: UniProt length {length} does not match the MANE CDS ({cds_codons} codons)")
tm = [f for f in feat if f["type"] == "Transmembrane"][0]

escape = V.nmd.str.contains("escapes")
splice = V.nmd.str.startswith("splice")
# JSON-safe allele records: missing values as null (not NaN) and integer codons as integers
alleles = V.astype(object).where(pd.notna(V), None).to_dict(orient="records")
for rec in alleles:
    for k, v in rec.items():
        if isinstance(v, float) and v.is_integer() and k == "stop_codon":
            rec[k] = int(v)
res = {"mane": mane, "length": length, "n_coding_exons": len(E), "features": feat, "tm": [tm["start"], tm["end"]],
       "hom_total": int(V.hom.sum()), "n_alleles": len(V), "hom_exome": int(V.hom_exome.sum()),
       "hom_genome": int(V.hom_genome.sum()),
       "hom_excl_last_exon": int(V.loc[~V.nmd.str.startswith("last exon"), "hom"].sum()),
       "hom_nmd_escape": int(V.loc[escape, "hom"].sum()), "hom_not_escape": int(V.loc[~escape, "hom"].sum()),
       "hom_splice": int(V.loc[splice, "hom"].sum()), "hom_nmd_predicted": int(V.loc[V.nmd == "NMD predicted", "hom"].sum()),
       "alleles": alleles, "published_leu710": pub,
       "penultimate_exon_codons": [int(E.first_codon.iloc[-2]), int(E.last_codon.iloc[-2])],
       "last_exon_codons": [int(E.first_codon.iloc[-1]), int(E.last_codon.iloc[-1])],
       "leu710_exon_codons": [int(E[E.cds_exon == pub["stop_exon"]].first_codon.iloc[0]),
                              int(E[E.cds_exon == pub["stop_exon"]].last_codon.iloc[0])]}
json.dump(res, open(OUT / "gnomad.json", "w"), indent=1, sort_keys=True, default=int, allow_nan=False)
print({k: v for k, v in res.items() if k not in ("alleles", "features")})
