"""UK Biobank Olink (Loya et al. 2025): effects of the CD163L1 haplotype on ten plasma proteins.

Reads the rows fetched by fetch_olink_rows.py at rs4072797 and rs76502535, aligns every effect to the T allele of each
variant (the haplotype allele), and annotates each protein from UniProt (EC number, signal peptide, transmembrane
segment). Writes results/olink_rows.tsv."""
import csv
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, HAP_ALLELE, OLINK, OTHER_ALLELE, RES, VARIANTS, read_tsv, write_tsv

studies = {r["trait"].replace(" protein levels", ""): r["accession"] for r in read_tsv(DL / "gwascat" / "studies_39789286.tsv")}

up = {}
with gzip.open(DL / "uniprot" / "human_sp.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        g = r["Gene Names (primary)"].strip()
        if g and g not in up:
            up[g] = r


def annotate(g):
    """Enzyme (any EC number) and secretory route (a signal peptide or a transmembrane segment) from UniProt."""
    r = up[g]
    secretory = bool(r["Signal peptide"].strip() or r["Transmembrane"].strip())
    return {"uniprot": r["Entry"], "enzyme": "yes" if r["EC number"].strip() else "no",
            "signal_or_tm": "yes" if secretory else "no"}


out = []
for g in OLINK:
    acc = studies[g]
    lines = open(DL / "loya_rows" / f"{acc}.tsv").read().rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    recs = [dict(zip(hdr, x.split("\t"))) for x in lines[1:] if x]
    for rs, (pos38, _) in VARIANTS.items():
        m = [x for x in recs if int(x["base_pair_location"]) == pos38
             and {x["effect_allele"], x["other_allele"]} == {HAP_ALLELE, OTHER_ALLELE}]
        if len(m) != 1:
            raise SystemExit(f"{g} {acc}: {len(m)} rows for {rs}")
        x = m[0]
        s = 1 if x["effect_allele"] == HAP_ALLELE else -1
        beta, se = s * float(x["beta"]), float(x["standard_error"])
        eaf = float(x["effect_allele_frequency"]) if s == 1 else 1 - float(x["effect_allele_frequency"])
        out.append(dict(protein=g, accession=acc, variant=rs, beta=beta, se=se, z=beta / se, p=float(x["p_value"]),
                        hap_allele_freq=eaf, n=int(float(x["n"])), **annotate(g)))
out.sort(key=lambda r: (r["variant"], r["beta"]))
write_tsv(RES / "olink_rows.tsv", out, ["variant", "protein", "accession", "beta", "se", "z", "p", "hap_allele_freq", "n",
                                        "uniprot", "enzyme", "signal_or_tm"])
for r in out:
    print(f"{r['variant']:11s} {r['protein']:6s} beta {r['beta']:+.4f} se {r['se']:.4f} z {r['z']:+.2f} p {r['p']:.3g} "
          f"enzyme {r['enzyme']} signal/TM {r['signal_or_tm']}")
