"""How NCBI RefSeq annotated FOLR2, ITGAX, and SELP in the two annotated spiny-mouse assemblies.

Inputs : DATA/wild-mammal-knockouts/folr2_spiny/dl/refseq/{Aco_russatus,Aco_minous}.gff.gz
Outputs: results/refseq_models.tsv  one row per gene model (gene biotype, description) and protein (length from CDS,
                                    'LOW QUALITY PROTEIN' flag, the model's note on corrected bases)
"""
import gzip
import re
import urllib.parse
from collections import defaultdict

import pandas as pd

from common import DL, RES

PATTERNS = {"FOLR2": re.compile(r"folate receptor beta", re.I),
            "ITGAX": re.compile(r"integrin alpha-X", re.I),
            "SELP": re.compile(r"P-selectin", re.I),
            "FOLR1": re.compile(r"folate receptor alpha", re.I)}


def attrs(s):
    return {k: urllib.parse.unquote(v) for k, v in (kv.split("=", 1) for kv in s.split(";") if "=" in kv)}


def main():
    out = []
    for sp in ["Aco_russatus", "Aco_minous"]:
        genes, cds_len, cds_info = {}, defaultdict(int), {}
        with gzip.open(DL / "refseq" / f"{sp}.gff.gz", "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                a = attrs(p[8])
                if p[2] in ("gene", "pseudogene"):
                    desc = a.get("description", "")
                    for g, pat in PATTERNS.items():
                        if pat.search(desc) or a.get("Name", "").upper() == g:
                            genes[a["ID"]] = dict(species=sp, focal=g, gene=a.get("Name", ""), feature=p[2],
                                                  biotype=a.get("gene_biotype", ""), description=desc,
                                                  location=f"{p[0]}:{p[3]}-{p[4]}({p[6]})")
                elif p[2] == "CDS" and "protein_id" in a:
                    pid = a["protein_id"]
                    cds_len[pid] += int(p[4]) - int(p[3]) + 1
                    if pid not in cds_info:
                        cds_info[pid] = dict(gene=a.get("gene", ""), product=a.get("product", ""),
                                             note=a.get("Note", ""), exception=a.get("exception", ""))
        if not genes:
            raise RuntimeError(f"no focal genes found in {sp}")
        by_name = defaultdict(list)
        for pid, info in cds_info.items():
            by_name[info["gene"]].append(pid)
        for gid, g in genes.items():
            pids = sorted(by_name.get(g["gene"], []))
            if not pids:
                out.append(dict(**g, protein_id="", aa=None, low_quality=False, note=""))
            for pid in pids:
                info = cds_info[pid]
                out.append(dict(**g, protein_id=pid, aa=cds_len[pid] // 3 - 1,
                                low_quality="LOW QUALITY" in info["product"].upper(), note=info["note"]))
    df = pd.DataFrame(out).sort_values(["species", "focal", "gene", "protein_id"])
    df.to_csv(RES / "refseq_models.tsv", sep="\t", index=False)
    print(df[["species", "focal", "gene", "feature", "biotype", "protein_id", "aa", "low_quality"]].to_string(index=False))


if __name__ == "__main__":
    main()
