"""Make toga_assemblies.tsv: every assembly directory on the TOGA server's human (hg38) reference tree.

    python3 analysis/wild-mammal-knockouts/nlrp3_molossids/00b_list_toga_assemblies.py          # compare with toga_assemblies.tsv
    python3 analysis/wild-mammal-knockouts/nlrp3_molossids/00b_list_toga_assemblies.py write    # rewrite toga_assemblies.tsv

Reads the directory index of https://genome.senckenberg.de/download/TOGA/human_hg38_reference/, takes each order
directory (capitalized names; Matrix, MultipleCodonAlignments, and hg38_chains hold no assemblies), and lists the
assembly directories inside it (<species>__<common name>__<assembly>). The committed list was read on December 27,
2026 and has 681 assemblies; overview.table.tsv on the same server describes 660 of them. The server is updated from
time to time, so the comparison mode reports any assemblies added or removed since then.
"""
import re
import sys
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
BASE = "https://genome.senckenberg.de/download/TOGA/human_hg38_reference/"
SKIP = {"Matrix", "MultipleCodonAlignments", "hg38_chains"}
UA = {"User-Agent": "generic-research-client/1.0 (python-requests)"}


def subdirs(url):
    r = requests.get(url, headers=UA, timeout=120)
    r.raise_for_status()
    return re.findall(r'href="([A-Z][^"?/]*)/"', r.text)


rows = []
for order in subdirs(BASE):
    if order in SKIP:
        continue
    rows += [(order, d) for d in subdirs(BASE + order + "/")]
if not rows:
    raise SystemExit(f"no assembly directories found under {BASE}")

have = [tuple(x.rstrip("\n").split("\t")) for x in open(HERE / "toga_assemblies.tsv")][1:]
added, removed = sorted(set(rows) - set(have)), sorted(set(have) - set(rows))
print(f"server: {len(rows)} assemblies; toga_assemblies.tsv: {len(have)}; added {len(added)}, removed {len(removed)}")
for o, d in added:
    print("  added  ", o, d)
for o, d in removed:
    print("  removed", o, d)
if len(sys.argv) > 1 and sys.argv[1] == "write":
    with open(HERE / "toga_assemblies.tsv", "w") as fo:
        fo.write("order\tdir\n")
        for o, d in sorted(rows):
            fo.write(f"{o}\t{d}\n")
    print("wrote", HERE / "toga_assemblies.tsv")
