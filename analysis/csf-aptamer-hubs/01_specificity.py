"""How often does one variant move many spinal-fluid aptamers? Curated GWAS Catalog associations of the spinal-fluid
SomaScan study (Western et al. 2024) at P <= 5e-8: the number of distinct protein traits per lead variant, and per
250 kb locus (variants grouped greedily along each chromosome, a new locus starting after a gap of more than 250 kb).

Writes results/specificity_snps.tsv, results/specificity_loci.tsv, and results/specificity.json.
"""
import io
import json
import zipfile

import pandas as pd

from common import GWASCAT, HUB, RES, WESTERN2024_PMID

with zipfile.ZipFile(GWASCAT) as z:
    name = [n for n in z.namelist() if n.endswith(".tsv")][0]
    a = pd.read_csv(io.BytesIO(z.read(name)), sep="\t", dtype=str, low_memory=False)
a = a[a.PUBMEDID == WESTERN2024_PMID].copy()
a["p"] = pd.to_numeric(a["P-VALUE"], errors="coerce")
a = a[a.p <= 5e-8]
print("curated rows at P <= 5e-8:", len(a), "studies:", a["STUDY ACCESSION"].nunique(), flush=True)
if a.empty:
    raise SystemExit("no curated rows for the spinal-fluid study")
# one variant per row (multi-variant rows are skipped)
a = a[~a.SNPS.str.contains(r"[;,x]", regex=True, na=True)]
snp = a.groupby("SNPS").agg(n_traits=("DISEASE/TRAIT", "nunique"), chr=("CHR_ID", "first"),
                            pos=("CHR_POS", "first")).reset_index()
snp.sort_values(["n_traits", "SNPS"], ascending=[False, True]).to_csv(RES / "specificity_snps.tsv", sep="\t",
                                                                       index=False)
n = len(snp)
frac = {k: float((snp.n_traits >= k).mean()) for k in (2, 3, 4, 5, 8)}
print("lead variants:", n, {k: round(v, 4) for k, v in frac.items()})

# 250 kb loci
s = snp.dropna(subset=["chr", "pos"]).copy()
s = s[s.pos.str.fullmatch(r"\d+")]
s["pos"] = s.pos.astype(int)
s = s.sort_values(["chr", "pos"])
loci, cur = [], None
for r in s.itertuples(index=False):
    if cur and cur["chr"] == r.chr and r.pos - cur["end"] <= 250_000:
        cur["end"] = r.pos
        cur["snps"].append(r.SNPS)
    else:
        cur = dict(chr=r.chr, start=r.pos, end=r.pos, snps=[r.SNPS])
        loci.append(cur)
traits = a.groupby("SNPS")["DISEASE/TRAIT"].apply(set).to_dict()
for L in loci:
    L["n_traits"] = len(set().union(*[traits[x] for x in L["snps"]]))
L = pd.DataFrame(loci).sort_values(["n_traits", "chr", "start"], ascending=[False, True, True]).reset_index(drop=True)
L["rank"] = L.index + 1
L["snps"] = L.snps.map(",".join)
L.to_csv(RES / "specificity_loci.tsv", sep="\t", index=False)
hub_loci = {}
for rs in HUB:
    hit = L[L.snps.str.split(",").map(lambda xs, rs=rs: rs in xs)]
    hub_loci[rs] = None if hit.empty else dict(rank=int(hit["rank"].iloc[0]), n_traits=int(hit.n_traits.iloc[0]))
out = dict(n_rows=int(len(a)), n_lead_variants=n, frac_ge=frac, n_loci=int(len(L)), hub_loci=hub_loci,
           curated_traits_at_hub={rs: sorted(traits.get(rs, [])) for rs in HUB})
json.dump(out, open(RES / "specificity.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1)[:2000])
