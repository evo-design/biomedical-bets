"""gnomAD v4.1 counts for VCP p.Arg95His, its rank among ClinVar pathogenic or likely pathogenic VCP missense variants,
and the ClinVar record of the variant.

Inputs (DATA/vcp-r95h-penetrance/): gnomad_r95h.json, gnomad_vcp_clinvar.json, gnomad_vcp_clinvar_variants.json,
clinvar_1513178.json (00_fetch.py).
Writes results/gnomad_r95h.tsv (exome and genome counts by population), results/gnomad_r95h_ages.tsv (exome carrier
age bins), results/clinvar_plp_missense_gnomad.tsv (one row per ClinVar P, LP, or P/LP missense variant in the gnomAD
browser list, with exome AC and AN from the variant record, the AN given by the gene-level list, and genome AC, sorted
by allele count), and results/clinvar_r95h.tsv.
"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "vcp-r95h-penetrance"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

v = json.load(open(D / "gnomad_r95h.json"))["data"]["variant"]
if v is None:
    raise SystemExit("variant not in gnomAD")
canon = [t for t in v["transcript_consequences"] if t.get("canonical") and t.get("gene_symbol") == "VCP"]
if not canon or canon[0]["hgvsp"] != "p.Arg95His":
    raise SystemExit(f"unexpected consequence {canon}")
with open(RES / "gnomad_r95h.tsv", "w") as fo:
    fo.write("dataset\tpopulation\tac\tan\thomozygotes\n")
    for k in ("exome", "genome"):
        e = v[k]
        fo.write(f"{k}\tall\t{e['ac']}\t{e['an']}\t{e['homozygote_count']}\n")
        for p in e["populations"]:
            if "_" in p["id"] or p["id"] in ("XX", "XY"):
                continue
            fo.write(f"{k}\t{p['id']}\t{p['ac']}\t{p['an']}\t{p['homozygote_count']}\n")

h = v["exome"]["age_distribution"]["het"]
with open(RES / "gnomad_r95h_ages.tsv", "w") as fo:
    fo.write("bin\tcarriers\n")
    fo.write(f"<{h['bin_edges'][0]}\t{h['n_smaller']}\n")
    for i, c in enumerate(h["bin_freq"]):
        fo.write(f"{h['bin_edges'][i]}-{h['bin_edges'][i + 1]}\t{c}\n")
    fo.write(f">{h['bin_edges'][-1]}\t{h['n_larger']}\n")

cv = json.load(open(D / "gnomad_vcp_clinvar.json"))["data"]["gene"]["clinvar_variants"]
# exome AC and AN from each variant's own record: the gene-level list gives some sites the AN of one exome subset only
vrec = json.load(open(D / "gnomad_vcp_clinvar_variants.json"))
PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
rows = []
for x in cv:
    if x["major_consequence"] != "missense_variant" or x["clinical_significance"] not in PLP:
        continue
    ex = (x.get("gnomad") or {}).get("exome") or {}
    ge = (x.get("gnomad") or {}).get("genome") or {}
    ac, an = ex.get("ac") or 0, 0
    if ac:
        rec = vrec[x["variant_id"]]["exome"]
        if rec["ac"] != ac or rec["filters"]:
            raise SystemExit(f"{x['variant_id']}: list AC {ac}, variant record {rec}")
        an = rec["an"]
    rows.append({"hgvsp": x["hgvsp"], "variant_id": x["variant_id"], "clinvar_variation_id": x["clinvar_variation_id"],
                 "clinical_significance": x["clinical_significance"], "review_status": x["review_status"],
                 "gold_stars": x["gold_stars"], "exome_ac": ac, "exome_an": an,
                 "list_exome_an": ex.get("an") or 0, "genome_ac": ge.get("ac") or 0})
if len(vrec) != sum(r["exome_ac"] > 0 for r in rows):
    raise SystemExit("variant records do not match the present ClinVar P/LP missense variants")
if not rows:
    raise SystemExit("no ClinVar P/LP missense variants")
rows.sort(key=lambda r: (-r["exome_ac"], r["hgvsp"]))
with open(RES / "clinvar_plp_missense_gnomad.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

c = json.load(open(D / "clinvar_1513178.json"))["result"]
r = c[c["uids"][0]]
g = r["germline_classification"]
with open(RES / "clinvar_r95h.tsv", "w") as fo:
    fo.write("field\tvalue\n")
    fo.write(f"title\t{r['title']}\n")
    fo.write(f"classification\t{g['description']}\n")
    fo.write(f"review_status\t{g['review_status']}\n")
    fo.write(f"last_evaluated\t{g['last_evaluated'].split()[0]}\n")
    fo.write(f"traits\t{'; '.join(t['trait_name'] for t in g['trait_set'])}\n")
print(f"R95H exome AC {v['exome']['ac']} / {v['exome']['an']}; P/LP missense {len(rows)}; top {rows[0]['hgvsp']}")
