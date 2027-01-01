"""Stream Bgee v16 processed RNA-seq files (read counts and TPM per library) for the experiments listed below and keep
only heart libraries and only the rows of ATP2B1, ATP2B4, MYH6, and MYH7 (orthologue IDs from the Ensembl homology
files). Nothing large is written to disk.

    python3 00_bgee_fetch.py <out_tsv> <ensembl_homology_dir>

Experiments: every Bgee v16 RNA-seq experiment with adult heart libraries for these species that we could find, except
GTEx, which is not used in this analysis. Cat and sheep files use gene IDs that do not match the Ensembl orthologue IDs
and are left out.
"""
import gzip
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

out, ens = sys.argv[1], sys.argv[2]
UA = "Mozilla/5.0 (compatible; research-data-client/1.0)"
HEART = re.compile(r"heart|cardiac|ventric|atri|auricle|myocard", re.I)
NOT_HEART = re.compile(r"valve|artery|aorta|vein|vessel|pericard|ventricular zone|subventricular|paraventricular|nucleus", re.I)
ITEMS = """
Homo_sapiens:GSE30352 Pan_troglodytes:GSE30352 Gorilla_gorilla:GSE30352 Macaca_mulatta:GSE30352 Mus_musculus:GSE30352
Monodelphis_domestica:GSE30352 Homo_sapiens:SRP145002 Macaca_mulatta:SRP145002 Callithrix_jacchus:SRP145002
Mus_musculus:SRP145002 Rattus_norvegicus:SRP145002 Oryctolagus_cuniculus:SRP145002 Homo_sapiens:SRP058740
Pan_troglodytes:SRP058740 Macaca_mulatta:SRP058740 Mus_musculus:SRP058740 Sus_scrofa:SRP266207
Canis_lupus_familiaris:SRP266207 Macaca_mulatta:SRP266207 Oryctolagus_cuniculus:SRP266207 Cavia_porcellus:SRP266207
Mus_musculus:SRP266207 Rattus_norvegicus:SRP266207 Macaca_mulatta:GSE41637 Bos_taurus:GSE41637 Mus_musculus:GSE41637
Rattus_norvegicus:GSE41637 Sus_scrofa:ERP002055 Sus_scrofa:E-MTAB-5895 Canis_lupus_familiaris:SRP114662
Equus_caballus:ERP108802 Bos_taurus:SRP068653 Oryctolagus_cuniculus:SRP053164 Cavia_porcellus:SRP106639
Heterocephalus_glaber:SRP106647 Papio_anubis:SRP107218 Pan_troglodytes:SRP265144 Macaca_fascicularis:SRP051959
Macaca_nemestrina:SRP051959 Callithrix_jacchus:SRP051959 Papio_anubis:SRP051959 Pan_troglodytes:SRP051959
Mus_musculus:SRP227066 Homo_sapiens:SRP151309 Homo_sapiens:SRP136499 Macaca_mulatta:SRP136499 Homo_sapiens:SRP102989
Mus_musculus:SRP102989
""".split()

ids = {}
for g in ("ATP2B1", "ATP2B4", "MYH6", "MYH7"):
    d = json.load(open(os.path.join(ens, f"homology_{g}.json")))
    ids[d["data"][0]["id"]] = g
    for h in d["data"][0]["homologies"]:
        ids[h["id"]] = g


def stream(url):
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            return urllib.request.urlopen(req, timeout=600)
        except urllib.error.HTTPError as e:
            if e.code < 500 or attempt == 5:
                raise
            print(f"retry {attempt + 1} after HTTP {e.code}: {url}", flush=True)
            time.sleep(30)


tmp = out + ".tmp"
with open(tmp, "w") as fo:
    fo.write("species\texperiment\tlibrary\tgene\tgene_id\tanat_id\tanat_name\tstage\tsex\tread_count\tTPM\n")
    for item in ITEMS:
        sp, exp = item.split(":")
        url = (f"https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq/{sp}/"
               f"{sp}_RNA-Seq_read_counts_TPM_{exp}.tsv.gz")
        n_rows = n_keep = 0
        heart_libs = set()
        with stream(url) as r, gzip.GzipFile(fileobj=r) as gz:
            hdr = None
            for raw in io.TextIOWrapper(gz, encoding="utf-8"):
                f = raw.rstrip("\n").split("\t")
                if hdr is None:
                    hdr = {k: i for i, k in enumerate(f)}
                    continue
                n_rows += 1
                anat = f[hdr["Anatomical entity name"]].strip('"')
                if not HEART.search(anat) or NOT_HEART.search(anat):
                    continue
                heart_libs.add(f[hdr["Library ID"]])
                gid = f[hdr["Gene ID"]]
                if gid in ids:
                    n_keep += 1
                    fo.write("\t".join([sp, exp, f[hdr["Library ID"]], ids[gid], gid, f[hdr["Anatomical entity ID"]],
                                        anat, f[hdr["Stage name"]].strip('"'), f[hdr["Sex"]], f[hdr["Read count"]],
                                        f[hdr["TPM"]]]) + "\n")
        print(f"{item}\trows={n_rows}\theart_libs={len(heart_libs)}\tkept={n_keep}", flush=True)
        if heart_libs and n_keep == 0:
            raise SystemExit(f"{item}: heart libraries present but no target gene IDs matched")
        time.sleep(1)
os.replace(tmp, out)
