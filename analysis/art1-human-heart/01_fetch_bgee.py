"""Stream Bgee 16.0 per-experiment RNA-seq tables and keep the rows of ART1, ART3, and TNNT2 orthologs in heart and
skeletal-muscle libraries. Experiments are those of each species with at least one heart library and at most 800
libraries in all (which leaves out GTEx-scale collections). Each experiment's rows are cached under
data/art1-human-heart/bgee_rows/, so a second run downloads nothing. Nothing else is stored."""
import gzip
import io
import time
import urllib.error
import urllib.request

import pandas as pd

from common import IN, SPECIES, bgee_libraries, log, ortholog_ids, tissue_class

BG = "https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq"
UA = "Mozilla/5.0 (compatible; research-data-client/1.0)"
OUT = IN / "bgee_rows"
OUT.mkdir(parents=True, exist_ok=True)
ids = ortholog_ids()


def stream(url):
    keep = []
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=900) as r, gzip.GzipFile(fileobj=r) as gz:
        h = None
        for raw in io.TextIOWrapper(gz, encoding="utf-8"):
            f = raw.rstrip("\n").split("\t")
            if h is None:
                h = {k: i for i, k in enumerate(f)}
                continue
            gid = f[h["Gene ID"]]
            if gid not in ids:
                continue
            a = f[h["Anatomical entity name"]].strip('"')
            tc = tissue_class(a)
            if not tc:
                continue
            g, ht = ids[gid]
            keep.append([sp, e, f[h["Library ID"]], g, gid, ht, tc, a, f[h["Stage name"]].strip('"'), f[h["Sex"]],
                         f[h["Read count"]], f[h["TPM"]]])
    return keep


sel_rows = []
for sp, _, _ in SPECIES:
    lib = bgee_libraries(sp)
    lib["tc"] = lib["Anatomical entity name"].str.strip('"').map(tissue_class)
    n = lib.groupby("Experiment ID").size()
    nh = lib[lib.tc == "heart"].groupby("Experiment ID").size()
    nm = lib[lib.tc == "skeletal_muscle"].groupby("Experiment ID").size()
    for e in sorted(set(nh.index) | set(nm.index)):
        sel = e in nh.index and n[e] <= 800
        sel_rows.append(dict(species=sp, experiment=e, n_libraries=int(n[e]), n_heart=int(nh.get(e, 0)),
                             n_muscle=int(nm.get(e, 0)), selected=sel))
        if not sel:
            continue
        dest = OUT / f"{sp}_{e}.tsv"
        if dest.exists():
            continue
        url = f"{BG}/{sp}/{sp}_RNA-Seq_read_counts_TPM_{e}.tsv.gz"
        t0 = time.time()
        for attempt in range(4):  # the server sometimes times out (HTTP 5xx); retry, then fail loudly
            try:
                keep = stream(url)
                break
            except urllib.error.HTTPError as ex:
                if ex.code < 500 or attempt == 3:
                    raise
                log(f"{sp}:{e}\tHTTP {ex.code}, retrying in {30 * (attempt + 1)} s")
                time.sleep(30 * (attempt + 1))
        cols = ["species", "experiment", "library", "gene", "gene_id", "homology_type", "tissue_class", "anat_name",
                "stage", "sex", "read_count", "TPM"]
        pd.DataFrame(keep, columns=cols).to_csv(str(dest) + ".part", sep="\t", index=False)
        (OUT / f"{sp}_{e}.tsv.part").rename(dest)
        msg = f"{sp}:{e}\trows={len(keep)}\t{time.time() - t0:.0f}s"
        if not keep:
            msg += "\tWARNING: heart libraries listed but no target gene rows (gene ID mismatch?)"
        log(msg)
pd.DataFrame(sel_rows).to_csv(IN / "bgee_experiments.tsv", sep="\t", index=False)
log("done")
