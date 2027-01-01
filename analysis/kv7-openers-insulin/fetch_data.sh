#!/usr/bin/env bash
# Download every public input used by analysis/kv7-openers-insulin.
#
# Destination: DL = ${BB_DATA:-data}/kv7-openers-insulin/dl. Run from the repository root. Files that already exist and
# are non-empty (or symbolic links to a local copy of the same public file) are skipped, so a second run downloads
# nothing. All inputs are open access (about 7.5 GB in total, most of it three CELLxGENE files).
#
#   bash analysis/kv7-openers-insulin/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/kv7-openers-insulin/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/kv7-openers-insulin/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
CXG=https://datasets.cellxgene.cziscience.com

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL -A "$UA" --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- CZ CELLxGENE Discover (raw counts in raw/X)
# Human islet atlas of 48 donors without diabetes, with prediabetes, or with type 2 diabetes (EMBO J 2026), collection
# 58e85c2f-d52e-4c19-8393-b854b84d516e, dataset 6d452161-70af-43dd-988c-e3c4050d31e8 "Reintegrated transcriptomes of
# Beta pancreatic islet cells" (99,029 beta cells).
get "$CXG/faacd98e-af54-459d-8a7a-74427766bc81.h5ad" "$DL/cxg/t2d48_beta_faacd98e-af54-459d-8a7a-74427766bc81.h5ad" 2477777480
# Human Pancreas Analysis Program islets (Fasolino et al. 2022), collection 51544e44-293b-4c2b-8c26-560678423380,
# dataset 37b21763-7f0f-41ae-9001-60bad6e2841d (65,266 cells; donors without diabetes, with autoantibodies, or with
# type 1 diabetes).
get "$CXG/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" "$DL/cxg/hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" 818925065
# Mouse pancreatic islet atlas (Hrovatin et al. 2023), dataset 49e4ffcc-5444-406d-bdee-577127404ba8 (301,796 cells).
get "$CXG/2cf0b367-e31b-4ab3-8557-8f2c4ac2a31a.h5ad" "$DL/cxg/mouse_islet_atlas_2cf0b367-e31b-4ab3-8557-8f2c4ac2a31a.h5ad" 4072835803

# ---------------------------------------------------------------- GEO
# Baron et al. 2016 (inDrop; four human donors and two mice): per-sample UMI tables with the authors' cell labels.
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GEO/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar" /dev/null
elif [ ! -f "$DL/geo/GSE84133/.complete" ]; then
  n=$(ls "$DL"/geo/GSE84133/GSM*_umifm_counts.csv.gz 2>/dev/null | wc -l || true)
  if [ "$n" != "6" ]; then
    get "$GEO/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar" "$DL/geo/GSE84133_RAW.tar"
    mkdir -p "$DL/geo/GSE84133"
    tar -xf "$DL/geo/GSE84133_RAW.tar" -C "$DL/geo/GSE84133"
    rm -f "$DL/geo/GSE84133_RAW.tar"
  fi
  for f in "$DL"/geo/GSE84133/GSM*_umifm_counts.csv.gz; do gzip -t "$f"; done
  touch "$DL/geo/GSE84133/.complete"
fi
# Blodgett et al. 2015: sorted human alpha and beta cells (TPM).
get "$GEO/series/GSE67nnn/GSE67543/suppl/GSE67543_rna.seq.tpm.xlsx" "$DL/geo/GSE67543_rna.seq.tpm.xlsx" 4148788
# Huising lab (DiGruccio et al. 2016): sorted mouse alpha, beta, and delta cells (RPKM).
get "$GEO/series/GSE80nnn/GSE80673/suppl/GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz" \
    "$DL/geo/GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz" 1066772

# ---------------------------------------------------------------- MGI mouse-human homology (updated weekly; we used the
# release of December 21, 2026, stored gzipped)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi

# ---------------------------------------------------------------- Clinical documents of Kv7 openers (searched for glucose terms)
# Final US prescribing information for ezogabine (POTIGA, NDA 022345, revised May 2016; FDA Drugs@FDA).
get "https://www.accessdata.fda.gov/drugsatfda_docs/label/2016/022345s011lbl.pdf" "$DL/docs/potiga_label_2016.pdf" 1149652
# EU product information for retigabine (Trobalt EPAR, annex I-III; European Medicines Agency).
get "https://www.ema.europa.eu/en/documents/product-information/trobalt-epar-product-information_en.pdf" \
    "$DL/docs/trobalt_product_information.pdf"
# Phase 2b trial of azetukalner (XEN1101) in focal epilepsy (French et al. 2023, JAMA Neurology; open access,
# PMC10562989), full-text XML from Europe PMC.
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10562989/fullTextXML" "$DL/docs/xtole_PMC10562989.xml"
# X-TOLE2 phase 3 trial of azetukalner in focal seizures (French et al. 2026, JAMA Neurology; PMC13749231), full-text
# XML from Europe PMC.
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13749231/fullTextXML" "$DL/docs/xtole2_PMC13749231.xml"

# ---------------------------------------------------------------- checksums of the inputs without a release pin
# SHA-256 of the files used for the page: the MGI report of December 21, 2026 (decompressed text) and the clinical
# documents accessed December 27, 2026. A newer MGI release can shift the ortholog counts, so a mismatch stops the run;
# set BB_ALLOW_NEW_INPUTS=1 to continue with the newer files and expect different numbers.
verify() {  # verify FILE SHA256
  local got
  case "$1" in *.gz) got=$(gzip -dc "$1" | sha256sum | cut -d' ' -f1) ;; *) got=$(sha256sum "$1" | cut -d' ' -f1) ;; esac
  if [ "$got" != "$2" ]; then
    echo "checksum mismatch: $1 differs from the version used on the page" >&2
    [ "${BB_ALLOW_NEW_INPUTS:-0}" = "1" ] || exit 1
  fi
}
if [ "$CHECK_ONLY" != "1" ]; then
  verify "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3
  verify "$DL/docs/potiga_label_2016.pdf" 961a93806ce9f7408b514021539ed5a767c4ea28a607b42af655ad4ea75e0cfb
  verify "$DL/docs/trobalt_product_information.pdf" bc32acaac9713a3391770e6bd9021a3e0aa839c3a36fa24a64d6f942ef373cdb
  verify "$DL/docs/xtole_PMC10562989.xml" 168420ab46afc9a382a7cbcecdf6df69285869de03c508bcca5b9e830a0268a6
  verify "$DL/docs/xtole2_PMC13749231.xml" 114f51e244f0d78d19428d9e9aed254fb89319f83b88f61d0381cd442d037b3e
fi

echo "fetch_data: done ($DL)"
