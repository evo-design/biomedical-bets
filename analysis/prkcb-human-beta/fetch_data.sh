#!/usr/bin/env bash
# Download every public input used by analysis/prkcb-human-beta.
#
# Destination: DL = ${BB_DATA:-data}/prkcb-human-beta/dl. Run from the repository root. Files that already exist and
# are non-empty (or symbolic links to a local copy of the same public file) are skipped, so a second run downloads
# nothing. All inputs are open access (about 8 GB in total, most of it three CELLxGENE files).
#
#   bash analysis/prkcb-human-beta/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/prkcb-human-beta/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/prkcb-human-beta/dl"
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
# Xin et al. 2016 (SMARTer full-length single cells; donors with and without type 2 diabetes): RPKM and sample metadata.
get "$GEO/series/GSE81nnn/GSE81608/suppl/GSE81608_human_islets_rpkm.txt.gz" "$DL/geo/GSE81608_human_islets_rpkm.txt.gz" 37222002
get "$GEO/series/GSE81nnn/GSE81608/matrix/GSE81608_series_matrix.txt.gz" "$DL/geo/GSE81608_series_matrix.txt.gz"
# Lawlor et al. 2017 (Fluidigm C1 full-length single cells; donors with and without type 2 diabetes): RSEM expected counts.
get "$GEO/series/GSE86nnn/GSE86469/suppl/GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz" \
    "$DL/geo/GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz" 12679560
get "$GEO/series/GSE86nnn/GSE86469/matrix/GSE86469_series_matrix.txt.gz" "$DL/geo/GSE86469_series_matrix.txt.gz"
# Human islets with vehicle or interleukin-1 beta plus interferon gamma for 18 h, 20 donors: batch-corrected normalized
# counts deposited by the authors.
get "$GEO/series/GSE310nnn/GSE310965/suppl/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" \
    "$DL/geo/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" 8131714
# Benaglio et al. 2022: human islets untreated or with cytokines, 4 donors (bulk RNA-seq counts).
get "$GEO/series/GSE205nnn/GSE205853/suppl/GSE205853_Bulk_RNASeq_count.matrix.txt.gz" \
    "$DL/geo/GSE205853_Bulk_RNASeq_count.matrix.txt.gz" 966660

# ---------------------------------------------------------------- Tabula Muris (Smart-seq2 of FACS-sorted cells, figshare)
get "https://ndownloader.figshare.com/files/10038307" "$DL/figshare/FACS.zip" 304170230
get "https://ndownloader.figshare.com/files/10039267" "$DL/figshare/annotations_FACS.csv" 4321940

# ---------------------------------------------------------------- MGI mouse-human homology (updated weekly; we used the
# release of December 21, 2026, stored gzipped)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi
# SHA-256 of the uncompressed December 21, 2026 release (15,099,058 bytes). The URL always serves the latest weekly
# release, so a later download can shift the ortholog counts and ranks; warn when the file differs.
MGI_SHA256=f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3
if [ "$CHECK_ONLY" != "1" ]; then
  got=$(gzip -dc "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" | sha256sum | cut -d' ' -f1)
  if [ "$got" != "$MGI_SHA256" ]; then
    echo "WARNING: MGI homology file differs from the December 21, 2026 release used on the page (sha256 $got);" >&2
    echo "         ortholog counts and ranks (11,942 / 6,595 / 181 / ranks 14 and 1,010) may differ." >&2
  fi
fi

echo "fetch_data: done ($DL)"
