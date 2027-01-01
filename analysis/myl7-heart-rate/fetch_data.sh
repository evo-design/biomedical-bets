#!/usr/bin/env bash
# Download every public input used by analysis/myl7-heart-rate. Run from the repository root.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}    shared public resources (GENCODE)
#   D      = ${BB_DATA:-data}/myl7-heart-rate          inputs specific to this bet
# Files that already exist and are non-empty are kept, so a re-run uses the copies the analysis was built on
# (accessed 25 December 2026). All inputs are open; none needs a login or a data access agreement.
#
#   bash analysis/myl7-heart-rate/fetch_data.sh      # about 1 GB if nothing is cached (3 GB transient for MAGIC)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
D="$DATA/myl7-heart-rate"
A=analysis/myl7-heart-rate
PY="${BB_PYTHON:-python3}"
mkdir -p "$D"/{regions,magic,ukbld,api}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 5 --retry-delay 10 -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- gene annotation
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ---------------------------------------------------------------- regional summary statistics (remote tabix)
# Million Veteran Program (Verma et al. 2024; GWAS Catalog harmonised GCST90476338 heart rate, GCST90475332 glucose,
# GCST90475094 HbA1c, GCST90476337 and GCST90476335 heart rate in African American and Hispanic participants) and
# Pan-UK Biobank flat files (pulse rate 102, glucose 30740, HbA1c 30750), +/-500 kb around rs117678382.
"$PY" $A/00_fetch_regions.py

# ---------------------------------------------------------------- MAGIC 2021 European fasting glucose and HbA1c
# GWAS Catalog harmonised GCST90002232 and GCST90002244 (Chen et al. 2021). The files have no tabix index, so each is
# downloaded whole (about 1 GB), checked against the EBI md5sum, cut to chr7:42.6-45.7 Mb (GRCh38), and deleted.
MAGIC=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000
for acc_file in GCST90002232:34059833-GCST90002232-EFO_0004468 GCST90002244:34059833-GCST90002244-EFO_0004541; do
  acc=${acc_file%%:*}; f=${acc_file#*:}
  region="$D/magic/$f.chr7region.tsv"
  if [ -s "$region" ]; then echo "have $region"; continue; fi
  get "$MAGIC/$acc/harmonised/md5sum.txt" "$D/magic/$acc.md5sum.txt"
  get "$MAGIC/$acc/harmonised/$f.h.tsv.gz" "$D/magic/$f.h.tsv.gz"
  want=$(awk -v n="$f.h.tsv.gz" '$2 == n {print $1}' "$D/magic/$acc.md5sum.txt")
  have=$(md5sum "$D/magic/$f.h.tsv.gz" | awk '{print $1}')
  [ "$want" = "$have" ] || { echo "ERROR md5 mismatch for $f.h.tsv.gz" >&2; exit 1; }
  zcat "$D/magic/$f.h.tsv.gz" | awk -F'\t' 'NR==1 || ($3=="7" && $4>=42600000 && $4<=45700000)' > "$region.part"
  mv "$region.part" "$region"
  rm "$D/magic/$f.h.tsv.gz"
done

# ---------------------------------------------------------------- UK Biobank LD (PolyFun; Weissbrod et al. 2020)
UKBLD=https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD
get "$UKBLD/chr7_43000001_46000001.gz" "$D/ukbld/chr7_43000001_46000001.gz"
get "$UKBLD/chr7_43000001_46000001.npz" "$D/ukbld/chr7_43000001_46000001.npz"      # 0.94 GB

# ---------------------------------------------------------------- public APIs
# All of Us "All by All" browser, Genebass, AstraZeneca PheWAS portal, Ensembl VEP and Open Targets Platform
# (URLs in 00_fetch_api.py).
"$PY" $A/00_fetch_api.py
echo "fetch_data.sh: done"
