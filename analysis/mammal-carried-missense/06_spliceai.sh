#!/usr/bin/env bash
# Run SpliceAI 1.3.1 (GRCh38 annotation, +-50 nt window) on the VCF chunks written by 05_spliceai_prep.py, all chunks
# in parallel with 4 threads each. SpliceAI runs in its own virtual environment (tensorflow-cpu 2.15.1, spliceai 1.3.1,
# pyfaidx, pandas), created on first use from SPLICEAI_PYTHON (a Python 3.9-3.11 interpreter; default python3.11).
# Usage: 06_spliceai.sh
set -euo pipefail
DATA="${BB_DATA:-data}/mammal-carried-missense"
mkdir -p $DATA/env
D="$(cd $DATA/work/spliceai && pwd -P)"
E="$(cd $DATA/env && pwd -P)/spliceai"
if [ ! -x $E/bin/spliceai ]; then
  "${SPLICEAI_PYTHON:-python3.11}" -m venv $E
  $E/bin/pip install --quiet --upgrade pip
  $E/bin/pip install --quiet "tensorflow-cpu==2.15.1" "spliceai==1.3.1" pyfaidx pandas
fi
export OMP_NUM_THREADS=4 TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2
REF="$(cd "$DATA/hg38" && pwd -P)/hg38.fa"
pids=()
for vcf in $D/chunk*.vcf; do
  k=$(basename $vcf .vcf); k=${k#chunk}
  if [ -s $D/out$k.vcf ] && [ "$(grep -vc '^#' $D/out$k.vcf)" = "$(grep -vc '^#' $vcf)" ]; then echo "have out$k"; continue; fi
  ( "$E/bin/spliceai" -I "$vcf" -O "$D/out$k.vcf.part" -R "$REF" -A grch38 -D 50 > "$D/log$k.txt" 2>&1 \
      && mv "$D/out$k.vcf.part" "$D/out$k.vcf" ) &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait $p || fail=1; done
[ $fail -eq 0 ] || { echo "a SpliceAI chunk failed; see $D/log*.txt" >&2; exit 1; }
for vcf in $D/chunk*.vcf; do
  k=$(basename $vcf .vcf); k=${k#chunk}
  echo "chunk $k in $(grep -vc '^#' $vcf) annotated $(grep -v '^#' $D/out$k.vcf | grep -c 'SpliceAI=' || true)"
done
