#!/usr/bin/env bash
# Score the EBF3 c.781+1/+2 substitutions and the control variants with SpliceAI 1.3.1 and Pangolin (model
# predictions). Both run in their own virtual environment under ${BB_DATA:-data}/ebf3-upstream-donor/env/splice,
# created on first use from SPLICE_PYTHON (a Python 3.9-3.11 interpreter; default python3.11): tensorflow-cpu 2.15.1,
# spliceai 1.3.1, CPU torch 2.16.0, pyfaidx, and Pangolin (GitHub commit 5cf94b8) installed from its archive without
# dependencies (only its model module and weights are used). Run from the repository root.
set -euo pipefail
A=analysis/ebf3-upstream-donor
DATA="${BB_DATA:-data}"
OWN="$DATA/ebf3-upstream-donor"
PUB="${BB_PUBLIC:-$DATA/public}"
mkdir -p "$OWN/env" "$OWN/pangolin_src"
E="$(cd "$OWN/env" && pwd -P)/splice"
if [ ! -x "$E/bin/python" ] || ! "$E/bin/python" -c "import spliceai, tensorflow, torch, pangolin.model, pyfaidx" 2>/dev/null; then
  rm -rf "$E"
  "${SPLICE_PYTHON:-python3.11}" -m venv "$E"
  "$E/bin/pip" install --quiet --upgrade pip
  "$E/bin/pip" install --quiet "tensorflow-cpu==2.15.1" "spliceai==1.3.1" "numpy<2" pyfaidx "setuptools<70"
  "$E/bin/pip" install --quiet "torch==2.16.0" --index-url https://download.pytorch.org/whl/cpu
  # Pangolin pinned to the commit that produced results/splice_models.tsv.
  PANGOLIN_COMMIT=5cf94b8db938c658391b4305cd7ce33297d44ff7
  Z="$OWN/pangolin_src/pangolin_$PANGOLIN_COMMIT.zip"
  [ -s "$Z" ] || curl -fsSL -o "$Z" "https://codeload.github.com/tkzeng/Pangolin/zip/$PANGOLIN_COMMIT"
  D="$(unzip -Z1 "$Z" | sed -n 1p | cut -d/ -f1)"
  rm -rf "$OWN/pangolin_src/$D"
  (cd "$OWN/pangolin_src" && unzip -q "pangolin_$PANGOLIN_COMMIT.zip")
  "$E/bin/pip" install --quiet --no-deps "$OWN/pangolin_src/$D"
fi
export OMP_NUM_THREADS=4 TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 TF_CPP_MIN_LOG_LEVEL=2 PYTHONHASHSEED=0
mkdir -p $A/results
"$E/bin/python" -I $A/06_splice_models.py "$PUB/hg38/hg38.fa" $A/results/splice_models.tsv
