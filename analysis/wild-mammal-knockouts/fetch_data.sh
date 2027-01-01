#!/usr/bin/env bash
# Fetch the inputs of every part (run from the repository root). Each part's own fetch_data.sh keeps files that are
# already present and writes to data/wild-mammal-knockouts/<part>/ (or the same path under BB_DATA). The read-level
# inputs of apoc3_camelids, cxcl11_canids, and abcg8_seals are fetched by a SLURM step of their own when missing.
set -euo pipefail
A=analysis/wild-mammal-knockouts
for p in f11_bats angptl3_rousettes apoc3_leafnosed apoc3_camelids npc1l1_rhinos abcg8_seals map3k15_camelids \
         nlrp3_molossids alkal1_bats cxcl11_canids htra4_placentals ubd_spiny folr2_spiny tnni3k_spiny; do
  echo "== $p"
  bash "$A/$p/fetch_data.sh"
done
