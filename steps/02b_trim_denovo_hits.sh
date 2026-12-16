#!/bin/bash
# Trim the raw HIDDEN-GEM hits to the LAST 10,000 unique hits and give them IDs DN5-000001..DN5-010000.
#   steps/02b_trim_denovo_hits.sh RAW_HITS.smi OUT.smi [ID_PREFIX=DN5] [N=10000]
# Original: RAW = mpro-denovo-top5pct_denovo_hits.smi -> data/denovo/denovo_top5pct_10k.smi
# Why the tail: the 5% generation job asked for --tot_hits 15000 by mistake and was cancelled on purpose at
# 10,984 unique hits; the latest hits come from the most fine-tuned epochs, so the last 10,000 were kept.
# The raw file has no trailing newline: `awk 'NF'` is used instead of wc -l. Login-node safe (text only).
set -euo pipefail
SRC=$1; OUT=$2; PFX=${3:-DN5}; N=${4:-10000}
awk 'NF' "$SRC" | tail -n "$N" | awk -v p="$PFX" '{printf "%s %s-%06d\n", $1, p, NR}' > "$OUT"
wc -l "$OUT"; head -2 "$OUT"; tail -1 "$OUT"
echo "unique ids: $(cut -d' ' -f2 "$OUT" | sort -u | wc -l)  unique smiles: $(cut -d' ' -f1 "$OUT" | sort -u | wc -l)"
