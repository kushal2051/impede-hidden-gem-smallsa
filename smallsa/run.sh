#!/usr/bin/env bash
# Collect N unique SmallSA analogs that contain the pharmacophore (pharmacophore.json).
# Loops: search -> pharmacophore filter -> de-duplicate -> search deeper, until N are found.
# Usage: ./run.sh [target] [prefix] [result_dir]
#   target      unique compounds wanted                (default 1600)
#   prefix      output name -> <dir>/<prefix>_collected.csv / _rejected.csv / _summary.json  (default final)
#   result_dir  folder with top_ligands.csv + denovo_top200.csv  (default constrainted-5pct-denovo-result)
# If deeper search tops out (server caps 96 hits/query), collected compounds are used as new queries.
# Needs Tailscale (the SmallSA server is on the SmallSA host (set SMALLSA_URL)). Server limit is 96 hits per query.
set -euo pipefail
cd "$(dirname "$0")"
TARGET="${1:-1600}"; PREFIX="${2:-final}"; DIR="${3:-constrainted-5pct-denovo-result}"
case "$TARGET" in (*[!0-9]*|"") echo "usage: ./run.sh [target] [prefix] [result_dir]  (target is a number)"; exit 1;; esac
PY="${PY:-python3}"      # python with RDKit + requests (override with PY=...)

if [ -e "$DIR/${PREFIX}_collected.csv" ]; then
  echo "$DIR/${PREFIX}_collected.csv already exists; pick another prefix (./run.sh $TARGET new_name) or move it first."
  exit 1
fi

python3 make_smiles_csv.py "$DIR"
"$PY" collect_hits.py "$DIR/top_ligands_smiles.csv" "$DIR/$PREFIX" \
  --pharm pharmacophore.json --library real1600m --target "$TARGET" --max-n 96 --expand
