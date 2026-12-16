#!/bin/bash
# Writes (does NOT submit) the core-constrained docking chain for one ligand set.
#   source steps/env.sh
#   steps/01_prepare_core_run.sh NAME LIGANDS.smi CHUNK_SIZE
# Presets used in this project:
#   2d_stage_core         data/library/2d_stage_clean.smi              25000
#   denovo_top5pct_core   data/denovo/denovo_top5pct_10k.smi            5000
#   simhits_core          data/similarity_search/run3000_unique.smi      500
# What it does: submit.sh (writes runs/NAME/run_config.json + jobs/, prints the sbatch chain), then
# turns the core constraint on with the shipped x0678_best reference ligand (core RMSD <= 0.5 A),
# same box as the original runs (inner 10 / outer 20, centre $CENTER).
# Set PARTITION=general,yourqueue to change the partition(s). Login-node safe: argument parsing and file writing only. Afterwards read the printed chain and
# submit it yourself, in order: 01_prep_grid -> 02_ligprep_split -> 03_dock -> 04_report.
set -euo pipefail
NAME=$1; LIG=$2; CHUNK=$3
: "${REPO:?source steps/env.sh first}"
[[ $LIG == /* ]] || LIG=$REPO/$LIG      # LIGANDS may be absolute or relative to the repo root
RUN=$REPO/runs/$NAME
module load "$GDOCK_MODULE" 2>/dev/null || true     # submit.sh calls $SCHRODINGER/run to write the config
"$REPO/glide_pipeline/submit.sh" -o "$RUN" -r "$REPO/data/receptors" -l "$LIG" -p SP \
    -c 8 --partition "${PARTITION:-general}" --chunk-size "$CHUNK" \
    --center "$CENTER" --box-inner 10 --box-outer 20 --stereo 4 --top-n 200
mkdir -p "$RUN/ref"; cp "$REPO/data/reference/x0678_best_LIG.mae" "$RUN/ref/"
"$GDOCK_PYENV" "$REPO/glide_pipeline/helpers/add_core_constraint.py" "$RUN" \
    --smarts "$CORE_SMARTS" --ref "$RUN/ref/x0678_best_LIG.mae" --core-rmsd 0.5 --lig-vscale 0.8
"$GDOCK_PYENV" "$REPO/glide_pipeline/helpers/count_core_matches.py" "$LIG" --smarts "$CORE_SMARTS" || true
