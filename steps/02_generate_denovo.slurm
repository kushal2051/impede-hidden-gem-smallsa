#!/bin/bash
#SBATCH --job-name=denovo-gen
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=32G
#SBATCH --time=11-00:00:00
#SBATCH --partition=tropshalab      # CHANGE: your GPU partition and QOS (these are the UNC Longleaf values the runs used)
#SBATCH --qos=gpu_access
#SBATCH --gres=gpu:1
#SBATCH --output=logs/denovo_%j.out
#SBATCH --error=logs/denovo_%j.err
# HIDDEN-GEM generation, fine-tuned on the best QUANTILE of the core-docked library, 10k+ de novo hits.
#   source steps/env.sh
#   sbatch --export=ALL,QUANTILE=0.05 steps/02_generate_denovo.slurm      # 0.01 / 0.03 / 0.05 were run
# Needs $HG_MODEL = HIDDEN-GEM/scripts/models/pretrained_chembl.pt (see steps/env.sh). Edit the partition/qos lines above for your cluster.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
Q=${QUANTILE:-0.05}; P=$(python3 -c "print(int(round($Q*100)))")
OUT=$SLURM_SUBMIT_DIR/runs/denovo_top${P}pct; mkdir -p "$OUT"
"$HG_PYENV" hidden_gem/generate.py \
    --inpath data/scores/core_docked_scores.csv \
    --outdir "$OUT" \
    --model_path "$HG_MODEL" \
    --prefix mpro-denovo-top${P}pct \
    --score_quantile "$Q" --conf_threshold 0.6 --tot_hits 15000 \
    --save_models --use_cuda
