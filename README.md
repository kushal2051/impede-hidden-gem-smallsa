# impede-hidden-gem-smallsa

Reproduces the SARS-CoV-2 Mpro **core-constrained docking -> HIDDEN-GEM de novo -> SmallSA similarity search** loop
(IMPEDE project). Every docking step pins an anchor to a reference ligand; nothing is docked freely.

```
2d_stage_clean.smi (~76k docked)  --core-constrained Glide SP, 5 receptors-->  core_docked_scores.csv
   --HIDDEN-GEM generate.py, bias set = best 1/3/5 % by score-->  de novo hits (top5pct: 10,000 used)
   --core-constrained Glide SP-->  best de novo hits (top 200)
   --SmallSA similarity search (external)-->  run3000_unique.smi (3,000 analogs)
   --core-constrained Glide SP-->  simhits_core
```

The anchor is carbonyl-N-3-pyridyl: `O=*~*~a1aa[...][...][...]1` (full SMARTS in `steps/env.sh`), pinned to the
XChem **x0678_best** ligand (`data/reference/x0678_best_LIG.mae`, residue `LIG`) with core RMSD <= 0.5 A.
Ligands without the core are skipped (`CORE_FILTER YES`), so scores.csv has fewer rows than the input.
Glide SP, Epik pH 7.4, <= 4 stereoisomers, box inner 10 / outer 20 A at (7.47, -0.41, 21.93), best over the
5 receptors (x0387, x0397, x0426, x0678_best, x1093; lower score is better).

## Layout

| path | what |
|---|---|
| `glide_pipeline/` | `gdock.py` (prep, grid, LigPrep, Glide, collect), `report.py`, `plif.py`, `submit.sh`; `helpers/` = make_ref_ligand, add_core_constraint, count_core_matches. Its README documents the stages. |
| `hidden_gem/` | `generate.py` from [HIDDEN-GEM](https://github.com/molecularmodelinglab/HIDDEN-GEM) (Apache-2.0, `LICENSE`), `environment.yaml` (the env used). |
| `steps/` | `env.sh`, `01_prepare_core_run.sh`, `02_generate_denovo.slurm`. |
| `data/` | inputs, all small: receptors, reference ligand, library, `core_docked_scores.csv`, bias sets, de novo hits, similarity-search hits. |
| `results/` | what the original runs produced, to compare against: `scores.csv`, top ligands, manifests, interactions, figures, run_config.json, `.out` logs, `summary.csv`. **No poses.** |
| `analysis/` | plot scripts, `extract_top_ligands.py`. See `analysis/README.md`. |

## Needs (not in git)

* Schrodinger with a license (LigPrep, Glide, PrepWizard). `module load schrodinger/2026-2` was used.
* Python env with rdkit/pandas/matplotlib (`GDOCK_PYENV`), and one with torch + sklearn for `generate.py` (`environment.yaml`).
* `data/models/pretrained_chembl.pt` (68 MB) from the HIDDEN-GEM repo, `scripts/models/`. Not committed.
* The SmallSA service/index for the similarity search (step 4 below); it is not scripted here.

## Steps

All from the repo root after `source steps/env.sh` (edit the CHANGE lines first). Docking stages are Slurm
jobs: the prepare script **writes** the chain and prints it; you submit it.

1. **Dock the library** (reproduces `results/2d_stage_core`):
   `steps/01_prepare_core_run.sh 2d_stage_core data/library/2d_stage_clean.smi 25000`, then submit the printed
   `runs/2d_stage_core/jobs/01..04` in order (prep+grid, ligprep+split, dock array, report).
   `core_docked_scores.csv` (columns title, SMILES, Score; 75,999 ligands) is this run's best score joined to its SMILES, shipped in `data/scores/`.
2. **Generate** (GPU): `sbatch --export=ALL,QUANTILE=0.05 steps/02_generate_denovo.slurm` (also 0.01, 0.03).
   Generation is stochastic, so expect the same size and scores, not the same molecules; `data/denovo/` holds the originals.
   The 5% job was cancelled on purpose at 10,984 unique hits (`--tot_hits 15000` was a mistake; 10k was wanted).
   Then trim: `steps/02b_trim_denovo_hits.sh RAW_hits.smi data/denovo/denovo_top5pct_10k.smi` keeps the **last** 10,000 hits
   (a fixed cut, not a quality filter: generate.py fine-tunes once, then samples from that one frozen model) and adds IDs `DN5-000001..010000`. Verified: reproduces the shipped file byte for byte.
3. **Dock the de novo set**: `steps/01_prepare_core_run.sh denovo_top5pct_core data/denovo/denovo_top5pct_10k.smi 5000`.
   Result: 9,458 scored (`results/denovo_top5pct_core`).
4. **Similarity search** around the top de novo hits with SmallSA (external). Inputs and outputs are in
   `data/similarity_search/` (`run3000_collected.csv` has the round/expand bookkeeping, `run3000_unique.smi` the 3,000 ligands).
5. **Dock the analogs**: `steps/01_prepare_core_run.sh simhits_core data/similarity_search/run3000_unique.smi 500`.

Each run reuses the same grids settings; the shipped `results/*/run_config.json` are the exact original configs.

## Known gaps

* The SmallSA query/expansion driver is not in this repo.
* `analysis/` scripts read the original directory layout via `MPRO_ROOT`; they have not been re-run from this repo.
* `steps/01_prepare_core_run.sh` and `02_generate_denovo.slurm` are new wrappers and have **not been run end to end**; the logic is
  what the original jobs did, but test on a small ligand file first.
