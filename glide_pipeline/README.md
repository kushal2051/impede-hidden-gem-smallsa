# gdock - automated Glide docking pipeline

Give it a ligand library, one or more protein PDBs, and HTVS or SP. It returns
scores, figures, an interaction fingerprint, and the top-N protein-ligand
poses ready to open in Maestro.

More than one receptor PDB turns it into an **ensemble docking** run
automatically: every receptor gets its own grid on a shared box, the library is
docked into each, and a ligand's score is its best over the ensemble.

## Two interpreters, on purpose

| half | interpreter | why |
| --- | --- | --- |
| `gdock.py` - prep, grids, LigPrep, Glide, pose export | `$SCHRODINGER/run` | the Schrodinger API and binaries live only here |
| `report.py`, `plif.py` - interactions and figures | `env_hidden_gem` | newer rdkit/matplotlib/seaborn, and no license needed to re-plot |

The handoff is plain files - `scores.csv`, an SDF of poses, receptor PDBs and a
`manifest.json` - so you can re-run the analysis as often as you like without
touching a Schrodinger token.

## Quick start

```bash
cd glide_pipeline

./submit.sh \
    -o /path/to/runs/my_run \
    -r /path/to/receptors_dir_or_pdb \
    -l /path/to/ligands.smi \
    -p SP -n 200 -c 40 --partition general
```

For a million-compound library, raise the cores and keep the chunk size:

```bash
./submit.sh -o RUNDIR -r RECDIR -l big.smi -p HTVS \
    -c 56 --partition general,tropshalab --chunk-size 25000
```

`-r` takes a single PDB or a **directory** of them (repeat the flag to mix).
`submit.sh` writes four job scripts and **prints** the `sbatch` chain; it
submits nothing unless you add `--go`.

### Where the run lands

`-o/--outdir` is optional. Leave it out and the run goes in a folder of its
own **beside the ligand library**, named `<ligand stem>_<precision>`:

```bash
./submit.sh -r RECDIR -l /path/to/hits.smi -p SP      # -> /path/to/hits_SP/
```

Pass `-o` for anywhere else. Either way the run always gets its own folder
holding `logs/`, `jobs/`, `receptors/`, `grids/`, `ligands/`, `docking/` and
`results/`, so it never scatters artifacts through a directory of your data.

Run a stage by hand instead:

```bash
module load schrodinger/2026-2
$SCHRODINGER/run gdock.py all -o RUNDIR -r REC.pdb -l LIB.smi -p SP -c 16
/path/to/env_hidden_gem/bin/python report.py -o RUNDIR
```

Every stage is resumable: it skips work already on disk unless you pass
`--force`, and the full argument list is stored in `RUNDIR/run_config.json`
so later stages need only `-o RUNDIR`.

## Stages

| stage | does |
| --- | --- |
| `init` | resolve inputs, write `run_config.json`. Cheap - runs on the login node |
| `prep` | altloc A only, drop waters + crystallisation additives, **ensemble frame check**, PrepWizard, strip the bound ligand to leave an apo receptor |
| `grid` | one Glide grid per receptor, all on one shared box |
| `ligprep` | SMILES/SDF -> 3D, Epik ionisation at pH 7.4, up to 4 stereoisomers |
| `split` | cut the prepared library into `--chunk-size` pieces (default 25000) |
| `dock` | Glide HTVS or SP, one job per **(receptor, chunk)** |
| `collect` | ensemble best-of-N scores, top-N poses, receptor PDBs, manifest |
| `report.py` | interaction fingerprint + six figures, each with its CSV |

Only `init` and `prep` write `run_config.json`; every other stage reads it, so
concurrent array tasks cannot race on it. Writes are atomic.

## Sizing

`submit.sh` queries the partition before writing anything and **refuses** a
core count no node can satisfy, rather than letting the job queue forever.
Memory is 3 GB/core for docking, 2 GB/core for LigPrep, clamped to the
partition ceiling.

| partition | largest node | usable memory |
| --- | --- | --- |
| `general` | 384 cores (but only 150 of 264 nodes have >= 48) | **227 GB** (`MaxMemPerNode`, well under physical) |
| `hov` | 384 cores | ~750 GB |
| `tropshalab` | **56 cores**, 4 nodes | ~750 GB |

So `-c 40` is comfortable on `general`; `-c 56` is the hard ceiling if
`tropshalab` is in the list. Max walltime is 11 days everywhere.

### Chunking, and why the array is over-provisioned

The number of chunks is not known until LigPrep has run, so `submit.sh` sizes
the array from an estimate (`--states-per-ligand`, default 3) and doubles it.
Each task then **strides** over the real work list from `chunks.json`, so the
estimate being wrong in either direction is harmless: no unit is skipped and
none is done twice. Verified for 5 receptors x 5 chunks against a 20-task
array - 25 units, no gaps, no duplicates.

A chunk that finishes writes `.gdock_done`. `dock.csv` alone is **not** taken
as proof of completion, because a job killed at the wall clock can leave one
behind. Resubmitting `03_dock.slurm` therefore redoes only the unfinished
chunks, and `collect` says loudly which chunks are missing instead of quietly
ranking a partial screen.

### Rough cost

Per receptor, per 25k prepared structures, at 40 cores: HTVS ~15 min,
SP ~2 h. Multiply by receptors x chunks. 10k ligands (~30k states) over 5
conformers at SP is ~2 chunks x 5 = 10 units, a few hours wall clock with the
array running them in parallel.

## Inputs

* **Ligands** `.smi`, `.csv`, `.sdf`, `.mae`. A `.smi` with no title column gets
  its rows numbered `lig0000001...`, because untitled ligands cannot be joined
  back to their scores.
* **Receptors** any protein PDB. Chain/altloc handling, additive stripping and
  capping are automatic.
* **Precision** `HTVS` or `SP`. XP is not offered - and in this build Glide's
  own `PRECISION` keyword only accepts `SP` and `HTVS` anyway.

`MAXKEEP`/`MAXREF` are deliberately left unset so Glide applies its
precision-specific defaults (HTVS 20/20, SP 5000/400). Pinning SP's 400 for an
HTVS run would make HTVS do twenty times the refinement it exists to skip.

### How the box is chosen

By default the centre is the centroid of the bound ligand found in each
receptor, averaged over the ensemble. The run log prints each one and their
spread. Two things it will tell you:

* **receptors not in a common frame** (CA RMSD > `--align-tol`, default 1 A) -
  it runs `structalign` onto the first receptor, because a shared box is
  meaningless otherwise.
* **bound ligands more than half an inner-box apart** - they may be in
  different subsites; check the centre or raise `--box-inner`.

No bound ligand anywhere? It stops and asks for `--center X,Y,Z`.

## Outputs

```
RUNDIR/
  run_config.json       every argument, so later stages need only -o
  jobs/                 the generated Slurm scripts
  logs/                 Slurm .out/.err: prep_%j, ligprep_%j,
                        dock_%A_%a (one per array task), report_%j
  receptors/ grids/ ligands/ docking/     intermediates
  results/
  scores.csv            every ligand: best score, winning conformer, spread,
                        and the per-conformer columns
  top_ligands.csv       the top N
  interactions.csv      ligand x residue x interaction type
  manifest.json
  poses/
    top_poses_<conf>_pv.maegz   receptor + that conformer's top-N poses
                                (open directly in Maestro)
    top_poses_all.sdf           every top pose, all conformers
  receptors_pdb/        prepared apo receptors, with hydrogens
  figures/              six PNGs, each with the CSV behind it
```

Schrodinger writes its own detailed logs next to each tool's output -
`ligands/library.log`, `grids/grid_<tag>.log`, and
`docking/<PREC>/<receptor>/chunk_XXXX/dock.log`. The Slurm `.out` only
captures driver stdout, so a tool failure is diagnosed in those.

| figure | question it answers |
| --- | --- |
| `f1_score_distribution` | what does the score spread look like, where does the top-N cut fall |
| `f2_conformers` | does each conformer contribute, or is one doing all the work |
| `f3_interaction_frequency` | which residues do the top ligands actually touch, and how |
| `f4_plif_heatmap` | per-ligand fingerprint - which hits share a binding mode |
| `f5_property_drift` | **is the top-N just the biggest molecules in the library** |
| `f6_efficiency` | score vs heavy-atom count, and ligand efficiency |

`f2`, `f5` and `f6` exist to catch the two most common ways a docking campaign
fools itself: one conformer carrying the whole ensemble, and GlideScore
quietly ranking by molecular size. Read them before the hit list.

## Interaction fingerprint

`plif.py` is geometric and independent of Schrodinger's atom typing - the API
silently returns nothing for a ligand without bond orders, which is easy to
miss. Criteria, all heavy-atom distances:

| type | criterion |
| --- | --- |
| hbond | N/O/S pair <= 3.5 A; D-H...A >= 120 deg when an H is present |
| hydrophobic | ligand C/S within 4.0 A of an apolar side-chain C/S |
| aromatic | ring centroid within 5.5 A of a Phe/Tyr/Trp/His ring, or of an Arg/Lys cation |
| ionic | formal charges within 4.0 A, opposite sign |
| halogen | ligand F/Cl/Br/I within 3.5 A of N/O/S |

Validated against the Mpro x0678 fragment: recovers its Glu166 and His163
H-bonds and the Cys145/Met49/Phe140 hydrophobic contacts.

## Things it will not do for you

* **Covalent warheads.** Nitriles, acrylamides, aldehydes, chloroacetamides -
  Glide SP/HTVS scores them non-covalently and will mislead you. Use Covalent
  Docking for those.
* **Receptor flexibility beyond the conformers you supply.** Glide is rigid;
  the ensemble is the approximation. IFD is the real thing, at ~0.5-3 h/ligand.
* **Oligomeric sites.** If the pocket sits at a dimer interface (Mpro's does),
  a monomer PDB leaves it artificially open. Build the biological assembly
  first.
* **Calibrated scores.** Best-over-ensemble is a minimum over N noisy
  estimates, so it is optimistically biased, and more so the more conformers
  you use. Never compare an ensemble score against a single-structure score.
  Dock a decoy set through the same ensemble if you need calibration.
