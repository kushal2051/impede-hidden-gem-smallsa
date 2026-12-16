#!/bin/bash
# submit.sh - size and write the Slurm job chain for a gdock run, then print
# the sbatch commands. It submits NOTHING unless you pass --go.
#
#   ./submit.sh -o RUNDIR -r REC.pdb|DIR [-r ...] -l LIB.smi [-p SP|HTVS] [opts]
#
#   -o / --outdir DIR     run directory. Default: a folder named
#                         <ligand stem>_<precision> beside the ligand file.
#   -c / --cores N        cores per docking job      (default 40)
#   --ligprep-cores N     cores for ligand prep      (default = --cores)
#   --partition LIST      Slurm partition(s)         (default general)
#   --chunk-size N        prepared structures per dock job (default 25000)
#   --states-per-ligand F expected LigPrep expansion, for sizing (default 3)
#   --go                  actually submit the chain
#
# Unrecognised options are forwarded to gdock.py (--center, --keep-waters,
# --box-inner, --top-n, --stereo, ...).
set -euo pipefail
trap 'rc=$?; [[ $rc -ne 0 ]] && echo "submit.sh: failed at line $LINENO (exit $rc)" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PYENV=${GDOCK_PYENV:-python3}
MODULE=${GDOCK_MODULE:-schrodinger/2026-2}

OUTDIR=""; LIG=""; PREC="SP"; GO=0
CORES=40; LPCORES=""; PART="general"; CHUNK=25000; STATES=3
RECS=(); PASS=()
while [[ $# -gt 0 ]]; do
  case $1 in
    -o|--outdir)        OUTDIR=$2; shift 2;;
    -l|--ligands)       LIG=$2;    shift 2;;
    -p|--precision)     PREC=$2;   shift 2;;
    -r|--receptor)      RECS+=("$2"); PASS+=(-r "$2"); shift 2;;
    -c|--cores)         CORES=$2;  shift 2;;
    --ligprep-cores)    LPCORES=$2; shift 2;;
    --partition)        PART=$2;   shift 2;;
    --chunk-size)       CHUNK=$2;  shift 2;;
    --states-per-ligand) STATES=$2; shift 2;;
    --go)               GO=1; shift;;
    *)                  PASS+=("$1"); shift;;
  esac
done
LPCORES=${LPCORES:-$CORES}
[[ -n $LIG && ${#RECS[@]} -gt 0 ]] || { sed -n '2,20p' "$0"; exit 1; }
# Default run directory: a folder of its own beside the ligand library, so a
# run never scatters logs/jobs/receptors/grids/docking/results through the
# directory holding the user's data.
if [[ -z $OUTDIR ]]; then
  ligstem=$(basename "$LIG")
  ligstem=${ligstem%.gz}
  ligstem=${ligstem%.*}
  OUTDIR="$(cd "$(dirname "$LIG")" && pwd)/${ligstem}_${PREC}"
  echo "no -o given; using $OUTDIR"
fi
[[ $PREC == HTVS || $PREC == SP ]] || { echo "ERROR: precision must be HTVS or SP"; exit 1; }
[[ -r $LIG ]] || { echo "ERROR: cannot read ligand file $LIG"; exit 1; }

# ---------------------------------------------------------------- sizing ----
# Hard per-node limits, queried rather than assumed: asking for more cores
# than any node in the partition has means the job never starts, and asking
# for more memory than MaxMemPerNode is rejected outright.
# Both limits come from sinfo: some partitions are visible to sinfo but not
# to "scontrol show partition" (tropshalab is one), and a failing scontrol in
# a pipefail shell would abort the script before any guard could fire.
maxcpu=0; maxmem=0
for pp in ${PART//,/ }; do
  while read -r c m; do
    c=${c%%+*}; m=${m%%+*}            # sinfo prints "48+" for mixed nodes
    [[ $c =~ ^[0-9]+$ ]] || continue
    [[ $m =~ ^[0-9]+$ ]] || m=0
    (( c > maxcpu )) && maxcpu=$c
    (( m > maxmem )) && maxmem=$m
  done < <(sinfo -h -N -p "$pp" -o "%c %m" 2>/dev/null || true)
done
# MaxMemPerNode, when the scheduler publishes it, is the real ceiling and is
# often well below the node's physical RAM.
for pp in ${PART//,/ }; do
  mm=$(scontrol show partition "$pp" 2>/dev/null | tr ' ' '\n' \
        | sed -n 's/^MaxMemPerNode=//p' | head -1 || true)
  if [[ $mm =~ ^[0-9]+$ ]] && (( mm < maxmem )); then maxmem=$mm; fi
done
(( maxcpu == 0 )) && { echo "ERROR: partition '$PART' not found"; exit 1; }
if (( CORES > maxcpu )); then
  echo "ERROR: --cores $CORES exceeds the largest node in '$PART' ($maxcpu cores)."
  echo "       The job would queue forever. Lower --cores or add a partition."
  exit 1
fi
if (( LPCORES > maxcpu )); then
  echo "ERROR: --ligprep-cores $LPCORES exceeds $maxcpu cores in '$PART'."; exit 1
fi

# Glide runs one subjob per core; ~3 GB each is comfortable for drug-sized
# ligands. Clamp to what the partition will actually accept.
memgb() { local want=$1 floor=$2; (( want < floor )) && want=$floor
          if (( maxmem > 0 )); then local cap=$(( maxmem / 1024 - 4 ))
            (( want > cap )) && want=$cap; fi; echo "$want"; }
DOCK_MEM=$(memgb $(( CORES * 3 )) 32)
LP_MEM=$(memgb $(( LPCORES * 2 )) 24)

NREC=0
for r in "${RECS[@]}"; do
  if [[ -d $r ]]; then NREC=$(( NREC + $(find "$r" -maxdepth 1 -name '*.pdb' | wc -l) ))
  else NREC=$(( NREC + 1 )); fi
done
(( NREC > 0 )) || { echo "ERROR: no .pdb receptors found"; exit 1; }
NLIG=$(grep -cve '^[[:space:]]*$' "$LIG" || true)

# Expected prepared structures -> chunks. Over-provision the array by 2x: the
# real count is only known after LigPrep, and each task strides over the true
# work list at runtime, so an over- or under-estimate both stay correct.
NSTATE=$(awk -v n="$NLIG" -v s="$STATES" 'BEGIN{printf "%d", n*s}')
NCHUNK=$(awk -v n="$NSTATE" -v c="$CHUNK" 'BEGIN{printf "%d", (n+c-1)/c}')
(( NCHUNK < 1 )) && NCHUNK=1
ARRAY=$(( NREC * NCHUNK * 2 ))
(( ARRAY > 1000 )) && ARRAY=1000

# Wall clock per dock task: one chunk on $CORES cores. HTVS ~1.5 s/structure/
# core, SP ~12 s (MAXREF differs 20 vs 400, which is most of the gap).
PER=$([[ $PREC == HTVS ]] && echo 1.5 || echo 12)
DOCK_H=$(awk -v c="$CHUNK" -v p="$PER" -v n="$CORES" \
  'BEGIN{h=(c*p)/(n*3600); h=int(h*2)+2; if(h>264)h=264; print h}')
LP_H=$(awk -v n="$NSTATE" -v c="$LPCORES" \
  'BEGIN{h=(n*2.0)/(c*3600); h=int(h*2)+1; if(h>264)h=264; print h}')
OUTDIR=$(readlink -m "$OUTDIR")   # -m: parent need not exist yet
mkdir -p "$OUTDIR" || { echo "ERROR: cannot create $OUTDIR"; exit 1; }
LIG=$(readlink -f "$LIG")

cat <<SUM
run         $OUTDIR
receptors   $NREC          ligands $NLIG
precision   $PREC          expected prepared structures ~$NSTATE (x$STATES)
chunks      ~$NCHUNK of $CHUNK   ->  array 0-$((ARRAY-1)) (2x over-provisioned)
cores       dock $CORES (${DOCK_MEM}G) · ligprep $LPCORES (${LP_MEM}G)
partition   $PART   (largest node $maxcpu cores, MaxMemPerNode $((maxmem/1024))G)
walltime    prep $(( NREC / 4 + 4 ))h · ligprep ${LP_H}h · dock ${DOCK_H}h per chunk
SUM
mkdir -p "$OUTDIR/logs" "$OUTDIR/jobs"

# Write run_config.json now, on the login node: it is pure argument parsing,
# and it means prep and ligprep can start in parallel without racing to
# create it.
module load $MODULE
$SCHRODINGER/run "$HERE/gdock.py" init -o "$OUTDIR" "${PASS[@]}" \
    -l "$LIG" -p "$PREC" --chunk-size "$CHUNK" >/dev/null
echo "wrote       $OUTDIR/run_config.json"

# $6 (optional) holds extra #SBATCH lines, e.g. --array. They must land
# BEFORE the preamble or Slurm silently ignores them.
hdr() { cat <<H
#!/bin/bash
#SBATCH --job-name=$1
#SBATCH --partition=$PART
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$2
#SBATCH --mem=${3}G
#SBATCH --time=$4:00:00
#SBATCH --output=$OUTDIR/logs/$5
#SBATCH --error=$OUTDIR/logs/${5%.out}.err
${6:-}
H
cat <<'H'
set -euo pipefail
H
echo "module load $MODULE"
}

PREP_H=$(( NREC / 4 + 4 ))
{ hdr gd_prep 5 24 "$PREP_H" 'prep_%j.out'
  echo "\$SCHRODINGER/run $HERE/gdock.py prep -o '$OUTDIR'"
  echo "\$SCHRODINGER/run $HERE/gdock.py grid -o '$OUTDIR'"
} > "$OUTDIR/jobs/01_prep_grid.slurm"

{ hdr gd_ligprep "$LPCORES" "$LP_MEM" "$LP_H" 'ligprep_%j.out'
  echo "\$SCHRODINGER/run $HERE/gdock.py ligprep -o '$OUTDIR' -c \$SLURM_CPUS_PER_TASK"
  echo "\$SCHRODINGER/run $HERE/gdock.py split   -o '$OUTDIR'"
} > "$OUTDIR/jobs/02_ligprep_split.slurm"

{ hdr gd_dock "$CORES" "$DOCK_MEM" "$DOCK_H" 'dock_%A_%a.out' \
      "#SBATCH --array=0-$((ARRAY-1))"
  cat <<DOCK

# The true work list is (receptor, chunk) pairs, known only after split.
# Stride over it so this stays correct whether the array was over- or
# under-provisioned.
mapfile -t WORK < <(\$SCHRODINGER/run $HERE/gdock.py list-tags -o '$OUTDIR')
TOTAL=\${#WORK[@]}
echo "task \$SLURM_ARRAY_TASK_ID of array $ARRAY; \$TOTAL (receptor,chunk) units"
did=0
for ((i = SLURM_ARRAY_TASK_ID; i < TOTAL; i += $ARRAY)); do
  read -r TAG CI <<< "\${WORK[\$i]}"
  echo "--- unit \$i: receptor \$TAG chunk \$CI ---"
  \$SCHRODINGER/run $HERE/gdock.py dock -o '$OUTDIR' \\
      --only "\$TAG" --chunk "\$CI" -c \$SLURM_CPUS_PER_TASK
  did=\$((did + 1))
done
echo "task \$SLURM_ARRAY_TASK_ID completed \$did unit(s)"
DOCK
} > "$OUTDIR/jobs/03_dock.slurm"

{ hdr gd_report 8 48 8 'report_%j.out'
  echo "\$SCHRODINGER/run $HERE/gdock.py collect -o '$OUTDIR'"
  echo "$PYENV $HERE/report.py -o '$OUTDIR'"
} > "$OUTDIR/jobs/04_report.slurm"

chmod +x "$OUTDIR"/jobs/*.slurm
echo
echo "job scripts -> $OUTDIR/jobs/"
echo
echo "submit with:"
cat <<TXT
  cd $OUTDIR/jobs
  A=\$(sbatch --parsable 01_prep_grid.slurm)
  B=\$(sbatch --parsable 02_ligprep_split.slurm)
  C=\$(sbatch --parsable --dependency=afterok:\$A:\$B 03_dock.slurm)
  D=\$(sbatch --parsable --dependency=afterok:\$C 04_report.slurm)
  echo "prep \$A  ligprep \$B  dock \$C  report \$D"
TXT
echo
echo "re-running 03_dock.slurm later only redoes chunks with no .gdock_done,"
echo "so a partial failure is fixed by resubmitting it."

if [[ $GO == 1 ]]; then
  cd "$OUTDIR/jobs"
  A=$(sbatch --parsable 01_prep_grid.slurm)
  B=$(sbatch --parsable 02_ligprep_split.slurm)
  C=$(sbatch --parsable --dependency=afterok:$A:$B 03_dock.slurm)
  D=$(sbatch --parsable --dependency=afterok:$C 04_report.slurm)
  echo; echo "SUBMITTED  prep $A  ligprep $B  dock $C  report $D"
fi
