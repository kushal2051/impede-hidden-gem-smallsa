# Source me from the repo root:  source steps/env.sh
# Edit the three values marked CHANGE for your cluster.
export REPO=$(pwd)
export GDOCK_MODULE=${GDOCK_MODULE:-schrodinger/2026-2}                     # CHANGE: your Schrodinger module
export GDOCK_PYENV=${GDOCK_PYENV:-$HOME/miniforge3/envs/env_hidden_gem/bin/python}  # CHANGE: python with rdkit/pandas/matplotlib
export HG_PYENV=${HG_PYENV:-$GDOCK_PYENV}                                   # CHANGE: python with torch (generate.py), can be the same env
# Anchor used for every run: carbonyl-N-3-pyridyl, SCHRODINGER SMARTS (D counts explicit H, so no [aD2])
export CORE_SMARTS='O=*~*~a1aa[$([c;H1]),$([n;X2]),$([n+;H1])][$([n;X2]),$([n+;H1])][$([c;H1]),$([n;X2]),$([n+;H1])]1'
export CENTER=7.47,-0.41,21.93                                              # grid centre used for all runs
# HIDDEN-GEM generation needs its pretrained model; it ships in the HIDDEN-GEM repo, not here:
#   git clone https://github.com/molecularmodelinglab/HIDDEN-GEM        (file: scripts/models/pretrained_chembl.pt)
export HIDDEN_GEM_DIR=${HIDDEN_GEM_DIR:-$HOME/HIDDEN-GEM}                   # CHANGE: where you cloned it
export HG_MODEL=${HG_MODEL:-$HIDDEN_GEM_DIR/scripts/models/pretrained_chembl.pt}
