Plot and check scripts from the original project. They were written against the original directory tree
(`<MPRO_ROOT>/runs/<run>/results/scores.csv`, `<MPRO_ROOT>/mpro-denovo-top1pct/...`, receptor PDBs at the root).
`export MPRO_ROOT=/path/to/that/tree` before running; paths were de-hardcoded but the layout was not changed,
and the scripts were not re-run from this repo. `results/` here mirrors the per-run outputs they read.
