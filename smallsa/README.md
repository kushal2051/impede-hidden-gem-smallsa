# smallsa/ — constrained-run SmallSA scripts

Scripts that produced the **constrained** de novo -> SmallSA analog set (`data/similarity_search/run3000_*`):
the top core-constrained de novo hits are used as SmallSA queries, and every returned analog must keep the
carbonyl-N-3-pyridyl anchor (`pharmacophore.json`) before it is collected and re-docked with the core constraint.

| file | what |
|---|---|
| `make_smiles_csv.py` | Builds the query CSV (`id,smiles`) from a result folder's `top_ligands.csv` + `denovo_top200.csv`. |
| `collect_hits.py` | Search SmallSA -> drop seen/duplicate/near-copy -> pharmacophore filter -> repeat with deeper `n` (and `--expand`) until `--target` unique analogs. Writes `<prefix>_collected.csv`, `_rejected.csv`, `_summary.json`. |
| `pharmacophore.json` | The only filter: SMARTS `O=*~*~a1aa[aD2][nD2][aD2]1` (the docking anchor). |
| `run.sh` | Wrapper: `./run.sh [target] [prefix] [result_dir]` runs the two scripts above. |
| `make_docking_figures.py` | Figures f1–f5 for the re-docked analogs (scores, per-receptor conformers, ProLIF interactions, property drift). Needs Schrodinger `structconvert`. |

Setup: the SmallSA server is external. Set `SMALLSA_URL` to its batch endpoint (e.g. `https://<host>:8000/api/search/batch`)
and `PY` to a Python with RDKit + requests if `python3` lacks them. The server caps hits at 96 per query.
Run from this folder, with a result dir containing `top_ligands.csv` and `denovo_top200.csv`.
