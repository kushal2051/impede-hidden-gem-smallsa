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
| `make_similarity_figure.py` | f6: query-vs-hit similarity (all hits, closest hit per query, by rank) from `<prefix>_collected.csv`. |
| `make_hits_structures_figure.py` | f7: each query next to its nearest collected hits (structures). Needs RDKit + matplotlib. |

Setup: the SmallSA server is external. Set `SMALLSA_URL` to its batch endpoint (e.g. `https://<host>:8000/api/search/batch`)
and `PY` to a Python with RDKit + requests if `python3` lacks them. The server caps hits at 96 per query.
Defaults point at this repo (`../results/denovo_top5pct_core`, `../data/similarity_search/`). `make_docking_figures.py` needs `module load schrodinger/2026-2` (it reads `$SCHRODINGER`).
Run from this folder, with a result dir containing `top_ligands.csv` and `denovo_top200.csv`.

Figures f6/f7 for the collected set (run from the folder holding the CSVs):

```bash
python3 make_similarity_figure.py run3000_collected.csv figures/run3000_f6_hit_similarity --n-queries 200
python3 make_hits_structures_figure.py --hits-file run3000_collected.csv --queries-file top_ligands_smiles.csv --out figures/run3000_f7_query_vs_hits
```

Other library / ID preference: `collect_hits.py --library combined_instock --prefer-prefix Z` searches the 12M in-stock set
(`GET /api/libraries` lists the names) and, when several IDs share one structure, keeps the Enamine `Z*` ID.
