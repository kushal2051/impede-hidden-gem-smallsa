#!/usr/bin/env python3
"""How many ligands in a .smi contain the core? Run BEFORE docking to know how many will survive CORE_FILTER.

    python3 count_core_matches.py ligands.smi --smarts '<core SMARTS>'
Needs rdkit. RDKit and Schrodinger agree on this style of SMARTS for ~99% of molecules (tautomers such as
pyridones are the usual disagreement, since LigPrep/Epik may change the aromatic pattern).
"""
import argparse

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser()
ap.add_argument("smi")
ap.add_argument("--smarts", required=True)
a = ap.parse_args()
patt = Chem.MolFromSmarts(a.smarts)
if patt is None:
    raise SystemExit("could not parse the SMARTS")
n = hit = bad = 0
for line in open(a.smi):
    parts = line.split()
    if not parts or parts[0].startswith("#"):
        continue
    n += 1
    m = Chem.MolFromSmiles(parts[0])
    if m is None:
        bad += 1
    elif m.HasSubstructMatch(patt):
        hit += 1
print(f"{hit} of {n} ligands contain the core ({100 * hit / max(n, 1):.1f}%); {bad} SMILES did not parse")
