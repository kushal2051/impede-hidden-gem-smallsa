"""Geometric protein-ligand interaction fingerprint.

Deliberately independent of Schrodinger's atom typing: it works from
coordinates, elements and (for rings/charges) RDKit perception of the docked
pose. That means the whole analysis half runs in a plain conda env with no
Schrodinger license, and the criteria are explicit rather than opaque.

Criteria (heavy-atom distances, standard medicinal-chemistry cutoffs):

  hbond        N/O/S donor-acceptor pair <= 3.5 A; if an H is present on the
               donor, also require D-H...A >= 120 deg
  hydrophobic  ligand C/S within 4.0 A of an apolar side-chain C/S
  aromatic     ligand aromatic ring centroid within 5.5 A of a Phe/Tyr/Trp/His
               ring centroid (pi-pi), or of an Arg/Lys cationic N (pi-cation)
  ionic        formally charged ligand atom within 4.0 A of an opposite-charge
               protein group
  halogen      ligand F/Cl/Br/I within 3.5 A of protein N/O/S

Interaction type order is fixed - it drives the categorical colour slots in the
figures, so it must not be reordered by frequency.
"""
import numpy as np

TYPES = ["hbond", "hydrophobic", "aromatic", "ionic", "halogen"]

HBOND_MAX = 3.5
HBOND_MIN_ANGLE = 120.0
HPHOB_MAX = 4.0
AROM_MAX = 5.5
IONIC_MAX = 4.0
HALOGEN_MAX = 3.5

POLAR = {"N", "O", "S"}
HALOGENS = {"F", "CL", "BR", "I"}
APOLAR_RES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR",
              "CYS"}
BACKBONE = {"N", "CA", "C", "O", "OXT"}

# Aromatic ring atom names, by residue
RING_ATOMS = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HID": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIE": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIP": ["CG", "ND1", "CD2", "CE1", "NE2"],
}
# Charged protein groups: residue -> (atom names, sign)
CHARGED = {
    "ASP": (["OD1", "OD2"], -1), "GLU": (["OE1", "OE2"], -1),
    "ARG": (["NE", "NH1", "NH2"], +1), "LYS": (["NZ"], +1),
    "HIP": (["ND1", "NE2"], +1),
}
CATION_PI = {"ARG": ["NE", "NH1", "NH2"], "LYS": ["NZ"],
             "HIP": ["ND1", "NE2"]}

AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
          "THR TRP TYR VAL MSE HID HIE HIP CYX ASH GLH LYN".split())


class Receptor:
    """Protein atoms plus the derived groups the criteria need."""

    def __init__(self, pdb_path):
        self.atoms = []          # (chain, resnum, resname, name, element, idx)
        coords = []
        for line in open(pdb_path, errors="replace"):
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if line[16] not in (" ", "A"):
                continue
            res = line[17:20].strip().upper()
            if res not in AA3:
                continue
            name = line[12:16].strip().upper()
            el = (line[76:78].strip() or name[0]).upper()
            try:
                xyz = (float(line[30:38]), float(line[38:46]),
                       float(line[46:54]))
            except ValueError:
                continue
            self.atoms.append((line[21], line[22:26].strip(), res, name, el,
                               len(coords)))
            coords.append(xyz)
        if not self.atoms:
            raise ValueError(f"{pdb_path}: no protein atoms parsed")
        self.xyz = np.asarray(coords, dtype=float)
        self.n_h = sum(1 for a in self.atoms if a[4] == "H")
        self._build_groups()

    def label(self, a):
        return f"{a[2].title()}{a[1]}" + (f":{a[0]}" if a[0].strip() else "")

    def _build_groups(self):
        self.polar_idx, self.hphob_idx, self.halo_acc_idx = [], [], []
        self.charged = {+1: [], -1: []}
        self.cation_pi, self.rings = [], []
        self.h_on = {}   # heavy atom row -> [H rows]
        byres = {}
        for a in self.atoms:
            ch, num, res, name, el, i = a
            byres.setdefault((ch, num, res), {})[name] = i
            if el in POLAR:
                self.polar_idx.append(i)
                self.halo_acc_idx.append(i)
            if el in ("C", "S") and res in APOLAR_RES and name not in BACKBONE:
                self.hphob_idx.append(i)
        # attach hydrogens to their nearest heavy atom within 1.3 A
        h_rows = [a[5] for a in self.atoms if a[4] == "H"]
        heavy = [a[5] for a in self.atoms if a[4] != "H"]
        if h_rows and heavy:
            hv = self.xyz[heavy]
            for h in h_rows:
                d = np.linalg.norm(hv - self.xyz[h], axis=1)
                j = int(np.argmin(d))
                if d[j] <= 1.3:
                    self.h_on.setdefault(heavy[j], []).append(h)
        for (ch, num, res), names in byres.items():
            if res in CHARGED:
                ats, sign = CHARGED[res]
                for n in ats:
                    if n in names:
                        self.charged[sign].append(names[n])
            # N-/C-termini are charged too, but PrepWizard caps them by default
            if res in CATION_PI:
                rows = [names[n] for n in CATION_PI[res] if n in names]
                if rows:
                    self.cation_pi.append(
                        (self.xyz[rows].mean(axis=0),
                         f"{res.title()}{num}" + (f":{ch}" if ch.strip() else "")))
            if res in RING_ATOMS:
                rows = [names[n] for n in RING_ATOMS[res] if n in names]
                if len(rows) >= 5:
                    self.rings.append(
                        (self.xyz[rows].mean(axis=0),
                         f"{res.title()}{num}" + (f":{ch}" if ch.strip() else "")))
        self.polar_idx = np.asarray(self.polar_idx, dtype=int)
        self.hphob_idx = np.asarray(self.hphob_idx, dtype=int)


class LigandGeom:
    """Only what the criteria need, so the detector is testable without RDKit."""

    def __init__(self, elements, coords, ring_centroids=None, charges=None,
                 h_on=None, title=""):
        self.el = [e.upper() for e in elements]
        self.xyz = np.asarray(coords, dtype=float)
        self.rings = [np.asarray(r, dtype=float) for r in (ring_centroids or [])]
        self.charges = charges if charges is not None else [0] * len(self.el)
        self.h_on = h_on or {}
        self.title = title


def from_rdkit(mol, conf_id=-1, title=""):
    from rdkit import Chem
    conf = mol.GetConformer(conf_id)
    xyz = conf.GetPositions()
    el = [a.GetSymbol() for a in mol.GetAtoms()]
    charges = [a.GetFormalCharge() for a in mol.GetAtoms()]
    h_on = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() == "H":
            for nb in a.GetNeighbors():
                h_on.setdefault(nb.GetIdx(), []).append(a.GetIdx())
    rings = []
    ri = mol.GetRingInfo()
    for ring in ri.AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            rings.append(xyz[list(ring)].mean(axis=0))
    return LigandGeom(el, xyz, rings, charges, h_on,
                      title or mol.GetProp("_Name") if mol.HasProp("_Name") else title)


def _angle(a, b, c):
    """Angle a-b-c in degrees."""
    v1, v2 = a - b, c - b
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 == 0 or n2 == 0:
        return 180.0
    cos = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(np.degrees(np.arccos(cos)))


def detect(lig, rec):
    """Return a set of (residue_label, interaction_type) for one pose."""
    found = set()
    lx = lig.xyz

    # ---- hbond: polar heavy atoms on both sides, with an angle check when
    #      hydrogens are available on either partner.
    lig_polar = [i for i, e in enumerate(lig.el) if e in POLAR]
    if len(lig_polar) and len(rec.polar_idx):
        d = np.linalg.norm(lx[lig_polar][:, None, :] -
                           rec.xyz[rec.polar_idx][None, :, :], axis=2)
        for ii, jj in zip(*np.where(d <= HBOND_MAX)):
            li, rj = lig_polar[ii], int(rec.polar_idx[jj])
            ok = True
            # ligand as donor
            for h in lig.h_on.get(li, []):
                ok = _angle(lx[li], lx[h], rec.xyz[rj]) >= HBOND_MIN_ANGLE
                if ok:
                    break
            if not ok:
                # receptor as donor
                for h in rec.h_on.get(rj, []):
                    ok = _angle(rec.xyz[rj], rec.xyz[h], lx[li]) >= HBOND_MIN_ANGLE
                    if ok:
                        break
            if ok:
                found.add((rec.label(rec.atoms[rj]), "hbond"))

    # ---- hydrophobic
    lig_c = [i for i, e in enumerate(lig.el) if e in ("C", "S")]
    if len(lig_c) and len(rec.hphob_idx):
        d = np.linalg.norm(lx[lig_c][:, None, :] -
                           rec.xyz[rec.hphob_idx][None, :, :], axis=2)
        for jj in np.unique(np.where(d <= HPHOB_MAX)[1]):
            found.add((rec.label(rec.atoms[int(rec.hphob_idx[jj])]),
                       "hydrophobic"))

    # ---- aromatic: pi-pi and pi-cation
    for rc in lig.rings:
        for cen, lab in rec.rings:
            if np.linalg.norm(rc - cen) <= AROM_MAX:
                found.add((lab, "aromatic"))
        for cen, lab in rec.cation_pi:
            if np.linalg.norm(rc - cen) <= AROM_MAX:
                found.add((lab, "aromatic"))
    # ligand cation to protein aromatic ring
    for i, q in enumerate(lig.charges):
        if q > 0:
            for cen, lab in rec.rings:
                if np.linalg.norm(lx[i] - cen) <= AROM_MAX:
                    found.add((lab, "aromatic"))

    # ---- ionic
    for i, q in enumerate(lig.charges):
        if q == 0:
            continue
        for row in rec.charged[-1 if q > 0 else +1]:
            if np.linalg.norm(lx[i] - rec.xyz[row]) <= IONIC_MAX:
                found.add((rec.label(rec.atoms[row]), "ionic"))

    # ---- halogen bond
    lig_x = [i for i, e in enumerate(lig.el) if e in HALOGENS]
    if lig_x and len(rec.polar_idx):
        d = np.linalg.norm(lx[lig_x][:, None, :] -
                           rec.xyz[rec.polar_idx][None, :, :], axis=2)
        for jj in np.unique(np.where(d <= HALOGEN_MAX)[1]):
            found.add((rec.label(rec.atoms[int(rec.polar_idx[jj])]), "halogen"))

    return found
