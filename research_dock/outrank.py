"""Phase 4 — the Outrank rescorer.

The paper's central finding (Hart, Ness & Read 1997) is that the *search* finds
near-native poses but the docking energy mis-ranks them — so a separate,
free-energy-like function ("Outrank") re-ranks the low-energy cluster leaders.
Our search-vs-scoring diagnostic reproduced exactly this: with conformer sets the
near-native pose is in the leader set (ceiling < 2 Å) for several targets, but the
lowest-energy pick is not it. Outrank's job is to convert ceiling into pick.

    g = 0.02·ΔA_NP − 4.0·S_hbond + 2.5·N_buried + 0.7·N_dihedrals + 14.0
        └ buried   └ ligand–    └ buried       └ rotatable-bond  └ offset
          nonpolar   receptor     unsatisfied     entropy
          area       H-bonds      polar atoms     penalty
        (≤0 favorable)(favorable) (penalty)       (penalty)

Lower g is better. ΔA_NP is the change in nonpolar solvent-accessible area on
binding (bound − free; negative when nonpolar surface is buried), via rdFreeSASA.
H-bonds and buried-unsatisfied counts use heavy-atom geometry, so this works on
the heavy-atom leader SDFs the docker writes (no explicit ligand H needed).

The torsion-entropy term and the constant are the same for every pose of a given
ligand, so they don't affect the *re-ranking* of that ligand's leaders — they make
``g`` a crude absolute affinity estimate for cross-ligand use.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import ChemicalFeatures
from rdkit.Chem import rdFreeSASA
from rdkit.Geometry import Point3D

from .ff import params
from .prep.receptor import _parse_pdb, hbond_role

# --- Outrank coefficients (Hart, Ness & Read 1997) -------------------------
C_ANP = 0.02      # kcal/mol per Å² of buried nonpolar area
C_HBOND = -4.0    # kcal/mol per ligand–receptor H-bond
C_BURIED = 2.5    # kcal/mol per buried unsatisfied polar atom
C_DIHED = 0.7     # kcal/mol per rotatable bond (entropy penalty)
C_CONST = 14.0

HBOND_DIST = 3.5      # heavy donor···acceptor cutoff (Å)
BURIED_SASA = 2.0     # a polar atom with bound SASA below this is "buried" (Å²)
SITE_PAD = 8.0        # keep receptor atoms within extent+pad of ligand centroid

# elements counted as nonpolar surface for ΔA_NP
_NONPOLAR = {"C", "S", "Se", "F", "Cl", "Br", "I", "B", "Si"}
_POLAR = {"N", "O"}

_PT = Chem.GetPeriodicTable()


@dataclass
class ReceptorHB:
    coords: np.ndarray        # (M,3) heavy atoms near the site
    radii: np.ndarray         # (M,)
    elements: list[str]
    donor: np.ndarray         # (M,) bool
    acceptor: np.ndarray      # (M,) bool


def load_receptor_hb(pdb_path: str, center: np.ndarray,
                     cutoff: float) -> ReceptorHB:
    """Parse a receptor PDB into site heavy atoms + H-bond donor/acceptor flags."""
    atoms = _parse_pdb(pdb_path, include_hetatm=False)
    coords = np.array([a["xyz"] for a in atoms], dtype=float)
    keep = np.linalg.norm(coords - center, axis=1) <= cutoff
    atoms = [a for a, k in zip(atoms, keep) if k]
    coords = coords[keep]
    elements = [a["element"] for a in atoms]
    radii = np.array([params.vdw_radius(e) for e in elements], dtype=float)
    roles = [hbond_role(a["name"], a["resname"], a["element"])
             for a in atoms]
    donor = np.array([r[0] for r in roles], dtype=bool)
    acceptor = np.array([r[1] for r in roles], dtype=bool)
    return ReceptorHB(coords=coords, radii=radii, elements=elements,
                      donor=donor, acceptor=acceptor)


# --- ligand H-bond donor/acceptor via RDKit's feature factory --------------
_FACTORY = None


def _factory():
    global _FACTORY
    if _FACTORY is None:
        _FACTORY = ChemicalFeatures.BuildFeatureFactory(
            os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    return _FACTORY


def _ligand_donor_acceptor(mol: Chem.Mol) -> tuple[set[int], set[int]]:
    donors: set[int] = set()
    acceptors: set[int] = set()
    for f in _factory().GetFeaturesForMol(mol):
        fam = f.GetFamily()
        if fam == "Donor":
            donors.update(f.GetAtomIds())
        elif fam == "Acceptor":
            acceptors.update(f.GetAtomIds())
    return donors, acceptors


# --- SASA (purely geometric: positions + radii; bonds irrelevant) ----------
def _per_atom_sasa(coords: np.ndarray, radii: np.ndarray,
                   elements: list[str]) -> np.ndarray:
    rw = Chem.RWMol()
    for e in elements:
        try:
            z = _PT.GetAtomicNumber(params._norm(e))
        except Exception:
            z = 6
        a = Chem.Atom(z or 6)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        x, y, z = coords[i]
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    m.AddConformer(conf, assignId=True)
    rdFreeSASA.CalcSASA(m, [float(r) for r in radii])
    return np.array([a.GetDoubleProp("SASA") for a in m.GetAtoms()], dtype=float)


@dataclass
class OutrankTerms:
    g: float
    dA_NP: float
    n_hbond: int
    n_buried: int
    n_dihedral: int


class OutrankScorer:
    """Re-rank docked ligand poses with the Outrank free-energy-like function."""

    def __init__(self, receptor: ReceptorHB, n_dihedral: int):
        self.rec = receptor
        self.n_dihedral = int(n_dihedral)

    def score(self, lig_mol: Chem.Mol, lig_coords: np.ndarray) -> OutrankTerms:
        rec = self.rec
        n = lig_coords.shape[0]
        elements = [a.GetSymbol() for a in lig_mol.GetAtoms()]
        lig_radii = np.array([params.vdw_radius(e) for e in elements])

        # --- ΔA_NP: nonpolar SASA buried on binding (bound − free) ----------
        all_xyz = np.vstack([lig_coords, rec.coords])
        all_r = np.concatenate([lig_radii, rec.radii])
        all_el = elements + rec.elements
        sasa_bound = _per_atom_sasa(all_xyz, all_r, all_el)[:n]
        sasa_free = _per_atom_sasa(lig_coords, lig_radii, elements)
        npol = np.array([e in _NONPOLAR for e in elements])
        dA_NP = float((sasa_bound[npol] - sasa_free[npol]).sum())

        # --- H-bonds + buried-unsatisfied (heavy-atom geometry) -------------
        donors, acceptors = _ligand_donor_acceptor(lig_mol)
        polar_idx = [i for i, e in enumerate(elements) if e in _POLAR]
        n_hbond = 0
        satisfied: set[int] = set()
        if polar_idx and rec.coords.size:
            for li in polar_idx:
                d = np.linalg.norm(rec.coords - lig_coords[li], axis=1)
                near = np.where(d <= HBOND_DIST)[0]
                made = False
                for ri in near:
                    lig_is_donor = li in donors and rec.acceptor[ri]
                    lig_is_acceptor = li in acceptors and rec.donor[ri]
                    if lig_is_donor or lig_is_acceptor:
                        n_hbond += 1
                        made = True
                if made:
                    satisfied.add(li)

        n_buried = sum(
            1 for li in polar_idx
            if sasa_bound[li] < BURIED_SASA and li not in satisfied)

        g = (C_ANP * dA_NP + C_HBOND * n_hbond + C_BURIED * n_buried
             + C_DIHED * self.n_dihedral + C_CONST)
        return OutrankTerms(g=g, dA_NP=dA_NP, n_hbond=n_hbond,
                            n_buried=n_buried, n_dihedral=self.n_dihedral)
