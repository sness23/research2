"""Ligand preparation: SMILES/SDF -> a docking-ready LigandModel.

Produces a base 3D conformer plus everything the search engine needs:
elements, partial charges (Gasteiger), vdW params, the list of rotatable
torsions, and — for each torsion — the set of atoms that rotate when that
dihedral is turned. Intramolecular non-bonded pairs (1-4 and further) are
precomputed for the clash check.
"""
from __future__ import annotations

import os
import sys as _stderr_mod
from collections import deque
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, ChemicalFeatures
from rdkit.Geometry import Point3D

from ..ff import params

_stderr = _stderr_mod.stderr

# RDKit's canonical rotatable-bond definition (single, non-ring, both ends
# non-terminal). Matches RotatableBondSmarts used by Lipinski/NumRotatableBonds.
_ROTATABLE_SMARTS = Chem.MolFromSmarts(
    "[!$(*#*)&!D1]-!@[!$(*#*)&!D1]"
)


@dataclass
class LigandModel:
    mol: Chem.Mol                    # RDKit mol, explicit Hs, 1 base conformer
    coords0: np.ndarray              # (N,3) base conformer coordinates
    elements: list[str]              # length N
    charges: np.ndarray              # (N,) partial charges (e)
    vdw_r: np.ndarray                # (N,) vdW radii (Å)
    vdw_eps: np.ndarray              # (N,) LJ well depths (kcal/mol)
    torsions: list[tuple[int, int, int, int]]   # rotatable dihedral atom idx
    torsion_moved: list[np.ndarray]  # per torsion: atom indices to rotate
    nb_pairs: np.ndarray             # (P,2) intramolecular non-bonded pairs (1-4+)
    name: str = "ligand"
    # Conformer set (Phase 3): alternate base geometries sharing `mol`'s atom
    # order. conformers[0] == coords0. A single-conformer ligand has len 1, so
    # everything downstream can treat coords0 as "conformer 0".
    conformers: list[np.ndarray] = field(default_factory=list)
    # H-bond groups (Phase 5 — explicit H-bonds in the energy). Donors carry
    # their attached explicit-H indices (ligand has explicit Hs); acceptors are
    # heavy-atom indices. Indices are into `mol` / the coordinate arrays.
    hbond_donor_h: list[tuple[int, tuple[int, ...]]] = field(default_factory=list)
    hbond_acceptors: list[int] = field(default_factory=list)

    @property
    def n_atoms(self) -> int:
        return len(self.elements)

    @property
    def n_confs(self) -> int:
        return len(self.conformers)

    def conformer(self, i: int) -> np.ndarray:
        """Base coordinates for conformer `i` (falls back to coords0)."""
        if self.conformers and 0 <= i < len(self.conformers):
            return self.conformers[i]
        return self.coords0


def prepare_ligand(smiles: str | None = None,
                   sdf_path: str | None = None,
                   name: str = "ligand",
                   seed: int = 0xF00D,
                   n_confs: int = 1,
                   conformer_source: str = "openconf") -> LigandModel:
    """Build a LigandModel from a SMILES string or an SDF file.

    With ``n_confs == 1`` (default) a single ETKDG conformer is embedded as the
    internal reference geometry and the search explores rigid-body + torsional
    moves away from it — the Phase-1 behavior, unchanged.

    With ``n_confs > 1`` a *conformer set* is built (Phase 3): a diverse pool of
    base geometries, all sharing one atom order, that the MC samples among via
    conformer-swap moves. ``conformer_source`` picks the generator —
    ``"openconf"`` (Rowan's MC generator; falls back to RDKit if unavailable)
    or ``"rdkit"`` (ETKDG ``EmbedMultipleConfs``).
    """
    mol, conf_coords = _build_mol_and_confs(
        smiles=smiles, sdf_path=sdf_path, name=name, seed=seed,
        n_confs=n_confs, conformer_source=conformer_source)

    Chem.SanitizeMol(mol)
    AllChem.ComputeGasteigerCharges(mol)

    n = mol.GetNumAtoms()
    coords0 = conf_coords[0]

    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    charges = np.array(
        [_gasteiger(a) for a in mol.GetAtoms()], dtype=float)
    vdw_r = np.array([params.vdw_radius(e) for e in elements], dtype=float)
    vdw_eps = np.array([params.vdw_eps(e) for e in elements], dtype=float)

    torsions, torsion_moved = _find_torsions(mol)
    nb_pairs = _nonbonded_pairs(mol)
    donor_h, acceptors = _hbond_groups(mol)

    return LigandModel(
        mol=mol, coords0=coords0, elements=elements, charges=charges,
        vdw_r=vdw_r, vdw_eps=vdw_eps, torsions=torsions,
        torsion_moved=torsion_moved, nb_pairs=nb_pairs, name=name,
        conformers=conf_coords, hbond_donor_h=donor_h, hbond_acceptors=acceptors,
    )


_HB_FACTORY = None


def _hb_factory():
    global _HB_FACTORY
    if _HB_FACTORY is None:
        _HB_FACTORY = ChemicalFeatures.BuildFeatureFactory(
            os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    return _HB_FACTORY


def _hbond_groups(mol: Chem.Mol):
    """Ligand H-bond donors (with their explicit H indices) and acceptors.

    Returns ([(donor_heavy_idx, (h_idx, ...)), ...], [acceptor_idx, ...]). The
    ligand mol carries explicit Hs, so each donor's H positions move with the
    pose and give a real D-H···A angle in the energy term.
    """
    donors: set[int] = set()
    acceptors: set[int] = set()
    for f in _hb_factory().GetFeaturesForMol(mol):
        fam = f.GetFamily()
        if fam == "Donor":
            donors.update(f.GetAtomIds())
        elif fam == "Acceptor":
            acceptors.update(f.GetAtomIds())
    donor_h: list[tuple[int, tuple[int, ...]]] = []
    for d in sorted(donors):
        hs = tuple(nb.GetIdx() for nb in mol.GetAtomWithIdx(d).GetNeighbors()
                   if nb.GetAtomicNum() == 1)
        if hs:
            donor_h.append((d, hs))
    return donor_h, sorted(acceptors)


def _coords_of(mol: Chem.Mol, conf_id: int = -1) -> np.ndarray:
    conf = mol.GetConformer(conf_id)
    return np.array([list(conf.GetAtomPosition(i))
                     for i in range(mol.GetNumAtoms())], dtype=float)


def _single_etkdg(smiles: str, name: str, seed: int) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not parse SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(mol, p) != 0:
        # fall back to a less strict embed for awkward molecules
        if AllChem.EmbedMolecule(mol, useRandomCoords=True,
                                 randomSeed=seed) != 0:
            raise RuntimeError(f"3D embedding failed for {name}")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    return mol


def _rdkit_ensemble(smiles: str, name: str, seed: int,
                    n_confs: int) -> tuple[Chem.Mol, list[np.ndarray]]:
    """ETKDG multi-conformer ensemble (the no-openconf fallback)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not parse SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    p.pruneRmsThresh = 0.5          # drop near-duplicate conformers
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=p))
    if not cids:                    # awkward molecule -> single random embed
        return _single_etkdg(smiles, name, seed), None
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=200)
    coords = [_coords_of(mol, cid) for cid in cids]
    return mol, coords


def _build_mol_and_confs(smiles, sdf_path, name, seed, n_confs,
                         conformer_source):
    """Return ``(mol, [coords, ...])`` — a mol plus >=1 base conformers, all in
    that mol's atom order. The mol is normalized to hold exactly conformer 0."""
    coords_list: list[np.ndarray] | None = None

    if smiles is not None and n_confs > 1:
        if conformer_source == "openconf":
            from ..conformers import build_conformer_set, have_openconf
            if have_openconf():
                mol, coords_list = build_conformer_set(
                    smiles, preset="docking", max_confs=n_confs)
            else:
                print(f"  [conformers] openconf unavailable; "
                      f"falling back to RDKit ETKDG for {name}", file=_stderr)
                mol, coords_list = _rdkit_ensemble(smiles, name, seed, n_confs)
        elif conformer_source == "rdkit":
            mol, coords_list = _rdkit_ensemble(smiles, name, seed, n_confs)
        else:
            raise ValueError(f"unknown conformer_source: {conformer_source!r}")
    elif smiles is not None:
        mol = _single_etkdg(smiles, name, seed)
    elif sdf_path is not None:
        supplier = Chem.SDMolSupplier(sdf_path, removeHs=False)
        mol = next((m for m in supplier if m is not None), None)
        if mol is None:
            raise ValueError(f"no valid molecule in {sdf_path}")
        mol = Chem.AddHs(mol, addCoords=True)
    else:
        raise ValueError("provide either smiles or sdf_path")

    if coords_list is None:
        coords_list = [_coords_of(mol)]

    # normalize: keep exactly conformer 0 on the mol (writers grab the default
    # conformer); the full pool lives in the returned coords list.
    _set_single_conformer(mol, coords_list[0])
    return mol, coords_list


def _set_single_conformer(mol: Chem.Mol, coords: np.ndarray) -> None:
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        x, y, z = coords[i]
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=True)


def _gasteiger(atom: Chem.Atom) -> float:
    q = atom.GetDoubleProp("_GasteigerCharge")
    # RDKit can emit nan/inf for pathological atoms; treat those as neutral.
    return float(q) if np.isfinite(q) else 0.0


def _adjacency(mol: Chem.Mol) -> list[set[int]]:
    adj: list[set[int]] = [set() for _ in range(mol.GetNumAtoms())]
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i].add(j)
        adj[j].add(i)
    return adj


def _find_torsions(mol: Chem.Mol):
    """Return (dihedral atom-index 4-tuples, moved-atom-index arrays).

    For each rotatable bond (j, k) we pick reference neighbours i (of j) and l
    (of k) to define the dihedral i-j-k-l, and compute the set of atoms on the
    k-side of the bond — those rotate when the dihedral turns.
    """
    adj = _adjacency(mol)
    torsions: list[tuple[int, int, int, int]] = []
    moved: list[np.ndarray] = []

    for match in mol.GetSubstructMatches(_ROTATABLE_SMARTS):
        j, k = match
        # reference neighbours, excluding the bond partner
        i = next((a for a in adj[j] if a != k), None)
        l = next((a for a in adj[k] if a != j), None)
        if i is None or l is None:
            continue
        side = _bfs_side(adj, frozen=j, start=k)
        if not side or j in side:
            continue  # ring or degenerate — skip
        torsions.append((i, j, k, l))
        moved.append(np.array(sorted(side), dtype=int))
    return torsions, moved


def _bfs_side(adj: list[set[int]], frozen: int, start: int) -> set[int]:
    """All atoms reachable from `start` without crossing back through `frozen`."""
    seen = {start}
    q = deque([start])
    while q:
        cur = q.popleft()
        for nb in adj[cur]:
            if nb == frozen or nb in seen:
                continue
            seen.add(nb)
            q.append(nb)
    return seen


def _nonbonded_pairs(mol: Chem.Mol) -> np.ndarray:
    """Intramolecular atom pairs separated by >= 3 bonds (1-4 and beyond).

    These are the pairs checked for steric clash and summed in the
    intramolecular vdW term. 1-2 and 1-3 pairs are excluded (bonded geometry).
    """
    n = mol.GetNumAtoms()
    # bond-graph shortest path length, capped at 3
    dist = Chem.GetDistanceMatrix(mol)  # topological distances
    iu, ju = np.triu_indices(n, k=1)
    mask = dist[iu, ju] >= 3
    return np.stack([iu[mask], ju[mask]], axis=1).astype(int)
