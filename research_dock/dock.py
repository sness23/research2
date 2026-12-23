"""Orchestrator: prep -> multiple-start simulated annealing -> cluster -> ranked poses."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D

from .cluster import cluster_poses
from .constraint import ConstraintSphere
from .ff.energy import Scorer
from .mc import MCParams, multi_start
from .prep.ligand import prepare_ligand, LigandModel
from .prep.receptor import prepare_receptor


@dataclass
class DockResult:
    ligand: LigandModel
    leaders: list[dict]            # cluster leaders, energy-sorted (best first)
    constraint: ConstraintSphere
    n_starts: int

    @property
    def best(self) -> dict:
        return self.leaders[0]

    def write_sdf(self, path: str, rank: int = 0, name: str | None = None):
        """Write the rank-th leader pose (0 = best) to an SDF (heavy atoms)."""
        write_pose_sdf(self.ligand, self.leaders[rank]["coords"], path,
                       name=name or self.ligand.name,
                       energy=self.leaders[rank]["energy"])

    def write_leaders(self, out_dir, lig_id: str, k: int = 12) -> list:
        """Write the top-k energy-ranked cluster leaders as rankNN SDFs."""
        from pathlib import Path
        d = Path(out_dir)
        d.mkdir(parents=True, exist_ok=True)
        paths = []
        for i in range(min(k, len(self.leaders))):
            p = d / f"{lig_id}_rank{i + 1:02d}.sdf"
            self.write_sdf(str(p), rank=i, name=f"{lig_id}_rank{i + 1:02d}")
            paths.append(p)
        return paths


def dock(receptor_pdb: str,
         center,
         radius: float = 7.0,
         smiles: str | None = None,
         sdf_path: str | None = None,
         name: str = "ligand",
         mode: str = "full",
         n_starts: int = 20,
         n_steps: int = 3000,
         seed: int = 0,
         coulomb: bool = True,
         lj_cutoff: float = 10.0,
         rmsd_threshold: float = 2.0,
         n_confs: int = 1,
         conformer_source: str = "openconf",
         p_conf_swap: float = 0.2,
         hbond: bool = True,
         floating: bool = False,
         verbose: bool = False) -> DockResult:
    """Dock a ligand into a rigid receptor within a constraint sphere.

    ``n_confs > 1`` enables Phase-3 conformer-set sampling (see prepare_ligand).
    ``floating`` enables Phase-2 clash-relieved starts (see floating.py).
    """
    center = np.asarray(center, dtype=float).reshape(3)
    ligand = prepare_ligand(smiles=smiles, sdf_path=sdf_path, name=name,
                            n_confs=n_confs, conformer_source=conformer_source)

    # ligand extent (max over all conformers) -> size the receptor cutoff sphere
    # so every atom the ligand can reach is retained.
    extent = max(
        float(np.linalg.norm(c - c.mean(axis=0), axis=1).max())
        for c in ligand.conformers)
    recep_cutoff = radius + extent + lj_cutoff + 2.0
    receptor = prepare_receptor(receptor_pdb, center=center, cutoff=recep_cutoff)

    constraint = ConstraintSphere(center=center, radius=radius)
    scorer = Scorer(ligand, receptor, cutoff=lj_cutoff, coulomb=coulomb,
                    hbond=hbond)
    params = MCParams(mode=mode, n_steps=n_steps, p_conf_swap=p_conf_swap)

    grid = None
    if floating:
        from .floating import make_grid
        grid = make_grid(receptor, center, radius, extent)

    if verbose:
        print(f"[dock] {name}: {ligand.n_atoms} ligand atoms, "
              f"{len(ligand.torsions)} torsions, {ligand.n_confs} conformer(s), "
              f"{receptor.n_atoms} site atoms, {n_starts} starts × {n_steps} steps"
              + (", floating" if floating else ""))

    results = multi_start(ligand, scorer, constraint, params,
                          n_starts=n_starts, seed=seed, verbose=verbose,
                          grid=grid)
    leaders = cluster_poses(results, rmsd_threshold=rmsd_threshold)
    if verbose:
        print(f"[dock] {len(leaders)} clusters; best E = "
              f"{leaders[0]['energy']:.3f} kcal/mol "
              f"(cluster size {leaders[0]['cluster_size']})")
    return DockResult(ligand=ligand, leaders=leaders,
                      constraint=constraint, n_starts=n_starts)


def write_pose_sdf(ligand: LigandModel, coords: np.ndarray, path: str,
                   name: str = "ligand", energy: float | None = None):
    """Write ligand `coords` as a heavy-atom SDF pose."""
    mol = Chem.Mol(ligand.mol)
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        x, y, z = coords[i]
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    mol = Chem.RemoveHs(mol)
    mol.SetProp("_Name", name)
    if energy is not None:
        mol.SetProp("research_energy", f"{energy:.4f}")
    w = Chem.SDWriter(path)
    w.write(mol)
    w.close()
