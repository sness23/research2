"""End-to-end smoke test: prep a small ligand, build a tiny synthetic receptor,
run a few SA starts, and assert we get a finite-energy pose inside the sphere.

Runs without any CASP data so it is fast and hermetic.
"""
import os
import tempfile

import numpy as np

from research_dock.prep.ligand import prepare_ligand
from research_dock.prep.receptor import prepare_receptor
from research_dock.constraint import ConstraintSphere
from research_dock.ff.energy import Scorer
from research_dock.mc import MCParams, multi_start
from research_dock.cluster import cluster_poses


def _tiny_receptor_pdb(path, center):
    """A handful of carbon atoms arranged in a shell around `center`."""
    lines = []
    n = 1
    for dx in (-6, 6):
        for dy in (-6, 6):
            for dz in (-6, 6):
                x, y, z = center + np.array([dx, dy, dz])
                lines.append(
                    f"ATOM  {n:5d}  CA  ALA A{n:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")
                n += 1
    path.write_text("\n".join(lines) + "\nEND\n")


def test_dock_smoke():
    center = np.array([0.0, 0.0, 0.0])
    ligand = prepare_ligand(smiles="c1ccccc1CCO", name="phenethyl_alcohol")
    assert ligand.n_atoms > 0
    assert ligand.coords0.shape == (ligand.n_atoms, 3)

    with tempfile.TemporaryDirectory() as td:
        pdb = __import__("pathlib").Path(td) / "rec.pdb"
        _tiny_receptor_pdb(pdb, center)
        receptor = prepare_receptor(str(pdb), center=center, cutoff=20.0)
        assert receptor.n_atoms == 8

        constraint = ConstraintSphere(center=center, radius=5.0)
        scorer = Scorer(ligand, receptor, cutoff=10.0, coulomb=True)
        params = MCParams(mode="full", n_steps=300, init_tries=100)
        results = multi_start(ligand, scorer, constraint, params,
                              n_starts=4, seed=1)

    assert len(results) == 4
    leaders = cluster_poses(results)
    best = leaders[0]
    assert np.isfinite(best["energy"])
    # the best pose's centroid must lie within the constraint sphere
    centroid = best["coords"].mean(axis=0)
    assert np.linalg.norm(centroid - center) <= 5.0 + 1e-6
    print(f"smoke OK: best E = {best['energy']:.3f}, "
          f"{len(leaders)} clusters")


if __name__ == "__main__":
    test_dock_smoke()
    print("PASS")
