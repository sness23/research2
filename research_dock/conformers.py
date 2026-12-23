"""Conformer sets via openconf (Rowan's MC conformer generator).

This is the modern stand-in for the paper's pre-enumerated "conformer set": a
diverse pool of sterically-allowed ligand conformations that the search samples
from. openconf (torsion-library-biased Monte Carlo over ETKDGv3 seeds, MMFF94s,
PRISM dedup) lives in its own Python 3.12 venv, so we call it as a subprocess to
emit an SDF ensemble, then load that with the engine's own RDKit.

Per openconf's own guidance its MMFF *ranking* is unreliable — it is a generator,
not a ranker. That is exactly the contract we want: openconf supplies the
conformer pool, the Research docking energy does the ranking.

Returns a single mol (explicit Hs) plus one coordinate array per conformer, all
sharing that mol's atom order — ready to drop in as alternate base geometries.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
from pathlib import Path

import numpy as np
from rdkit import Chem

OPENCONF_PYTHON = Path(os.environ.get(
    "OPENCONF_PYTHON",
    os.path.expanduser("~/data/vaults/tools/openconf/.venv/bin/python")))
CACHE_DIR = Path(os.environ.get(
    "RESEARCH_DOCK_CACHE",
    os.path.expanduser("~/.cache/research_dock/conformers")))


def have_openconf() -> bool:
    return OPENCONF_PYTHON.exists()


def generate_ensemble_sdf(smiles: str, preset: str = "docking",
                          out_sdf: Path | None = None,
                          use_cache: bool = True) -> Path:
    """Run openconf in its venv and return the path to an SDF ensemble."""
    if out_sdf is None:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        key = hashlib.sha1(f"{smiles}|{preset}".encode()).hexdigest()[:16]
        out_sdf = CACHE_DIR / f"{key}.sdf"
    if use_cache and out_sdf.exists() and out_sdf.stat().st_size > 0:
        return out_sdf
    if not have_openconf():
        raise RuntimeError(
            f"openconf venv not found at {OPENCONF_PYTHON}; "
            "set OPENCONF_PYTHON or build conformers with RDKit instead")
    script = (
        "import sys\n"
        "from openconf import generate_conformers\n"
        "ens = generate_conformers(sys.argv[1], preset=sys.argv[2])\n"
        "ens.to_sdf(sys.argv[3])\n"
        "print(ens.n_conformers)\n"
    )
    res = subprocess.run(
        [str(OPENCONF_PYTHON), "-c", script, smiles, preset, str(out_sdf)],
        capture_output=True, text=True)
    if res.returncode != 0 or not out_sdf.exists():
        raise RuntimeError(f"openconf failed:\n{res.stderr[-2000:]}")
    return out_sdf


def load_conformer_set(sdf_path: str | Path, max_confs: int | None = None):
    """Load an SDF ensemble -> (mol with explicit Hs, list of (N,3) coords).

    Every conformer shares the returned mol's atom order. Hs are added with
    coordinates per conformer if the SDF lacks them.
    """
    mols = [m for m in Chem.SDMolSupplier(str(sdf_path), removeHs=False)
            if m is not None]
    if not mols:
        raise ValueError(f"no conformers in {sdf_path}")
    if max_confs and len(mols) > max_confs:
        # evenly subsample to keep diversity rather than taking the first K
        idx = np.linspace(0, len(mols) - 1, max_confs).round().astype(int)
        mols = [mols[i] for i in dict.fromkeys(idx)]

    base = None
    coords_list: list[np.ndarray] = []
    for m in mols:
        if not any(a.GetAtomicNum() == 1 for a in m.GetAtoms()):
            m = Chem.AddHs(m, addCoords=True)
        if base is None:
            base = m
        if m.GetNumAtoms() != base.GetNumAtoms():
            continue  # defensive: skip any oddly-sized record
        conf = m.GetConformer()
        coords_list.append(np.array(
            [list(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())],
            dtype=float))
    return base, coords_list


def build_conformer_set(smiles: str, preset: str = "docking",
                        max_confs: int | None = 64):
    """SMILES -> (mol with Hs, list of conformer coords) via openconf."""
    sdf = generate_ensemble_sdf(smiles, preset=preset)
    return load_conformer_set(sdf, max_confs=max_confs)
