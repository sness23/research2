"""The Research pairwise energy: van der Waals (LJ 12-6) + Coulomb.

Intermolecular protein-ligand interactions plus intramolecular ligand vdW. The
protein arrays are cached on the Scorer (rigid receptor), so scoring a pose is
one vectorized pass over ligand × site atom pairs within a distance cutoff.

A pose is flagged as a *clash* when any non-bonded pair (intermolecular, or
intramolecular 1-4-or-further) is closer than 0.75 × its optimal vdW distance
(sum of vdW radii). The paper hard-rejects clashed trials, pairing that with a
*floating algorithm* that first relieves the random-start clashes. Until the
floating algorithm lands (Phase 2), Phase 1 instead uses a **soft, capped
repulsion**: the per-pair LJ energy is clamped to a finite ceiling so the
simulated annealing can itself relax a clashing start into the pocket rather
than escaping to solvent. The clash flag is still returned for diagnostics.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial.distance import cdist

from . import params
from .hbond import HBondTerm

# soft-repulsion ceiling: max energy (kcal/mol) a single overlapping pair may
# contribute. Keeps clashing poses finite and climbable instead of +inf.
PAIR_ENERGY_CAP = 5.0
# minimum distance (Å) used in energy denominators, to bound r^-12 / r^-1.
MIN_DIST = 0.5


class Scorer:
    def __init__(self, ligand, receptor, cutoff: float = 10.0,
                 coulomb: bool = True, pair_cap: float = PAIR_ENERGY_CAP,
                 hbond: bool = True):
        self.lig = ligand
        self.rec = receptor
        self.cutoff = float(cutoff)
        self.coulomb = bool(coulomb)
        self.pair_cap = float(pair_cap)
        # explicit directional H-bond term (Phase 5); None disables it
        self._hb = HBondTerm(ligand, receptor) if hbond else None
        # precompute pair combination tables (ligand atom i × receptor atom m)
        self._r0 = ligand.vdw_r[:, None] + receptor.vdw_r[None, :]       # (N,M)
        self._eps = np.sqrt(np.outer(ligand.vdw_eps, receptor.vdw_eps))  # (N,M)
        self._qq = np.outer(ligand.charges, receptor.charges)            # (N,M)
        # intramolecular ligand non-bonded combinations
        p = ligand.nb_pairs
        self._nb_i, self._nb_j = p[:, 0], p[:, 1]
        self._nb_r0 = ligand.vdw_r[self._nb_i] + ligand.vdw_r[self._nb_j]
        self._nb_eps = np.sqrt(ligand.vdw_eps[self._nb_i]
                               * ligand.vdw_eps[self._nb_j])

    def score(self, lig_coords: np.ndarray) -> tuple[float, bool]:
        """Return (total energy kcal/mol, clash_flag) for ligand coordinates."""
        e_inter, clash_inter = self._intermolecular(lig_coords)
        e_intra, clash_intra = self._intramolecular(lig_coords)
        e_hb = self._hb.energy(lig_coords) if self._hb is not None else 0.0
        return e_inter + e_intra + e_hb, (clash_inter or clash_intra)

    def _lj(self, d: np.ndarray, r0: np.ndarray, eps: np.ndarray) -> np.ndarray:
        """Soft-capped Lennard-Jones (12-6) per pair (kcal/mol)."""
        ratio = r0 / np.maximum(d, MIN_DIST)
        r6 = ratio ** 6
        e = eps * (r6 * r6 - 2.0 * r6)
        return np.minimum(e, self.pair_cap)              # ceiling on repulsion

    def _intermolecular(self, lig_coords: np.ndarray) -> tuple[float, bool]:
        d = cdist(lig_coords, self.rec.coords)            # (N,M)
        within = d <= self.cutoff
        if not within.any():
            return 0.0, False
        d_in = d[within]
        r0 = self._r0[within]
        clash = bool(np.any(d_in < params.CLASH_FRACTION * r0))
        e = float(np.sum(self._lj(d_in, r0, self._eps[within])))
        if self.coulomb:
            qq = self._qq[within]
            e += float(params.COULOMB_K * np.sum(qq / np.maximum(d_in, MIN_DIST)))
        return e, clash

    def _intramolecular(self, lig_coords: np.ndarray) -> tuple[float, bool]:
        if self._nb_i.size == 0:
            return 0.0, False
        diff = lig_coords[self._nb_i] - lig_coords[self._nb_j]
        d = np.sqrt(np.einsum("ij,ij->i", diff, diff))
        clash = bool(np.any(d < params.CLASH_FRACTION * self._nb_r0))
        e = float(np.sum(self._lj(d, self._nb_r0, self._nb_eps)))
        return e, clash
