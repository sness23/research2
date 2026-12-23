"""Explicit hydrogen-bond term for the docking energy (Phase 5 — physics).

The Phase-1 energy is van der Waals + neutralized-group Coulomb on heavy atoms —
it gives no *directional* reward for forming a hydrogen bond, so the search has no
gradient toward H-bonding poses and the ranking can't tell a satisfied polar
contact from a buried unsatisfied one. The Outrank diagnostic (Phase 4) made this
concrete: Outrank's only working signal was a crude H-bond *count*, because
neither the energy nor the buried-area term saw H-bonds at all.

This term adds a smooth, **attractive-only** H-bond well so the simulated
annealing is pulled toward geometrically real H-bonds:

    E_hb = −W · exp(−((r − r0)/σ)²) · max(0, −cosθ)²       (≤ 0)

  * r0 ≈ 1.9 Å for an H···acceptor distance (when the donor H is explicit), or
    ≈ 2.9 Å for a donor···acceptor heavy-atom distance (rotatable side-chain
    donors with no placed H — distance-only, reduced weight).
  * θ is the D-H···A angle (vertex at H); the angular factor peaks for a linear
    H-bond and vanishes by 90°.

It is attractive-only on purpose: Lennard-Jones already owns steric repulsion, so
the H-bond term never adds a repulsive wall (no double counting). The depth is
bounded per pair, so it refines ranking without overwhelming the vdW packing.

The ligand carries explicit Hs (donor H move with the pose); the receptor's
dominant donor — the backbone amide N-H — is placed geometrically in receptor
prep. Both directions (ligand-donor→receptor-acceptor and receptor-donor→ligand-
acceptor) are scored.
"""
from __future__ import annotations

import numpy as np

# well depths (kcal/mol) and geometry
W_DIR = 2.0       # directional H-bond (explicit donor H on one side)
W_NOH = 1.0       # distance-only (rotatable side-chain donor, no placed H)
R0_HA = 1.9       # optimal H···acceptor distance (Å)
R0_DA = 2.9       # optimal donor···acceptor heavy-atom distance (Å)
SIGMA_HA = 0.5    # H···A Gaussian width (Å)
SIGMA_DA = 0.6    # D···A Gaussian width (Å)


def _dir_energy(H: np.ndarray, D: np.ndarray, A: np.ndarray,
                r0: float, sigma: float, w: float) -> float:
    """Directional H-bond energy: donors (H,D) × acceptors A. Vectorized.

    H, D: (nH,3) donor-H and parent-donor-heavy positions (paired).
    A:    (nA,3) acceptor positions. Returns a scalar (≤ 0).
    """
    if H.shape[0] == 0 or A.shape[0] == 0:
        return 0.0
    diff = A[None, :, :] - H[:, None, :]            # (nH,nA,3)  H -> A
    r = np.linalg.norm(diff, axis=2)                # (nH,nA)
    rr = np.maximum(r, 1e-6)
    w_ha = diff / rr[:, :, None]                    # unit H -> A
    u = D - H                                        # H -> D
    u = u / np.maximum(np.linalg.norm(u, axis=1), 1e-6)[:, None]
    cos = np.einsum("hal,hl->ha", w_ha, u)          # cos(D-H···A)
    ang = np.clip(-cos, 0.0, 1.0) ** 2              # linear -> 1, ⊥ -> 0
    well = np.exp(-((r - r0) / sigma) ** 2)
    return float(-w * np.sum(well * ang))


def _dist_energy(D: np.ndarray, A: np.ndarray,
                 r0: float, sigma: float, w: float) -> float:
    """Distance-only H-bond energy (no explicit H): donors D × acceptors A."""
    if D.shape[0] == 0 or A.shape[0] == 0:
        return 0.0
    diff = A[None, :, :] - D[:, None, :]
    r = np.linalg.norm(diff, axis=2)
    well = np.exp(-((r - r0) / sigma) ** 2)
    return float(-w * np.sum(well))


class HBondTerm:
    """Precomputes the static receptor side, scores a ligand pose's H-bonds."""

    def __init__(self, ligand, receptor,
                 w_dir: float = W_DIR, w_noh: float = W_NOH):
        self.w_dir = float(w_dir)
        self.w_noh = float(w_noh)
        # ligand donor-H / parent-donor index arrays (into lig coords)
        h_idx, hpar_idx = [], []
        for d, hs in ligand.hbond_donor_h:
            for h in hs:
                h_idx.append(h)
                hpar_idx.append(d)
        self._lig_h = np.array(h_idx, dtype=int)
        self._lig_hpar = np.array(hpar_idx, dtype=int)
        self._lig_acc = np.array(ligand.hbond_acceptors, dtype=int)
        # receptor static positions
        self._rec_acc = receptor.coords[receptor.acceptor_idx]
        self._rec_dh = receptor.donor_h_xyz
        self._rec_dh_par = receptor.donor_h_parent_xyz
        self._rec_dnoh = receptor.coords[receptor.donor_noh_idx]
        self._active = (
            (self._lig_h.size or self._lig_acc.size)
            and (self._rec_acc.size or self._rec_dh.size or self._rec_dnoh.size))

    def energy(self, lig_coords: np.ndarray) -> float:
        if not self._active:
            return 0.0
        e = 0.0
        # ligand donor-H  ->  receptor acceptor   (directional at ligand H)
        if self._lig_h.size and self._rec_acc.size:
            e += _dir_energy(lig_coords[self._lig_h], lig_coords[self._lig_hpar],
                             self._rec_acc, R0_HA, SIGMA_HA, self.w_dir)
        if self._lig_acc.size:
            lig_acc_xyz = lig_coords[self._lig_acc]
            # receptor donor-H  ->  ligand acceptor   (directional at receptor H)
            if self._rec_dh.size:
                e += _dir_energy(self._rec_dh, self._rec_dh_par, lig_acc_xyz,
                                 R0_HA, SIGMA_HA, self.w_dir)
            # receptor side-chain donor (no H)  ->  ligand acceptor (dist only)
            if self._rec_dnoh.size:
                e += _dist_energy(self._rec_dnoh, lig_acc_xyz,
                                  R0_DA, SIGMA_DA, self.w_noh)
        return e
