"""Phase 2 — the floating algorithm (Hart & Read 1992; Hart, Ness & Read 1997).

A random Monte-Carlo start usually drops the ligand into steric overlap with the
receptor. The paper *hard-rejects* clashed trials in the energy search, which only
works if each start is first relieved of those clashes — the "floating algorithm":
the ligand is rigid-body + torsion moved to minimize a cheap steric-clash score on
a precomputed receptor grid, sliding it out of overlaps into the cavity, before the
expensive energy Monte Carlo begins.

Phase 1 sidestepped this with a soft, capped repulsion so the energy annealing could
itself climb out of a clash. This module restores the paper's scheme:

  * ``ClashGrid`` bakes the receptor's steric penetration into a trilinearly-
    interpolated scalar field (penalty grows only inside the clash distance, so a
    snug clash-free fit scores 0 — vdW contact is not penalized).
  * ``float_pose`` anneals a random start against that grid (centroid clamped to the
    constraint sphere) until it is clash-free.

The energy MC then starts from the floated pose and hard-rejects any trial that
clashes (see ``mc.anneal`` with ``hard_reject``).
"""
from __future__ import annotations

import numpy as np

from .ff import params
from .pose import Pose, quat_from_axis_angle, quat_mul, quat_random

# representative ligand-atom radius baked into the grid (carbon-ish)
PROBE_RADIUS = 1.7


class ClashGrid:
    """Receptor steric-clash penalty on a regular grid, trilinearly interpolated.

    penalty(point) = Σ_recatoms max(0, d_clash − dist)²  with
    d_clash = CLASH_FRACTION·(r_rec + probe). Zero outside the clash distance, so
    minimizing it relieves *clashes* without fighting ordinary vdW contact.
    """

    def __init__(self, receptor, center: np.ndarray, half_extent: float,
                 spacing: float = 0.5, probe: float = PROBE_RADIUS,
                 clash_frac: float = params.CLASH_FRACTION):
        center = np.asarray(center, dtype=float)
        self.spacing = float(spacing)
        self.origin = center - half_extent
        n = int(np.ceil(2.0 * half_extent / spacing)) + 1
        self.shape = np.array([n, n, n], dtype=int)
        grid = np.zeros((n, n, n), dtype=float)

        # only receptor atoms whose influence reaches the box matter
        d_clash = clash_frac * (receptor.vdw_r + probe)   # per-atom clash radius
        for p, dc in zip(receptor.coords, d_clash):
            if dc <= 0:
                continue
            lo = np.floor((p - dc - self.origin) / spacing).astype(int)
            hi = np.ceil((p + dc - self.origin) / spacing).astype(int)
            lo = np.maximum(lo, 0)
            hi = np.minimum(hi, self.shape - 1)
            if np.any(hi < lo):
                continue
            ax = self.origin[0] + spacing * np.arange(lo[0], hi[0] + 1)
            ay = self.origin[1] + spacing * np.arange(lo[1], hi[1] + 1)
            az = self.origin[2] + spacing * np.arange(lo[2], hi[2] + 1)
            dx = (ax - p[0])[:, None, None]
            dy = (ay - p[1])[None, :, None]
            dz = (az - p[2])[None, None, :]
            dist = np.sqrt(dx * dx + dy * dy + dz * dz)
            pen = np.clip(dc - dist, 0.0, None) ** 2
            grid[lo[0]:hi[0] + 1, lo[1]:hi[1] + 1, lo[2]:hi[2] + 1] += pen
        self.grid = grid

    def clash(self, coords: np.ndarray) -> float:
        """Total trilinear-interpolated clash penalty over ligand atom `coords`.

        Atoms outside the grid box contribute 0 (they are far from the receptor).
        """
        g = (coords - self.origin) / self.spacing
        i0 = np.floor(g).astype(int)
        frac = g - i0
        inside = np.all((i0 >= 0) & (i0 < self.shape - 1), axis=1)
        if not inside.any():
            return 0.0
        i0 = i0[inside]
        fx, fy, fz = frac[inside, 0], frac[inside, 1], frac[inside, 2]
        x, y, z = i0[:, 0], i0[:, 1], i0[:, 2]
        G = self.grid
        c = (G[x, y, z] * (1 - fx) * (1 - fy) * (1 - fz)
             + G[x + 1, y, z] * fx * (1 - fy) * (1 - fz)
             + G[x, y + 1, z] * (1 - fx) * fy * (1 - fz)
             + G[x, y, z + 1] * (1 - fx) * (1 - fy) * fz
             + G[x + 1, y + 1, z] * fx * fy * (1 - fz)
             + G[x + 1, y, z + 1] * fx * (1 - fy) * fz
             + G[x, y + 1, z + 1] * (1 - fx) * fy * fz
             + G[x + 1, y + 1, z + 1] * fx * fy * fz)
        return float(c.sum())


def _float_propose(pose: Pose, ligand, constraint, rng, scale: float) -> Pose:
    """Rigid-body + torsion move for floating (no conformer swap)."""
    new = pose.copy()
    new.translation = constraint.clamp(
        new.translation + rng.normal(scale=1.5 * scale, size=3))
    axis = rng.normal(size=3)
    new.quaternion = quat_mul(
        quat_from_axis_angle(axis, rng.normal(scale=0.5 * scale)), new.quaternion)
    new.quaternion /= np.linalg.norm(new.quaternion) or 1.0
    if len(new.torsions):
        k = rng.integers(1, len(new.torsions) + 1)
        which = rng.choice(len(new.torsions), size=k, replace=False)
        new.torsions[which] += rng.normal(scale=0.6 * scale, size=k)
    return new


def float_pose(pose: Pose, ligand, grid: ClashGrid, constraint, rng,
               n_steps: int = 300) -> tuple[Pose, float]:
    """Anneal `pose` against the clash grid until (near) clash-free.

    Returns (floated_pose, residual_clash). Stops early once clash-free.
    """
    cur = pose.copy()
    cur_c = grid.clash(cur.to_coords(ligand))
    best, best_c = cur.copy(), cur_c
    for step in range(n_steps):
        if best_c <= 1e-9:
            break
        frac = step / max(n_steps - 1, 1)
        T = 5.0 * (0.01 ** frac)            # cool the clash "temperature"
        scale = max(1.0 - frac, 0.1)
        trial = _float_propose(cur, ligand, constraint, rng, scale)
        c = grid.clash(trial.to_coords(ligand))
        if c <= cur_c or rng.random() < np.exp(-(c - cur_c) / max(T, 1e-6)):
            cur, cur_c = trial, c
            if c < best_c:
                best, best_c = trial.copy(), c
    return best, best_c


def make_grid(receptor, center, radius: float, ligand_extent: float,
              spacing: float = 0.5) -> ClashGrid:
    """Build a ClashGrid covering everywhere a constrained ligand atom can reach."""
    half = radius + ligand_extent + 2.0
    return ClashGrid(receptor, center, half_extent=half, spacing=spacing)
