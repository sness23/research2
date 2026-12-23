"""Pose representation and the rigid-body + torsion -> coordinates transform.

A Pose is the ligand's docking degrees of freedom:
    translation : (3,)  position of the ligand centroid
    quaternion  : (4,)  rigid-body orientation (unit quaternion)
    torsions    : (T,)  per-rotatable-bond rotation *offsets* (radians) applied
                        to the base conformer

`to_coords` rebuilds Cartesian coordinates from the ligand's base conformer:
apply the torsion offsets, recentre on the centroid, rotate, translate.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Pose:
    translation: np.ndarray   # (3,)
    quaternion: np.ndarray    # (4,) unit
    torsions: np.ndarray      # (T,) radians
    conf_id: int = 0          # index into ligand.conformers (base geometry)

    def copy(self) -> "Pose":
        return Pose(self.translation.copy(), self.quaternion.copy(),
                    self.torsions.copy(), self.conf_id)

    def to_coords(self, ligand) -> np.ndarray:
        """Cartesian coords (N,3) for this pose given a LigandModel."""
        coords = ligand.conformer(self.conf_id).copy()
        # apply torsion offsets in a fixed order, starting from the base geometry
        for t, (i, j, k, l) in enumerate(ligand.torsions):
            angle = float(self.torsions[t])
            if angle == 0.0:
                continue
            moved = ligand.torsion_moved[t]
            axis_pt = coords[j]
            axis_dir = coords[k] - coords[j]
            coords[moved] = _rotate_about_axis(
                coords[moved], axis_pt, axis_dir, angle)
        # recentre on centroid so `translation` is the centroid position
        coords = coords - coords.mean(axis=0)
        R = quat_to_matrix(self.quaternion)
        return coords @ R.T + self.translation


# --- quaternion helpers ----------------------------------------------------

def quat_random(rng: np.random.Generator) -> np.ndarray:
    """Uniformly random unit quaternion (Shoemake)."""
    u1, u2, u3 = rng.random(3)
    q = np.array([
        np.sqrt(1 - u1) * np.sin(2 * np.pi * u2),
        np.sqrt(1 - u1) * np.cos(2 * np.pi * u2),
        np.sqrt(u1) * np.sin(2 * np.pi * u3),
        np.sqrt(u1) * np.cos(2 * np.pi * u3),
    ])
    return q / np.linalg.norm(q)


def quat_from_axis_angle(axis: np.ndarray, angle: float) -> np.ndarray:
    axis = np.asarray(axis, dtype=float)
    n = np.linalg.norm(axis)
    if n == 0:
        return np.array([1.0, 0.0, 0.0, 0.0])
    axis = axis / n
    h = angle / 2.0
    return np.concatenate([[np.cos(h)], np.sin(h) * axis])


def quat_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    ])


def quat_to_matrix(q: np.ndarray) -> np.ndarray:
    q = q / (np.linalg.norm(q) or 1.0)
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def _rotate_about_axis(points: np.ndarray, axis_pt: np.ndarray,
                       axis_dir: np.ndarray, angle: float) -> np.ndarray:
    """Rodrigues rotation of `points` about a line (axis_pt, axis_dir)."""
    u = axis_dir / (np.linalg.norm(axis_dir) or 1.0)
    v = points - axis_pt
    c, s = np.cos(angle), np.sin(angle)
    rotated = (v * c
               + np.cross(u, v) * s
               + np.outer(v @ u, u) * (1 - c))
    return rotated + axis_pt
