"""Constraint regions — the paper's "constraint set" that localizes the search.

Phase 1 supports a single sphere bounding the ligand *center* (centroid). The
initial position is sampled inside the sphere, and any Monte-Carlo move whose
centroid leaves the sphere is regenerated (here: rejected by the caller, or
projected back via `clamp`).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class ConstraintSphere:
    center: np.ndarray   # (3,)
    radius: float

    def __post_init__(self):
        self.center = np.asarray(self.center, dtype=float).reshape(3)

    def contains(self, point: np.ndarray) -> bool:
        return bool(np.linalg.norm(np.asarray(point) - self.center) <= self.radius)

    def sample(self, rng: np.random.Generator) -> np.ndarray:
        """Uniform random point inside the sphere."""
        # rejection-free: random direction × radius·u^(1/3)
        v = rng.normal(size=3)
        v /= np.linalg.norm(v) or 1.0
        r = self.radius * rng.random() ** (1.0 / 3.0)
        return self.center + r * v

    def clamp(self, point: np.ndarray) -> np.ndarray:
        """Project a point onto the sphere surface if it lies outside."""
        d = np.asarray(point, dtype=float) - self.center
        dist = np.linalg.norm(d)
        if dist <= self.radius or dist == 0.0:
            return np.asarray(point, dtype=float)
        return self.center + d * (self.radius / dist)
