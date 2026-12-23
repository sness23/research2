"""Cluster docked poses to remove near-duplicates and pick cluster leaders.

All poses are the same molecule with the same atom order in the same receptor
frame, so RMSD is computed directly (no superposition) — pose *differences* are
exactly what we want to measure. Greedy leader clustering by ascending energy:
the lowest-energy unassigned pose seeds a cluster; poses within `rmsd_threshold`
join it. Returns the leaders sorted by energy.
"""
from __future__ import annotations

import numpy as np


def pose_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    diff = a - b
    return float(np.sqrt(np.mean(np.einsum("ij,ij->i", diff, diff))))


def cluster_poses(results: list[dict], rmsd_threshold: float = 2.0) -> list[dict]:
    """Return cluster-leader results (lowest energy per cluster), energy-sorted.

    Each leader gets a `cluster_size` field.
    """
    order = sorted(range(len(results)), key=lambda i: results[i]["energy"])
    leaders: list[dict] = []
    sizes: list[int] = []
    for idx in order:
        r = results[idx]
        placed = False
        for li, leader in enumerate(leaders):
            if pose_rmsd(r["coords"], leader["coords"]) <= rmsd_threshold:
                sizes[li] += 1
                placed = True
                break
        if not placed:
            leaders.append(r)
            sizes.append(1)
    for leader, size in zip(leaders, sizes):
        leader["cluster_size"] = size
    return leaders
