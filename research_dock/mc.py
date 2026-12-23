"""Multiple-start Monte-Carlo simulated annealing — the core Research search.

Each start is randomly initialized (centroid inside the constraint sphere, random
orientation, random torsions), then annealed with Metropolis acceptance and a
geometric cooling schedule. Moves perturb translation, rotation and torsions
(full mode) or torsions only (refine mode). Clashed trials are rejected; trial
centroids that leave the constraint sphere are projected back onto it.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .floating import float_pose
from .pose import Pose, quat_random, quat_from_axis_angle, quat_mul


@dataclass
class MCParams:
    mode: str = "full"          # "full" (T+R+torsion) or "refine" (torsion only)
    n_steps: int = 3000
    t_hi: float = 50.0          # starting "temperature" (energy units)
    t_lo: float = 1.0           # final temperature
    step_trans: float = 1.5     # Å, translation step at t_hi
    step_rot: float = 0.4       # rad, rotation step at t_hi
    step_tors: float = 0.5      # rad, torsion step at t_hi
    init_tries: int = 40        # random placements to seed each annealing start
    p_conf_swap: float = 0.2    # per-step prob of a conformer-swap move (full,
                                # conformer-set only); 0 disables it
    float_tries: int = 4        # floated candidates per start (Phase-2 floating)
    float_steps: int = 300      # clash-minimization steps per floated candidate


def random_pose(ligand, constraint, rng: np.random.Generator,
                randomize_torsions: bool = True, conf_id: int = 0) -> Pose:
    t = constraint.sample(rng)
    q = quat_random(rng)
    nt = len(ligand.torsions)
    if randomize_torsions and nt:
        tors = rng.uniform(-np.pi, np.pi, size=nt)
    else:
        tors = np.zeros(nt)
    return Pose(translation=t, quaternion=q, torsions=tors, conf_id=conf_id)


def init_pose(ligand, scorer, constraint, rng, params: MCParams,
              conf_id: int = 0, grid=None):
    """Seed an annealing start.

    Default (Phase 1): lowest-(soft-)energy pose over `init_tries` random
    placements — the soft-capped repulsion keeps a clashing start finite and the
    annealing relaxes it into the pocket.

    With a `grid` (Phase-2 floating): float `float_tries` random placements out of
    their steric clashes against the clash grid, then keep the lowest-energy one —
    so the search starts from a pose already nestled in the cavity rather than from
    the least-bad random overlap. The start is pinned to base conformer `conf_id`.
    """
    best, best_e = None, np.inf
    if grid is not None:
        for _ in range(params.float_tries):
            p0 = random_pose(ligand, constraint, rng,
                             randomize_torsions=(params.mode == "full"),
                             conf_id=conf_id)
            pf, _clash = float_pose(p0, ligand, grid, constraint, rng,
                                    n_steps=params.float_steps)
            e, _ = scorer.score(pf.to_coords(ligand))
            if e < best_e:
                best, best_e = pf, e
        return best, best_e
    for _ in range(params.init_tries):
        pose = random_pose(ligand, constraint, rng,
                           randomize_torsions=(params.mode == "full"),
                           conf_id=conf_id)
        e, _clash = scorer.score(pose.to_coords(ligand))
        if e < best_e:
            best, best_e = pose, e
    return best, best_e


def _propose(pose: Pose, ligand, constraint, rng, params: MCParams,
             scale: float) -> Pose:
    new = pose.copy()
    # conformer-swap move (Phase 3): jump to another base geometry, keeping the
    # rigid-body placement, and adopt that conformer's native torsions (offsets
    # reset to 0). A big torsional jump the continuous torsion moves can't make.
    if (params.mode == "full" and ligand.n_confs > 1
            and rng.random() < params.p_conf_swap):
        new.conf_id = int(rng.integers(ligand.n_confs))
        new.torsions = np.zeros(len(ligand.torsions))
        return new
    if params.mode == "full":
        new.translation = new.translation + rng.normal(
            scale=params.step_trans * scale, size=3)
        new.translation = constraint.clamp(new.translation)
        axis = rng.normal(size=3)
        angle = rng.normal(scale=params.step_rot * scale)
        new.quaternion = quat_mul(quat_from_axis_angle(axis, angle),
                                  new.quaternion)
        new.quaternion /= np.linalg.norm(new.quaternion) or 1.0
    if len(new.torsions):
        # perturb a random subset of torsions
        k = rng.integers(1, len(new.torsions) + 1)
        which = rng.choice(len(new.torsions), size=k, replace=False)
        new.torsions[which] += rng.normal(scale=params.step_tors * scale, size=k)
    return new


def anneal(ligand, scorer, constraint, rng, params: MCParams,
           conf_id: int = 0, grid=None):
    """One simulated-annealing trajectory -> (best_pose, best_energy)."""
    cur, cur_e = init_pose(ligand, scorer, constraint, rng, params, conf_id, grid)
    best, best_e = cur.copy(), cur_e
    ratio = params.t_lo / params.t_hi
    for step in range(params.n_steps):
        frac = step / max(params.n_steps - 1, 1)
        T = params.t_hi * (ratio ** frac)
        scale = max(np.sqrt(T / params.t_hi), 0.1)   # finer moves when cold
        trial = _propose(cur, ligand, constraint, rng, params, scale)
        e, _clash = scorer.score(trial.to_coords(ligand))
        dE = e - cur_e
        if dE <= 0 or rng.random() < np.exp(-dE / max(T, 1e-6)):
            cur, cur_e = trial, e
            if e < best_e:
                best, best_e = trial.copy(), e
    return best, best_e


def multi_start(ligand, scorer, constraint, params: MCParams,
                n_starts: int = 20, seed: int = 0, verbose: bool = False,
                grid=None):
    """Run `n_starts` independent annealing trajectories.

    Each start is pinned to one base conformer spread evenly across the pool so
    every conformer seeds at least one trajectory; conformer-swap moves let a
    trajectory still reach the others. With `grid`, each start is floated free of
    steric clashes first (Phase-2 floating). Returns a list of dicts:
    {pose, energy, coords}, one per start.
    """
    n_confs = ligand.n_confs
    results = []
    for s in range(n_starts):
        rng = np.random.default_rng(seed + s)
        conf_id = (s * n_confs) // n_starts if n_confs > 1 else 0
        pose, e = anneal(ligand, scorer, constraint, rng, params, conf_id, grid)
        coords = pose.to_coords(ligand)
        results.append({"pose": pose, "energy": e, "coords": coords})
        if verbose:
            print(f"  start {s + 1:3d}/{n_starts}: E = {e:10.3f} kcal/mol"
                  + (f"  (conf {pose.conf_id})" if n_confs > 1 else ""))
    return results
