"""gnina CNN rescoring of docked leaders — the "modern tools" ranker.

The search-vs-scoring diagnostic localized research_dock's bottleneck to *ranking*:
the Monte-Carlo search (conformer sets + the explicit H-bond energy) finds
near-native poses, but lowest-energy ranking and the paper's Outrank function both
mis-rank them. gnina's CNN — trained on the PDBbind complexes to recognize
native-like poses — is the modern stand-in for a learned Outrank, in the same
spirit as bridging openconf for conformer generation.

`gnina_rescore` scores a target's cluster leaders in a single `gnina --score_only`
call and returns them re-ranked. On the casp16 set, ranking by **CNNaffinity**
moved the median pick from 8.9 Å (lowest-energy) to 6.4 Å and recovered five
targets to their search ceiling (see RESULTS_phase5_gnina.md).
"""
from __future__ import annotations

import os
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

GNINA = os.environ.get("GNINA", os.path.expanduser("~/bin/gnina"))


@dataclass
class GninaScore:
    path: Path
    cnnaffinity: float    # CNN-predicted pKd/pKi (higher = stronger)
    cnnscore: float       # CNN pose score 0–1 (higher = more native-like)
    vina: float           # Vina-like empirical affinity (lower = better)


def have_gnina() -> bool:
    return Path(GNINA).exists()


def gnina_rescore(receptor_pdb: str | Path, sdf_paths: list[Path],
                  metric: str = "cnnaffinity") -> list[GninaScore]:
    """Score `sdf_paths` with gnina (one call) and return them ranked best-first.

    `metric` ∈ {"cnnaffinity", "cnnscore", "vina"}. CNNaffinity is the casp16
    winner. Returns [] if gnina is missing or fails (caller falls back to the
    energy order).
    """
    if not have_gnina() or not sdf_paths:
        return []
    with tempfile.NamedTemporaryFile("w", suffix=".sdf", delete=False) as tf:
        combined = Path(tf.name)
        for p in sdf_paths:
            tf.write(Path(p).read_text())
    try:
        res = subprocess.run(
            [GNINA, "--score_only", "-r", str(receptor_pdb), "-l", str(combined)],
            capture_output=True, text=True, timeout=900)
    except (subprocess.TimeoutExpired, OSError):
        return []
    finally:
        combined.unlink(missing_ok=True)
    if res.returncode != 0:
        return []

    vina, cnns, cnnaff = [], [], []
    for ln in res.stdout.splitlines():
        if ln.startswith("Affinity:"):
            vina.append(float(ln.split()[1]))
        elif ln.startswith("CNNscore:"):
            cnns.append(float(ln.split()[1]))
        elif ln.startswith("CNNaffinity:"):
            cnnaff.append(float(ln.split()[1]))
    if not (len(vina) == len(cnns) == len(cnnaff) == len(sdf_paths)):
        return []

    scored = [GninaScore(Path(p), a, c, v)
              for p, a, c, v in zip(sdf_paths, cnnaff, cnns, vina)]
    if metric == "cnnscore":
        scored.sort(key=lambda s: -s.cnnscore)
    elif metric == "vina":
        scored.sort(key=lambda s: s.vina)
    else:  # cnnaffinity (default)
        scored.sort(key=lambda s: -s.cnnaffinity)
    return scored
