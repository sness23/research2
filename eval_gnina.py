#!/usr/bin/env python3
"""Evaluate a gnina CNN rescore of the docked leaders (the "modern tools" ranker).

The diagnostic localized the bottleneck to *ranking*: the search finds near-native
poses (low ceiling) but neither lowest-energy nor the paper's Outrank reliably
picks them. gnina's CNN pose-scorer is the modern stand-in for a learned Outrank —
it is trained precisely to recognize native-like poses. Here we re-rank each
target's saved cluster leaders by gnina and ask whether its pick tracks the
search ceiling better than the energy pick.

For each target: score all leaders in one `gnina --score_only` call (amortizes the
model load), then compare picks by
  * energy        = lowest-energy leader (rank01)        — what we ship now
  * gnina_cnns    = highest CNNscore leader              — CNN pose quality
  * gnina_cnnaff  = highest CNNaffinity leader           — CNN binding strength
  * gnina_vina    = lowest Vina-like affinity leader     — empirical score
  * ceiling       = best RMSD over all leaders           — the search ceiling

Usage: python3 eval_gnina.py [manifest] [--year 16]
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
import statistics as st

VAULT = Path(os.environ.get("CASP_VAULT", os.path.expanduser("~/data/vaults/casp")))
sys.path.insert(0, str(VAULT))
sys.path.insert(0, str(Path(__file__).parent))
from score_docking import find_refs, run_ost, parse_result   # noqa: E402

GNINA = os.environ.get("GNINA", os.path.expanduser("~/bin/gnina"))


def leader_rmsd(model_rec, leader_sdf, ref_rec, ref_sdfs):
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        outj = Path(tf.name)
    try:
        if not run_ost(str(model_rec), [str(leader_sdf)], None,
                       ref_rec, ref_sdfs, outj):
            return None
        vals = [r["bisy_rmsd"] for r in parse_result(outj)
                if r.get("bisy_rmsd") is not None]
        return min(vals) if vals else None
    finally:
        outj.unlink(missing_ok=True)


def gnina_score(receptor: Path, leaders: list[Path]):
    """Score leaders (in order) in one gnina call -> list of dicts per pose."""
    with tempfile.NamedTemporaryFile("w", suffix=".sdf", delete=False) as tf:
        combined = Path(tf.name)
        for L in leaders:
            tf.write(L.read_text())
    try:
        res = subprocess.run(
            [GNINA, "--score_only", "-r", str(receptor), "-l", str(combined)],
            capture_output=True, text=True, timeout=900)
    finally:
        combined.unlink(missing_ok=True)
    if res.returncode != 0:
        return None
    vina, cnns, cnnaff = [], [], []
    for ln in res.stdout.splitlines():
        if ln.startswith("Affinity:"):
            vina.append(float(ln.split()[1]))
        elif ln.startswith("CNNscore:"):
            cnns.append(float(ln.split()[1]))
        elif ln.startswith("CNNaffinity:"):
            cnnaff.append(float(ln.split()[1]))
    if not (len(vina) == len(cnns) == len(cnnaff) == len(leaders)):
        return None
    return [{"vina": v, "cnnscore": c, "cnnaff": a}
            for v, c, a in zip(vina, cnns, cnnaff)]


def eval_target(t, out_root):
    tdir = out_root / t
    rec = tdir / "receptor.pdb"
    refs = find_refs(t)
    leaders = sorted((tdir / "leaders").glob("*_rank*.sdf"))
    if refs is None or not rec.exists() or not leaders:
        return None
    ref_rec, ref_sdfs = refs
    scores = gnina_score(rec, leaders)
    if scores is None:
        return None

    rows = []
    for L, s in zip(leaders, scores):
        rmsd = leader_rmsd(rec, L, ref_rec, ref_sdfs)
        if rmsd is None:
            continue
        m = re.search(r"rank(\d+)", L.name)
        rows.append({"rank": int(m.group(1)) if m else 999, "rmsd": rmsd, **s})
    if not rows:
        return None

    return {
        "energy": min(rows, key=lambda r: r["rank"])["rmsd"],
        "gnina_cnns": max(rows, key=lambda r: r["cnnscore"])["rmsd"],
        "gnina_cnnaff": max(rows, key=lambda r: r["cnnaff"])["rmsd"],
        "gnina_vina": min(rows, key=lambda r: r["vina"])["rmsd"],
        "ceiling": min(rows, key=lambda r: r["rmsd"])["rmsd"],
        "n": len(rows),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", nargs="?",
                    default=str(Path(__file__).parent / "manifest_baseline.txt"))
    ap.add_argument("--year", type=int, default=16)
    args = ap.parse_args(argv)
    if not Path(GNINA).exists():
        print(f"gnina not found at {GNINA} (set $GNINA)", file=sys.stderr)
        return 2

    targets = [ln.strip() for ln in Path(args.manifest).read_text().splitlines()
               if ln.strip() and not ln.startswith("#")]
    out_root = VAULT / f"casp{args.year}_ligands_research" / "out"
    cols = ["energy", "gnina_cnns", "gnina_cnnaff", "gnina_vina", "ceiling"]
    hdr = {"energy": "energy", "gnina_cnns": "cnnscore", "gnina_cnnaff": "cnnaff",
           "gnina_vina": "vina", "ceiling": "ceiling"}

    print(f"{'target':<8}" + "".join(f"{hdr[c]:>10}" for c in cols) + f"{'n':>4}")
    print("-" * 62)
    series = {c: [] for c in cols}
    for t in targets:
        r = eval_target(t, out_root)
        if r is None:
            print(f"{t:<8}{'(no leaders/gnina failed)':>40}")
            continue
        for c in cols:
            series[c].append(r[c])
        print(f"{t:<8}" + "".join(f"{r[c]:>10.2f}" for c in cols) + f"{r['n']:>4}")

    n = len(series["energy"])
    if n:
        print("-" * 62)
        print(f"{'median':<8}" +
              "".join(f"{st.median(series[c]):>10.2f}" for c in cols))
        print(f"{'<2A':<8}" +
              "".join(f"{sum(v < 2 for v in series[c]):>8}/{n}" for c in cols))
        print()
        e = st.median(series["energy"])
        best = min(("gnina_cnns", "gnina_cnnaff", "gnina_vina"),
                   key=lambda c: st.median(series[c]))
        bm = st.median(series[best])
        if bm < e - 0.1:
            print(f">> gnina {hdr[best]} IMPROVES the pick "
                  f"(median {bm:.2f} Å vs energy {e:.2f} Å). "
                  f"Adopt gnina as the rescorer.")
        else:
            print(f">> gnina does NOT beat energy ranking "
                  f"(best {hdr[best]} {bm:.2f} vs {e:.2f}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
