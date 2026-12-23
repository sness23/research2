#!/usr/bin/env python3
"""Search-vs-scoring diagnostic.

For each target, OST-score every saved cluster leader (run with
`run_casp.py --save-leaders N`) and compare:

  * energy pick   = BiSyRMSD of the lowest-energy leader  (what ranking gives us)
  * search ceiling = best BiSyRMSD over ALL leaders        (what the search found)

If the ceiling is frequently < 2 Å while the energy pick is not, the native pose
is being *found but mis-ranked* -> the bottleneck is scoring (build Outrank). If
the ceiling itself is poor, the search isn't sampling native -> improve sampling
(conformer sets / floating).

Usage: python3 diagnose.py [manifest] [--year 16]
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile
from pathlib import Path
import statistics as st

VAULT = Path(os.environ.get("CASP_VAULT", os.path.expanduser("~/data/vaults/casp")))
sys.path.insert(0, str(VAULT))
from score_docking import find_refs, run_ost, parse_result  # noqa: E402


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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", nargs="?",
                    default=str(Path(__file__).parent / "manifest_baseline.txt"))
    ap.add_argument("--year", type=int, default=16)
    args = ap.parse_args(argv)

    targets = [ln.strip() for ln in Path(args.manifest).read_text().splitlines()
               if ln.strip() and not ln.startswith("#")]
    out_root = VAULT / f"casp{args.year}_ligands_research" / "out"

    print(f"{'target':<8}{'energy_pick':>12}{'ceiling':>9}{'ceil_rank':>10}"
          f"{'n_lead':>7}")
    print("-" * 46)
    picks, ceils, found_mis = [], [], 0
    for t in targets:
        tdir = out_root / t
        rec = tdir / "receptor.pdb"
        refs = find_refs(t)
        leaders = sorted((tdir / "leaders").glob("*_rank*.sdf"))
        if refs is None or not rec.exists() or not leaders:
            print(f"{t:<8}{'(no leaders/refs)':>38}")
            continue
        ref_rec, ref_sdfs = refs
        scored = []
        for L in leaders:
            m = re.search(r"rank(\d+)", L.name)
            rank = int(m.group(1)) if m else 999
            r = leader_rmsd(rec, L, ref_rec, ref_sdfs)
            if r is not None:
                scored.append((rank, r))
        if not scored:
            print(f"{t:<8}{'(OST failed)':>38}")
            continue
        energy_pick = min(r for rk, r in scored if rk == min(rk for rk, _ in scored))
        ceil_rank, ceiling = min(((rk, r) for rk, r in scored), key=lambda x: x[1])
        picks.append(energy_pick)
        ceils.append(ceiling)
        if ceiling < 2.0 <= energy_pick:
            found_mis += 1
        print(f"{t:<8}{energy_pick:>12.2f}{ceiling:>9.2f}{ceil_rank:>10}"
              f"{len(scored):>7}")

    if picks:
        n = len(picks)
        print("-" * 46)
        print(f"median energy_pick : {st.median(picks):.2f} Å   "
              f"(<2 Å: {sum(p < 2 for p in picks)}/{n})")
        print(f"median ceiling     : {st.median(ceils):.2f} Å   "
              f"(<2 Å: {sum(c < 2 for c in ceils)}/{n})")
        print(f"found-but-misranked: {found_mis}/{n} targets "
              f"(ceiling<2 Å but energy pick >=2 Å)")
        print()
        if found_mis >= max(2, n // 4):
            print(">> SCORING-limited: native is sampled but mis-ranked. "
                  "Prioritize Outrank (Phase 4).")
        else:
            print(">> SAMPLING-limited: native rarely in the leader set. "
                  "Prioritize conformer sets / floating (Phase 2-3).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
