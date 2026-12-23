#!/usr/bin/env python3
"""Evaluate the Outrank rescorer (Phase 4) against plain lowest-energy ranking.

For each target it loads the saved cluster leaders (from `run_casp.py
--save-leaders N`), OST-scores every leader's BiSyRMSD, and compares three picks:

  * energy_pick  = RMSD of the lowest-energy leader   (rank01; what we ship now)
  * outrank_pick = RMSD of the lowest-Outrank-g leader (what Phase 4 would ship)
  * ceiling      = best RMSD over all leaders          (the search ceiling)

If outrank_pick tracks the ceiling better than energy_pick, the Outrank rescore
is converting "found but mis-ranked" poses into picks — the Phase-4 goal.

Usage: python3 eval_outrank.py [manifest] [--year 16]
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile
from pathlib import Path
import statistics as st

import numpy as np
from rdkit import Chem
from rdkit.Chem import Lipinski

VAULT = Path(os.environ.get("CASP_VAULT", os.path.expanduser("~/data/vaults/casp")))
sys.path.insert(0, str(VAULT))
sys.path.insert(0, str(Path(__file__).parent))
from score_docking import find_refs, run_ost, parse_result   # noqa: E402
from research_dock.outrank import (                            # noqa: E402
    load_receptor_hb, OutrankScorer, SITE_PAD)


def _coords(mol):
    conf = mol.GetConformer()
    return np.array([list(conf.GetAtomPosition(i))
                     for i in range(mol.GetNumAtoms())], dtype=float)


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


def eval_target(t, out_root):
    tdir = out_root / t
    rec_pdb = tdir / "receptor.pdb"
    refs = find_refs(t)
    leaders = sorted((tdir / "leaders").glob("*_rank*.sdf"))
    if refs is None or not rec_pdb.exists() or not leaders:
        return None
    ref_rec, ref_sdfs = refs

    # load every leader pose (mol + coords + energy rank), score Outrank g + RMSD
    mols, coords, ranks = [], [], []
    for L in leaders:
        m = next((x for x in Chem.SDMolSupplier(str(L), removeHs=False)
                  if x is not None), None)
        if m is None:
            continue
        mols.append(m)
        coords.append(_coords(m))
        mr = re.search(r"rank(\d+)", L.name)
        ranks.append(int(mr.group(1)) if mr else 999)
    if not mols:
        return None

    # receptor site: center on the pose cloud, cover all leaders + a pad
    cloud = np.vstack(coords)
    center = cloud.mean(0)
    reach = float(np.linalg.norm(cloud - center, axis=1).max())
    rec = load_receptor_hb(str(rec_pdb), center, cutoff=reach + SITE_PAD)
    n_dih = Lipinski.NumRotatableBonds(mols[0])
    scorer = OutrankScorer(rec, n_dihedral=n_dih)

    rows = []
    for m, xyz, L, rk in zip(mols, coords, leaders, ranks):
        g = scorer.score(m, xyz).g
        rmsd = leader_rmsd(rec_pdb, L, ref_rec, ref_sdfs)
        if rmsd is not None:
            rows.append({"rank": rk, "g": g, "rmsd": rmsd})
    if not rows:
        return None

    def outrank_pick(topn):
        # Outrank re-ranks only the top-n lowest-energy leaders (n=0 -> all):
        # the docking energy proposes a shortlist, Outrank picks within it.
        pool = [r for r in rows if topn == 0 or r["rank"] <= topn]
        return min(pool, key=lambda r: r["g"])["rmsd"] if pool else None

    energy_pick = min(rows, key=lambda r: r["rank"])["rmsd"]
    ceiling = min(rows, key=lambda r: r["rmsd"])["rmsd"]
    return {
        "energy_pick": energy_pick,
        "outrank_all": outrank_pick(0),
        "outrank_top6": outrank_pick(6),
        "outrank_top4": outrank_pick(4),
        "outrank_top3": outrank_pick(3),
        "ceiling": ceiling,
        "n": len(rows),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", nargs="?",
                    default=str(Path(__file__).parent / "manifest_baseline.txt"))
    ap.add_argument("--year", type=int, default=16)
    args = ap.parse_args(argv)

    targets = [ln.strip() for ln in Path(args.manifest).read_text().splitlines()
               if ln.strip() and not ln.startswith("#")]
    out_root = VAULT / f"casp{args.year}_ligands_research" / "out"

    cols = ["energy_pick", "outrank_all", "outrank_top6",
            "outrank_top4", "outrank_top3", "ceiling"]
    hdr = {"energy_pick": "energy", "outrank_all": "or_all",
           "outrank_top6": "or_top6", "outrank_top4": "or_top4",
           "outrank_top3": "or_top3", "ceiling": "ceiling"}
    print(f"{'target':<8}" + "".join(f"{hdr[c]:>9}" for c in cols) + f"{'n':>4}")
    print("-" * 66)
    series = {c: [] for c in cols}
    for t in targets:
        r = eval_target(t, out_root)
        if r is None:
            print(f"{t:<8}{'(no leaders/refs)':>40}")
            continue
        for c in cols:
            series[c].append(r[c])
        print(f"{t:<8}" + "".join(f"{r[c]:>9.2f}" for c in cols) + f"{r['n']:>4}")

    n = len(series["energy_pick"])
    if n:
        print("-" * 66)
        print(f"{'median':<8}" +
              "".join(f"{st.median(series[c]):>9.2f}" for c in cols))
        print(f"{'<2 Å':<8}" +
              "".join(f"{sum(v < 2 for v in series[c]):>8}/{n}" for c in cols))
        print()
        e = st.median(series["energy_pick"])
        best_c = min(("outrank_all", "outrank_top6", "outrank_top4",
                      "outrank_top3"), key=lambda c: st.median(series[c]))
        bm = st.median(series[best_c])
        if bm < e - 0.1:
            print(f">> Best strategy: {best_c} (median {bm:.2f} Å vs energy "
                  f"{e:.2f} Å). Adopt energy-shortlist + Outrank re-rank.")
        else:
            print(f">> No Outrank strategy beats energy ranking "
                  f"(best {best_c} {bm:.2f} vs {e:.2f}). Refine the terms.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
