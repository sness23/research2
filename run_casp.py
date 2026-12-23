#!/usr/bin/env python3
"""Dock a CASP target with research_dock and emit poses in the layout the
casp-suite OST scorer (`score_docking.py`) consumes:

    <vault>/casp{YEAR}_ligands_research/out/<TARGET>/
        receptor.pdb                 # copied from the canonical input
        poses/<lig_id>_best.sdf      # best Research pose per ligand

Constraint sphere = centered on the crystal reference-ligand centroid
(retrospective, faithful to the paper). After running, score with:

    cd <vault> && python3 score_docking.py \
        casp16_ligands_research/out casp16_ligands_research/out/lddt_pli

Usage:
    python3 run_casp.py L3087
    python3 run_casp.py L3087 --year 16 --n-starts 30 --n-steps 4000 -v
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

from research_dock.dock import dock

VAULT = Path(os.environ.get("CASP_VAULT", os.path.expanduser("~/data/vaults/casp")))


def find_input(target: str, year: int | None):
    years = [year] if year else [16, 15, 17]
    for y in years:
        d = VAULT / "inputs" / f"casp{y}" / target
        if (d / "target.json").exists() and (d / "receptor.pdb").exists():
            return y, d
    raise SystemExit(
        f"no input with receptor.pdb for {target} under {VAULT}/inputs "
        f"(years tried: {years})")


def ref_centroid(year: int, target: str, lig_id: str) -> np.ndarray | None:
    """Centroid of the crystal reference ligand matching `lig_id` (e.g. lig_01).

    Falls back to the centroid of all reference ligands for the target.
    """
    rdir = VAULT / f"casp{year}_ligands" / "refs" / target
    if not rdir.is_dir():
        return None
    matches = sorted(rdir.glob(f"{lig_id}_*.sdf")) or sorted(rdir.glob("lig_*.sdf"))
    coords = []
    for sdf in matches:
        for mol in Chem.SDMolSupplier(str(sdf), removeHs=False):
            if mol is None or mol.GetNumConformers() == 0:
                continue
            conf = mol.GetConformer()
            coords.extend(list(conf.GetAtomPosition(i))
                          for i in range(mol.GetNumAtoms()))
        if matches and sdf == matches[0] and coords:
            break   # prefer a single reference copy (one pocket)
    if not coords:
        return None
    return np.asarray(coords, dtype=float).mean(axis=0)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Dock a CASP target with research_dock")
    ap.add_argument("target", help="CASP target id, e.g. L3087")
    ap.add_argument("--year", type=int, default=None, help="15/16/17 (auto if omitted)")
    ap.add_argument("--radius", type=float, default=7.0)
    ap.add_argument("--n-starts", type=int, default=20)
    ap.add_argument("--n-steps", type=int, default=3000)
    ap.add_argument("--mode", choices=["full", "refine"], default="full")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-coulomb", action="store_true")
    ap.add_argument("--n-confs", type=int, default=1,
                    help="conformer-set size (Phase 3); 1 = single ETKDG conformer")
    ap.add_argument("--conformer-source", choices=["openconf", "rdkit"],
                    default="openconf",
                    help="conformer generator when --n-confs > 1")
    ap.add_argument("--p-conf-swap", type=float, default=0.2,
                    help="per-step probability of a conformer-swap MC move")
    ap.add_argument("--no-hbond", action="store_true",
                    help="disable the explicit directional H-bond energy term")
    ap.add_argument("--floating", action="store_true",
                    help="Phase-2 floating: clash-relieve each start before the "
                         "energy MC (grid-based)")
    ap.add_argument("--save-leaders", type=int, default=0,
                    help="also write top-N energy-ranked leaders to leaders/")
    ap.add_argument("--rescore", choices=["none", "gnina"], default="none",
                    help="re-rank leaders with a gnina CNN rescore and ship its "
                         "pick as the best pose (instead of lowest-energy)")
    ap.add_argument("--rescore-metric",
                    choices=["cnnaffinity", "cnnscore", "vina"],
                    default="cnnaffinity",
                    help="gnina metric to rank by (cnnaffinity won on casp16)")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args(argv)

    year, in_dir = find_input(args.target, args.year)
    target_json = json.loads((in_dir / "target.json").read_text())
    receptor_pdb = in_dir / "receptor.pdb"

    out_dir = VAULT / f"casp{year}_ligands_research" / "out" / args.target
    poses_dir = out_dir / "poses"
    poses_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(receptor_pdb, out_dir / "receptor.pdb")

    ligands = target_json.get("ligands", [])
    print(f"[{args.target}] casp{year}: {len(ligands)} ligand(s); "
          f"receptor {receptor_pdb}")

    n_ok = 0
    for lig in ligands:
        lig_id = lig["id"]
        smiles = lig.get("smiles")
        if not smiles:
            print(f"  [skip] {lig_id}: no SMILES", file=sys.stderr)
            continue
        center = ref_centroid(year, args.target, lig_id)
        if center is None:
            print(f"  [skip] {lig_id}: no crystal ref for constraint center",
                  file=sys.stderr)
            continue
        print(f"  {lig_id}: {smiles}  center={np.round(center, 2).tolist()}")
        res = dock(
            receptor_pdb=str(receptor_pdb), center=center, radius=args.radius,
            smiles=smiles, name=lig_id, mode=args.mode,
            n_starts=args.n_starts, n_steps=args.n_steps, seed=args.seed,
            coulomb=not args.no_coulomb, n_confs=args.n_confs,
            conformer_source=args.conformer_source, p_conf_swap=args.p_conf_swap,
            hbond=not args.no_hbond, floating=args.floating,
            verbose=args.verbose,
        )
        out_sdf = poses_dir / f"{lig_id}_best.sdf"
        # need leader files on disk to rescore; default to 12 when rescoring
        k = args.save_leaders or (12 if args.rescore != "none" else 0)
        leader_paths = (res.write_leaders(out_dir / "leaders", lig_id, k=k)
                        if k else [])
        b = res.best
        if args.rescore == "gnina" and leader_paths:
            from research_dock.rescore import gnina_rescore
            ranked = gnina_rescore(receptor_pdb, leader_paths,
                                   metric=args.rescore_metric)
            if ranked:
                shutil.copy2(ranked[0].path, out_sdf)
                print(f"    -> {out_sdf}  (gnina {args.rescore_metric} pick: "
                      f"{ranked[0].path.name}, CNNaff {ranked[0].cnnaffinity:.2f}; "
                      f"energy-best was E={b['energy']:.1f})")
                n_ok += 1
                continue
            print("    [rescore] gnina unavailable/failed; using energy pick",
                  file=sys.stderr)
        res.write_sdf(str(out_sdf))
        print(f"    -> {out_sdf}  (E = {b['energy']:.3f} kcal/mol, "
              f"cluster size {b['cluster_size']})")
        n_ok += 1

    print(f"[{args.target}] wrote {n_ok} pose(s) to {out_dir}")
    return 0 if n_ok else 1


if __name__ == "__main__":
    sys.exit(main())
