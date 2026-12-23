"""Command-line interface for research_dock.

    python3 -m research_dock.cli dock \
        --receptor receptor.pdb --smiles "CCO" \
        --center 10,20,30 --radius 7 --n-starts 20 --out pose.sdf
"""
from __future__ import annotations

import argparse
import sys

import numpy as np

from .dock import dock


def _parse_xyz(s: str) -> np.ndarray:
    parts = s.replace(" ", "").split(",")
    if len(parts) != 3:
        raise argparse.ArgumentTypeError("--center must be 'x,y,z'")
    return np.array([float(p) for p in parts])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="research_dock")
    sub = ap.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("dock", help="dock a ligand into a rigid receptor")
    d.add_argument("--receptor", required=True, help="rigid-protein PDB")
    src = d.add_mutually_exclusive_group(required=True)
    src.add_argument("--smiles", help="ligand SMILES")
    src.add_argument("--sdf", help="ligand SDF (uses its 3D coords)")
    d.add_argument("--center", required=True, type=_parse_xyz,
                   help="constraint-sphere center 'x,y,z'")
    d.add_argument("--radius", type=float, default=7.0)
    d.add_argument("--mode", choices=["full", "refine"], default="full")
    d.add_argument("--n-starts", type=int, default=20)
    d.add_argument("--n-steps", type=int, default=3000)
    d.add_argument("--seed", type=int, default=0)
    d.add_argument("--no-coulomb", action="store_true",
                   help="van der Waals only (no electrostatics)")
    d.add_argument("--n-confs", type=int, default=1,
                   help="conformer-set size (Phase 3); 1 = single ETKDG conformer")
    d.add_argument("--conformer-source", choices=["openconf", "rdkit"],
                   default="openconf", help="conformer generator when --n-confs > 1")
    d.add_argument("--p-conf-swap", type=float, default=0.2,
                   help="per-step probability of a conformer-swap MC move")
    d.add_argument("--no-hbond", action="store_true",
                   help="disable the explicit directional H-bond energy term")
    d.add_argument("--floating", action="store_true",
                   help="Phase-2 floating: clash-relieve each start (grid-based)")
    d.add_argument("--name", default="ligand")
    d.add_argument("--out", default="pose.sdf", help="output SDF for best pose")
    d.add_argument("-v", "--verbose", action="store_true")

    args = ap.parse_args(argv)
    if args.cmd == "dock":
        res = dock(
            receptor_pdb=args.receptor,
            center=args.center, radius=args.radius,
            smiles=args.smiles, sdf_path=args.sdf,
            name=args.name, mode=args.mode,
            n_starts=args.n_starts, n_steps=args.n_steps,
            seed=args.seed, coulomb=not args.no_coulomb,
            n_confs=args.n_confs, conformer_source=args.conformer_source,
            p_conf_swap=args.p_conf_swap, hbond=not args.no_hbond,
            floating=args.floating, verbose=args.verbose,
        )
        res.write_sdf(args.out)
        b = res.best
        print(f"best pose: E = {b['energy']:.3f} kcal/mol "
              f"(cluster size {b['cluster_size']}) -> {args.out}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
