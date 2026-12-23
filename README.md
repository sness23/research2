# research_dock

A clean-room re-implementation of the **Research** Monte-Carlo protein–ligand
docking program described in:

> Hart, T.N., **Ness, S.R.**, Read, R.J. (1997).
> *Critical Evaluation of the Research Docking Program for the CASP2 Challenge.*
> Proteins: Structure, Function, and Genetics, Suppl. 1:205–209.
> <https://pubmed.ncbi.nlm.nih.gov/9485513/>

The engine docks a flexible ligand into a **rigid** protein using **multiple-start
Monte-Carlo simulated annealing** over the ligand's translational, rotational and
torsional degrees of freedom, scored with a pairwise van der Waals + Coulomb
energy that uses **neutralized charge groups**. It is wired to dock the CASP15/16
targets curated in `~/data/vaults/casp` and score them with that suite's OST
pipeline (LDDT_pli + BiSyRMSD).

## Algorithm map (paper → code)

| Paper concept | Module |
|---|---|
| Pairwise vdW + Coulomb, neutral charge groups, dielectric 1 | `research_dock/ff/energy.py`, `ff/params.py`, `prep/receptor.py` |
| Flexible ligand (translation + rotation + torsion DOF) | `research_dock/pose.py` |
| Constraint set (sphere bounding the ligand center) | `research_dock/constraint.py` |
| Multiple-start simulated annealing, refine vs full mode | `research_dock/mc.py` |
| Cluster output to remove duplicates | `research_dock/cluster.py` |
| Conformer sets *(Phase 3, implemented)* | `research_dock/conformers.py`, `prep/ligand.py`, `mc.py` |
| Floating algorithm *(Phase 2, planned)* | `research_dock/floating.py` |
| Outrank rescorer *(Phase 4, planned)* | `research_dock/outrank.py` |

## Status — Phase 1 (working dock)

Implemented and validated end-to-end: ligand prep (RDKit ETKDG embed, rotatable
bonds, Gasteiger charges) → rigid-receptor prep (PDB parse, binding-site sphere
selection, neutral-charge-group electrostatics) → multiple-start SA search →
RMSD clustering → SDF poses → OST scoring.

**Phase-1 deviation from the paper — soft repulsion.** The paper *hard-rejects*
clashed Monte-Carlo trials and relies on the *floating algorithm* to first relieve
the random-start clashes. Until the floating algorithm lands (Phase 2), Phase 1
uses a **soft, capped repulsion** (`ff/energy.py: PAIR_ENERGY_CAP`) so the
annealing can itself relax a clashing start into the pocket instead of escaping
to solvent. This is the single intentional departure from the 1997 method.

**Known Phase-1 simplifications** (each removed in a later phase):
- Heavy-atom-only protein charges with a compact template; polar-H placement and
  geometric H-bonding arrive with Outrank (Phase 4).
- ~~Single ETKDG conformer per start~~ — superseded by Phase 3 conformer sets (below);
  `--n-confs 1` still selects the single-conformer Phase-1 behavior.
- Lowest-energy ranking only; the Outrank free-energy-like rescore (Phase 4) is
  what the paper used to pick among low-energy poses.

## Phase 3 — conformer sets (implemented)

Instead of a single embedded conformer, the engine can sample among a **pool of
pre-generated base geometries** — the modern stand-in for the paper's "conformer
set". The pool comes from [openconf](https://github.com/rowansci/openconf)
(Rowan's torsion-library-biased MC generator, run in its own venv via
`research_dock/conformers.py`), with an RDKit `EmbedMultipleConfs` fallback. All
conformers share one atom order, so the per-atom topology (charges, torsions,
non-bonded pairs) is computed once and reused.

Each annealing start is pinned to one conformer (spread evenly across the pool),
and a **conformer-swap move** (`--p-conf-swap`, default 0.2) lets a trajectory
jump to another base geometry mid-search — a large torsional move the continuous
torsion steps can't make. openconf is a *generator, not a ranker*: it supplies
diversity, the docking energy does the ranking.

Enable with `--n-confs N` (e.g. `--n-confs 32`); choose the generator with
`--conformer-source {openconf,rdkit}`. This phase targets the **sampling**
bottleneck identified by `diagnose.py` (search-vs-scoring; see `RESULTS_diagnostic.md`).

## Install / run

No install required (depends on `rdkit`, `numpy`, `scipy`, already present):

```bash
cd ~/github/sness23/research2

# unit smoke test (hermetic, no CASP data)
PYTHONPATH=. python3 tests/test_smoke.py

# dock a ligand into a rigid receptor, given a constraint-sphere center
PYTHONPATH=. python3 -m research_dock.cli dock \
    --receptor receptor.pdb --smiles "Cc1ccccc1" \
    --center -13.1,8.0,44.9 --radius 7 --n-starts 24 --n-steps 4000 \
    --out pose.sdf -v

# dock a CASP target (constraint sphere = crystal reference-ligand centroid)
PYTHONPATH=. python3 run_casp.py L3087 --n-starts 24 --n-steps 4000 -v

# Phase 3: dock with a 32-conformer set (openconf pool + conformer-swap moves)
PYTHONPATH=. python3 run_casp.py L3087 --n-starts 24 --n-steps 4000 \
    --n-confs 32 --conformer-source openconf -v
```

Editable install (optional, enables the `research-dock` console script):

```bash
pip install -e .
research-dock dock --receptor receptor.pdb --smiles "CCO" --center 0,0,0 --radius 6
```

## CASP integration

`run_casp.py` reads the canonical inputs and emits the exact layout the suite's
scorer consumes — **no scorer changes needed**:

```
~/data/vaults/casp/casp{YEAR}_ligands_research/out/<TARGET>/
    receptor.pdb
    poses/<lig_id>_best.sdf
```

Score with OST:

```bash
cd ~/data/vaults/casp
python3 score_docking.py \
    casp16_ligands_research/out casp16_ligands_research/out/lddt_pli
# -> summary.csv with lddt_pli + bisy_rmsd per ligand
```

## Roadmap

- **Phase 2 — Floating algorithm.** Grid-based clash score, MC-minimized from each
  random start before the energy MC; restores the paper's clash-free-start +
  hard-rejection scheme.
- **Phase 3 — Conformer sets.** ✅ Implemented (see above): openconf/RDKit
  conformer pool sampled per start + conformer-swap MC moves (`--n-confs`).
- **Phase 4 — Outrank.** `g = 0.02·ΔA_NP − 4.0·S_hbond + 2.5·N_buried +
  0.7·N_dihedrals + 14.0` (buried nonpolar SASA via `rdFreeSASA`, geometric
  H-bonds, unsatisfied buried donors/acceptors) to re-rank cluster leaders.
- **Phase 5 — Blind mode + batch.** `--box` from `pocket_finder`'s `DockingBox`
  for prospective docking; manifest runner; comparison vs. the other suite dockers.
