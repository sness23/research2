# Phase 5 (rescorer) — gnina CNN rescore: the ranking wall, cracked

_Run 2026-06-24. The 15 casp16 leaders (32-conformer sets + explicit H-bond energy) re-ranked
by gnina v1.3.2, then the gnina pick scored by the suite's OST pipeline (`score_docking.py`)._

The diagnostic localized the bottleneck to **ranking** — the search finds near-native poses
(ceiling 4.49 Å) but lowest-energy and the paper's Outrank both mis-rank them. gnina's CNN
(trained on PDBbind to recognize native-like poses) is the modern stand-in for a learned
Outrank, in the same "use modern tools" spirit as the openconf conformer bridge. research_dock
does the **search**; gnina does the **ranking**.

## Which gnina metric ranks best (BiSyRMSD of the picked pose)

| pick metric | median | <2 Å |
|---|---:|---:|
| lowest-energy (research_dock) | 8.88 | 0/15 |
| gnina CNNscore (pose quality) | 8.68 | 2/15 |
| **gnina CNNaffinity (binding strength)** | **6.39** | **3/15** |
| gnina Vina-like affinity | 9.80 | 0/15 |
| ceiling (best leader available) | 4.49 | 3/15 |

**CNNaffinity wins** and is now the default rescore metric. It recovered **five targets to
their exact search ceiling**: L3006 8.88→1.74, L3034 9.30→1.69, **L3087 9.37→1.55** (undoing
the H-bond-energy ranking regression), L3111 10.25→2.46, L3083 3.03→2.06. Where the ceiling is
good, CNNaffinity now *picks* it.

## Official OST scorecard — full stack vs baseline

research_dock = multi-start MC + **conformer sets (Phase 3)** + **explicit H-bond energy
(Phase 5a)**; ranked by **gnina CNNaffinity (Phase 5b)**.

| metric | original baseline | full stack |
|---|---:|---:|
| median BiSyRMSD | 7.96 Å | **6.39 Å** |
| BiSyRMSD < 2 Å | 1/15 | **3/15** |
| BiSyRMSD < 5 Å | 2/15 | **6/15** |
| median LDDT_pli | 0.22 | **0.29** |
| LDDT_pli > 0.5 (high quality) | 2/15 | **5/15** |

High-quality targets (LDDT_pli > 0.5): **L3006 0.76, L3034 0.73, L3083 0.69, L3087 0.77,
L3111 0.64**. Baseline had only L3087 and L3136. Net: gained L3006/L3034/L3083/L3111,
lost L3136 (its ceiling regressed to 4.49 under the H-bond search and gnina mis-ranks it).

## The journey (median, 15 casp16 targets)

| stage | search ceiling | shipped pick |
|---|---:|---:|
| baseline (1 ETKDG conf, energy rank) | 6.17 | 7.96 |
| + conformer sets (Phase 3) | 5.72 | 8.58 |
| + explicit H-bond energy (Phase 5a) | **4.49** | 8.88 |
| + gnina CNNaffinity rescore (Phase 5b) | 4.49 | **6.39** |

Two independent gains compounded: conformer sets + the H-bond energy term drove the **search
ceiling** 6.17 → 4.49 Å (we now *find* a near-native pose for ~6/15), and the gnina rescore
converted that ceiling into the **shipped pick** (8.88 → 6.39 Å, 5/15 high-quality). Neither
alone sufficed — better sampling was wasted on lowest-energy ranking, and gnina can only pick
what the search found.

## What's left

The remaining wall is the **search ceiling for the other ~9 targets** (L1001/L1002/L3058/
L3161/L3185 ceilings 6–8 Å; L4011 broken at 23 Å) — gnina can't pick a near-native pose that
isn't in the leader set. So the next lever swings back to **sampling/setup**: Phase 2 floating
algorithm (clash-free starts), wider conformer pools, fixing the L4011 outlier (ligand
escaping the constraint sphere?), and revisiting the constraint-sphere radius/centering.

## Productionization

`research_dock/rescore.py` (`gnina_rescore`) + `run_casp.py --rescore gnina
[--rescore-metric cnnaffinity]` ship the gnina pick as `poses/<lig>_best.sdf`. Falls back to
the lowest-energy pose if gnina is missing/fails. `eval_gnina.py` reproduces the comparison
table above on saved leaders.

Re-run: `run_casp.py <T> --n-confs 32 --save-leaders 12 --seed 7 --rescore gnina` then
`score_docking.py`.
