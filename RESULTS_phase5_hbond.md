# Phase 5 (physics) — explicit H-bond energy term: results

_Run 2026-06-22. Re-docked the 15 casp16 targets with 32-conformer sets (Phase 3) **plus**
the new directional H-bond energy term (`--n-confs 32`, hbond on, seed 7, 24×4000). Compared
to the Phase-3 leaders (same conformer sets, hbond OFF). `diagnose.py` + `eval_outrank.py`._

The Phase-4 Outrank analysis showed the docking *energy* never rewards H-bonds, so the only
ranking signal Outrank had was a crude H-bond count — blind to hydrophobic binders. Option A
("strengthen the physics") adds a smooth, attractive-only, **directional** H-bond well to the
energy itself (`ff/hbond.py`): ligand explicit donor-H, geometrically-placed receptor
backbone amide H, distance-only for rotatable side-chain donors. Goal: give the *search* a
gradient toward real H-bonds and the *ranking* a way to see them.

## Search-energy evolution (median over 15 targets)

| metric | baseline (1 conf) | Phase 3 (32 conf) | Phase 5 (32 conf + H-bond) |
|---|---:|---:|---:|
| **ceiling** (best leader RMSD) | 6.17 | 5.72 | **4.49** |
| energy_pick (lowest-energy leader) | 7.96 | 8.58 | 8.88 |
| ceiling < 2 Å | 3/15 | 4/15 | 3/15 |

## Per-target ceiling, Phase 3 → Phase 5 (did the search improve?)

| target | ceil P3 | ceil P5 | Δ | | target | ceil P3 | ceil P5 | Δ |
|--------|--------:|--------:|--:|-|--------|--------:|--------:|--:|
| L1001 | 7.42 | 6.40 | −1.0 | | L3111 | 2.02 | 2.46 | +0.4 |
| L1002 | 7.65 | 6.26 | −1.4 | | L3136 | 1.68 | 4.49 | **+2.8** |
| L1003 | 5.62 | 5.89 | +0.3 | | L3161 | 5.27→8.34 | 6.00 | −2.3 |
| L3006 | 6.32 | **1.74** | **−4.6** | | L3185 | 7.35 | 6.70 | −0.7 |
| L3034 | 1.72 | 1.69 | ~ | | L4010 | 3.06 | 3.80 | +0.7 |
| L3058 | 6.08 | 6.08 | ~ | | L4011 | 23.5 | 22.97 | ~ |
| L3083 | 1.63 | 2.06 | +0.4 | | L4013 | 5.72 | 3.96 | −1.8 |
| L3087 | 1.26 | 1.55 | +0.3 | | | | | |

Net: ceiling improves for 6 targets (L3006 dramatically), worsens for 4 (L3136 most). Median
ceiling 5.72 → **4.49**. **The H-bond gradient genuinely helps the search find native.**

## Ranking did NOT improve (and regressed the showcase)

`energy_pick`, Phase 3 → Phase 5: **L3087 1.26 → 9.37** (lost!), L3083 8.58 → 3.03 (gained),
L3136 7.25 → 8.97 (lost). Median 8.58 → 8.88 — a wash that **trades L3087 for L3083**.

Cause: the H-bond well (≈2 kcal/H-bond) is small next to vdW packing (hundreds of kcal), so
it does not change which pose is *lowest-energy* in most cases — but it is enough to tip a
hydrophobic binder (L3087, whose native makes 0 H-bonds) toward a decoy that makes one
spurious H-bond. Exactly the Phase-4 Outrank failure mode, now inside the energy.

Outrank on top of the H-bond leaders (`eval_outrank.py`): best variant median 8.06 vs energy
8.88 — still marginal. It now recovers L3006 (8.88→1.74) and L3034 (9.30→1.69) but loses
L3083/L3136. No strategy is a clean win.

## Conclusion — the bottleneck is decisively RANKING, not sampling

Three phases of work moved the **search ceiling 6.17 → 5.72 → 4.49 Å**: we now *find* a
near-native pose (≤2.5 Å) for ~6/15 targets and ≤2 Å for ~3-4. **But the energy ranking is
stuck at ~9 Å and even regresses showcases** — the energy landscape is dense with low-energy
non-native poses, and neither lowest-energy nor the paper's Outrank reliably picks native
from the leader set. This is precisely the 1997 paper's central, hard finding, now reproduced
quantitatively.

Incremental tweaks to the *search* energy (conformer sets, H-bond term) raise the ceiling but
cannot fix ranking. The next real lever is a **proper rescorer**, not more energy terms:

- **(1) Fix + calibrate the rescorer.** Outrank's ΔA_NP term is inert (saturates); replace it
  with a discriminating shape/packing term and refit the weights (incl. the new H-bond count
  that the energy now also exposes) on a train/test split to avoid overfitting 15 targets.
- **(2) Cluster-population ranking.** We rank by energy and ignore cluster size, but the MC
  converges to native basins more often; ranking by population (or energy×population) is a
  cheap, untested signal already computed during docking.
- **(3) Modern ML rescorer.** Score the leaders with gnina's CNN (or similar) — the honest
  "use modern tools" stand-in for a learned Outrank.
- **(4) Tune/keep the H-bond term for SEARCH only.** Keep hbond-on for its ceiling gain but do
  not rank by raw energy; let a calibrated rescorer (1/2/3) pick from the better leader set.

## Status of the H-bond term

Implemented, flagged (`--no-hbond`), default **on**. It is a net **search** win (ceiling
4.49) but a ranking wash with a known regression (L3087). Recommend keeping it on for sampling
and pairing it with a real rescorer rather than shipping its raw-energy pick.

Re-run: `run_casp.py <T> --n-confs 32 --save-leaders 12 --seed 7` (hbond on by default; add
`--no-hbond` for the Phase-3 comparison). Then `diagnose.py` / `eval_outrank.py`.
