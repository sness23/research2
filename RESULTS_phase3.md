# Phase 3 — conformer sets: results vs baseline

_Run 2026-06-22. 15 casp16 single-ligand targets, seed 7, 24 starts × 4000 steps,
`--n-confs 32 --conformer-source openconf --save-leaders 12`, conformer-swap prob 0.2.
Re-scored with `diagnose.py` (BiSyRMSD of every leader via OST)._

Phase 3 feeds the MC a pool of 32 openconf conformers (with a conformer-swap move) instead
of a single ETKDG conformer. Goal: raise the **search ceiling** (best RMSD reachable),
which the search-vs-scoring diagnostic flagged as the Phase-1/baseline bottleneck.

## Aggregate

| metric | baseline (1 conf) | conformer set (32) |
|---|---:|---:|
| median energy_pick | 7.96 Å | 8.58 Å |
| median ceiling | 6.17 Å | **5.72 Å** |
| ceiling < 2 Å | 3/15 | **4/15** |
| found-but-misranked | 2/15 | **3/15** |
| diagnostic verdict | SAMPLING-limited | **SCORING-limited** |

## Per-target (ceiling = best-of-12 leaders; pick = lowest-energy leader)

| target | pick base | pick conf | ceil base | ceil conf | ceiling Δ |
|--------|----------:|----------:|----------:|----------:|----------:|
| L1001  |  7.47 |  8.15 | 6.17 | 7.42 | +1.25 |
| L1002  |  6.51 |  9.33 | 6.51 | 7.65 | +1.14 |
| L1003  |  6.56 |  7.06 | 6.35 | 5.62 | −0.73 |
| L3006  |  7.96 |  8.88 | 7.33 | 6.32 | −1.01 |
| L3034  |  7.44 |  5.33 | 1.58 | 1.72 | +0.14 |
| L3058  | 10.20 |  9.48 | 6.45 | 6.08 | −0.37 |
| L3083  |  8.75 |  8.58 | 2.91 | **1.63** | −1.28 |
| L3087  |  1.47 |  **1.26** | 1.47 | **1.26** | −0.21 |
| L3111  |  9.33 | 10.38 | 6.76 | **2.02** | **−4.74** |
| L3136  |  2.33 |  7.25 | 1.39 | 1.68 | +0.29 |
| L3161  | 10.44 | 10.25 | 5.27 | 8.34 | +3.07 |
| L3185  | 10.86 | 12.04 | 7.56 | 7.35 | −0.21 |
| L4010  |  5.52 |  3.98 | 2.65 | 3.06 | +0.41 |
| L4011  | 23.50 | 24.73 | 23.21| 23.46| +0.25 (broken) |
| L4013  |  9.32 |  5.72 | 4.62 | 5.72 | +1.10 |

## Reading

**Conformer sets work where flexibility was the limiter.** The biggest ceiling gains are
the flexible ligands: **L3111 6.76→2.02 Å** (a total-failure target now reaches near-native)
and **L3083 2.91→1.63 Å** (crosses into <2 Å). L3087 also tightened (1.47→1.26, LDDT_pli
0.76→0.84). The median ceiling improved (6.17→5.72) and the <2 Å count rose (3→4).

**But the result is mixed and the *pick* did not improve.** Several targets regressed in
ceiling (L1001, L1002, L3161, L4013) — the openconf pool doesn't always include the
conformer the single ETKDG embed happened to land on, and the conformer-swap move (torsion
reset) can be disruptive for rigid ligands. Median `energy_pick` got slightly *worse*
(7.96→8.58), most starkly **L3136 (2.33→7.25)**: the broader search found a lower-energy
*non-native* pose and ranked it above the near-native one that is still in the leaders.

**The bottleneck shifted from sampling to scoring.** Better sampling surfaced both more
near-native poses (ceiling↑) *and* more low-energy decoys (pick↑), so the net is "we now
find a good pose more often but still don't *pick* it." That asymmetry is the signature of
a scoring problem. The diagnostic verdict flipped to **SCORING-limited**: in 3 targets
(L3034 ceil 1.72/pick 5.33; L3083 1.63/8.58; L3136 1.68/7.25) a near-native pose is in the
leader set but the energy mis-ranks it. (The flip sits right at the threshold — found_mis
3 vs the required 3 — so read it as "sampling is no longer the *sole* limiter," not "sampling
is solved.")

## Implication for the roadmap

- **Phase 4 (Outrank) is now the indicated next step.** With near-native poses present in
  the leaders but mis-ranked, a free-energy-like rescore of the leaders directly attacks the
  binding constraint — and matches the paper's central thesis (ranking is the hard part).
- **Optional Phase-3 polish (cheaper, do first or in parallel):** (a) always include the
  single ETKDG conformer in the pool so a good default geometry is never lost; (b) tune
  `--p-conf-swap` / `--n-confs`; (c) investigate the regressors (L1001/L1002/L3161) and the
  L4011 outlier (ligand escaping the sphere?). These could recover the targets that lost
  ceiling without touching scoring.

Re-run: `run_casp.py <T> --n-confs 32 --save-leaders 12 --seed 7` then
`python3 diagnose.py manifest_baseline.txt --year 16`.
