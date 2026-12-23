# Search-vs-scoring diagnostic — results

_Run 2026-06-21. 15 casp16 single-ligand targets, seed 7, 24 starts × 4000 steps,
`--save-leaders 12`. Each leader OST-scored (BiSyRMSD) via `diagnose.py`._

**Question.** Is the docking bottleneck *scoring* (a near-native pose is sampled but
mis-ranked → build Outrank, Phase 4) or *sampling* (a near-native pose is rarely even in
the leader set → conformer sets / floating, Phase 2–3)?

**Method.** For each target compare:
- `energy_pick`  = BiSyRMSD of the lowest-energy leader (what our ranking returns)
- `ceiling`      = best BiSyRMSD over all 12 saved cluster leaders (what the search found)

| target | energy_pick (Å) | ceiling (Å) | ceil_rank | n_lead |
|--------|----------------:|------------:|----------:|-------:|
| L1001  |  7.47 | 6.17  | 11 | 12 |
| L1002  |  6.51 | 6.51  |  1 | 12 |
| L1003  |  6.56 | 6.35  |  9 | 12 |
| L3006  |  7.96 | 7.33  |  2 | 12 |
| L3034  |  7.44 | **1.58** |  5 | 12 |
| L3058  | 10.20 | 6.45  | 11 | 12 |
| L3083  |  8.75 | 2.91  |  3 | 12 |
| L3087  | **1.47** | **1.47** |  1 | 12 |
| L3111  |  9.33 | 6.76  | 12 | 12 |
| L3136  |  2.33 | **1.39** |  3 | 12 |
| L3161  | 10.44 | 5.27  | 10 | 12 |
| L3185  | 10.86 | 7.56  | 11 | 12 |
| L4010  |  5.52 | 2.65  | 11 | 12 |
| L4011  | 23.50 | 23.21 |  2 | 12 |
| L4013  |  9.32 | 4.62  |  8 | 12 |

**Aggregate.**
- median `energy_pick` 7.96 Å (<2 Å: 1/15) — reproduces the baseline exactly (deterministic ✓)
- median `ceiling`     6.17 Å (<2 Å: 3/15 → L3034, L3087, L3136)
- found-but-misranked: 2/15 (L3034, L3136: a <2 Å pose exists in the leaders but isn't the energy pick)

## Verdict: SAMPLING-limited

The diagnostic threshold (`found_mis >= max(2, n//4)` → needs ≥4 here) is not met (2/15),
and more decisively the **ceiling itself is poor**: in 12/15 targets not one of the 12
low-energy cluster leaders is within 2 Å of native. The search — with the pocket location
known (retrospective constraint sphere) — is not populating near-native poses as
low-energy basins. → Prioritize **sampling** (Phase 2 floating / Phase 3 conformer sets)
over Outrank (Phase 4).

### Caveat on the measurement
`ceiling` is the best RMSD over the 12 *saved cluster leaders*, not over every pose the MC
visited. So a small part of the gap could be near-native poses that were visited but not
retained as a low-energy leader (lost in clustering / out-ranked within their basin). To
fully separate "never visited" from "visited but not retained," instrument the MC to track
best-RMSD-to-native over **all** accepted poses (retrospective, diagnostic-only). Cheap
follow-up if we want to firm up the verdict before a large Phase-2/3 build.

### Notable
- **L4011** is a gross outlier (23.5 / 23.2 Å) — ligand likely escaping the sphere or a
  prep problem; investigate separately.
- **L3034**: clean "found-but-misranked" (ceiling 1.58, pick 7.44) — a near-native pose
  exists but our energy ranks it 5th. The minority of cases where Outrank *would* help.

## Implication for the roadmap
- Deprioritize **Phase 4 (Outrank)** — only 2/15 targets would benefit.
- Prioritize **Phase 3 (conformer sets)** — engine currently uses a *single* ETKDG
  conformer per start; the openconf bridge (250-conformer pool) is built + verified and
  not yet wired in. Highest-leverage, lowest-build next step.
- **Phase 2 (floating)** — clash-free start + hard rejection; bigger build, do after if the
  conformer-set ceiling still lags.

Re-run: `PYTHONPATH=. python3 diagnose.py manifest_baseline.txt --year 16` (leaders already
on disk under `casp16_ligands_research/out/<T>/leaders/`).
