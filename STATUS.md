# STATUS / Session handoff — research_dock

_Last updated: 2026-06-21. Single source of truth for resuming after the reboot._

This session covered two tasks. Task 1 (Ghostty) is fully done. Task 2 (the docking
engine) is the main thread: Phase 1 is complete and validated, a baseline is measured,
the openconf conformer bridge is built, and a search-vs-scoring **diagnostic was mid-run
when we stopped to reboot**.

---

## Task 1 — Ghostty config mirrors Alacritty (DONE)

- Wrote `~/.config/ghostty/config` mirroring the live `~/.config/alacritty/alacritty.toml`:
  `font-family = MesloLGS NF`, `font-size = 18`, `background = #000040`,
  `foreground = #d7d6d2`, `window-decoration = true`. Validated with `ghostty +show-config`.
- The user's `~/.config/ghostty/config.ghostty` is **not** auto-loaded by Ghostty (left
  untouched). The legacy `alacritty.yml` (size 35) is no longer read by Alacritty 0.13+.
- Open item (optional): delete the stray `config.ghostty`, or bump font-size to 35.

---

## Task 2 — research_dock (re-implement the 1997 "Research" docker)

**Goal.** Clean-room re-implementation of the **Research** Monte-Carlo docking program
(Hart, **Ness**, Read, Proteins 1997; PubMed 9485513) to dock the CASP15/16 targets in
`~/data/vaults/casp` and score with that suite's OST pipeline. Ness is the user — his own
historical work.

**Decisions (locked in with the user):**
- Code lives in `~/github/sness23/research2/research_dock/` (package) + `run_casp.py`
  runner that writes to `~/data/vaults/casp/casp{YEAR}_ligands_research/out/<T>/`.
- Phased: working dock first, then layer fidelity.
- Constraint sphere = retrospective (crystal-ligand centroid); blind `--box` later.
- **Next step chosen by user: run the search-vs-scoring diagnostic before Phase 2/3/4.**

### What's built (all on disk, survives reboot)

| File | Purpose |
|---|---|
| `research_dock/ff/params.py` | element vdW radii/well-depths, Coulomb const, clash fraction |
| `research_dock/ff/energy.py` | vectorized inter LJ+Coulomb (neutral groups, cutoff) + intra vdW; **soft-capped repulsion** (`PAIR_ENERGY_CAP`) |
| `research_dock/prep/ligand.py` | SMILES→AddHs→ETKDG, rotatable torsions + moved-atom sets, Gasteiger, vdW |
| `research_dock/prep/receptor.py` | PDB parse, binding-site sphere selection, template charges + neutral-group neutralization |
| `research_dock/pose.py` | Pose=(translation,quaternion,torsions)→coords; Rodrigues torsion rotation |
| `research_dock/constraint.py` | ConstraintSphere (sample/contains/clamp) |
| `research_dock/mc.py` | multi-start simulated annealing (Metropolis, geometric cooling, refine/full) |
| `research_dock/cluster.py` | RMSD leader clustering |
| `research_dock/dock.py` | orchestrator + SDF writer + `write_leaders()` |
| `research_dock/cli.py` | `python3 -m research_dock.cli dock ...` |
| `research_dock/conformers.py` | **openconf bridge** (Phase-3 conformer sets; built, verified, NOT yet wired into MC) |
| `run_casp.py` | dock a CASP target (`--save-leaders N` added) |
| `run_baseline.sh` + `manifest_baseline.txt` | parallel batch runner (15 targets) |
| `diagnose.py` | search-vs-scoring diagnostic (re-uses OST plumbing from `score_docking.py`) |
| `tests/test_smoke.py` | hermetic end-to-end smoke (PASSES) |
| `README.md`, `RESULTS_baseline.md`, `pyproject.toml` | docs + metadata |

### Phase 1 — DONE and validated

- Smoke test passes. L3087 validated end-to-end: **BiSyRMSD 1.47 Å, LDDT_pli 0.76**
  (24 starts × 4000 steps) — near-native, matches the paper's ~1–2 Å.
- **Key bug fixed:** original hard clash-rejection made ligands escape the pocket (E=0);
  switched to soft-capped repulsion so annealing relaxes clashes (the paper uses a floating
  algorithm for this — deferred to Phase 2). Documented in README.

### Baseline — DONE (see `RESULTS_baseline.md`)

15 casp16 single-ligand targets (L1xxx/L3xxx/L4xxx), 24×4000, lowest-energy pose:
- **median BiSyRMSD 7.96 Å, mean 8.51; 1/15 < 2 Å, 2/15 < 5 Å; median LDDT_pli 0.22.**
- Reading: search finds the pocket but lowest-energy ≠ native → scoring is the suspected
  bottleneck (the paper's thesis). The diagnostic below tests this.

### openconf bridge — built + verified (Phase-3 engine, not yet wired in)

- `~/data/vaults/tools/openconf` = Rowan's MIT MC conformer generator, own Py3.12 venv at
  `.../.venv`. `research_dock/conformers.py` shells to it:
  `generate_conformers(smi, preset="docking").to_sdf(...)` → 250 confs in ~1.5 s, loaded
  back with engine RDKit (Hs added per conformer). Verified: 48 confs, 43-atom alignment.
- It's a generator NOT a ranker (bad MMFF ranking by design) — supplies the pool; the
  docking energy ranks. This is the modern stand-in for the paper's "conformer set".

### ✅ DONE — search-vs-scoring diagnostic (verdict: SAMPLING-limited)

Goal was to decide whether the bottleneck is **scoring** (native found but mis-ranked →
build Outrank/Phase 4) or **sampling** (native not found → conformer sets/floating, Phase
2-3). **Completed 2026-06-21.** The leaders re-dock had actually finished before the reboot
(all 15 `out/<T>/leaders/` dirs hold the full 12 leaders, timestamped 14:33), so we ran
`diagnose.py` directly — no re-dock needed.

**Verdict: SAMPLING-limited.** median energy_pick 7.96 Å (reproduces baseline exactly),
median **ceiling 6.17 Å, only 3/15 leader sets contain a <2 Å pose**, found-but-misranked
only 2/15. → The search rarely puts a near-native pose into its top-12 low-energy clusters,
so the bottleneck is sampling, not ranking. **Full table + caveat in `RESULTS_diagnostic.md`.**

Deprioritizes Phase 4 (Outrank). Prioritizes **Phase 3 (conformer sets)** — engine still
uses a single ETKDG conformer per start; the openconf 250-conformer bridge is built+verified
but not yet wired into the MC. Then Phase 2 (floating). L4011 is a gross outlier (23 Å) —
investigate separately.

To re-run the diagnostic (leaders already on disk): `PYTHONPATH=. python3 diagnose.py
manifest_baseline.txt --year 16`. To regenerate leaders from scratch see git history /
`run_casp.py --save-leaders 12 --seed 7`.

### ✅ DONE — Phase 3 conformer sets (wired in + re-diagnosed)

User chose Phase 3 (2026-06-22). Wired the openconf conformer pool into the MC:
- `prep/ligand.py`: `prepare_ligand(..., n_confs, conformer_source)` builds a conformer set
  (openconf primary, RDKit `EmbedMultipleConfs` fallback); topology computed once, shared by
  all conformers. `LigandModel.conformers` + `.conformer(i)`. `n_confs=1` = unchanged Phase-1.
- `pose.py`: `Pose.conf_id` selects the base geometry; `to_coords` uses `ligand.conformer()`.
- `mc.py`: each start pinned to a spread conformer; **conformer-swap move** (`p_conf_swap`,
  default 0.2) jumps to a random conformer + resets torsion offsets. `MCParams.p_conf_swap`.
- `dock.py`/`run_casp.py`/`cli.py`: `--n-confs`, `--conformer-source`, `--p-conf-swap`.
- Smoke test still passes; swap-move + atom-order sanity checks pass.

**Re-diagnosed (32 confs, seed 7, full table in `RESULTS_phase3.md`):** median ceiling
6.17→**5.72 Å**, ceiling<2Å 3→**4/15**, verdict flipped to **SCORING-limited**. Big ceiling
wins on flexible ligands (**L3111 6.76→2.02**, **L3083 2.91→1.63**, L3087 1.47→1.26). But
`energy_pick` slightly worse (7.96→8.58) — broader search also finds low-energy *decoys*
(L3136 pick 2.33→7.25). Net: we now FIND near-native more often but still don't PICK it →
scoring is the binding constraint. Mixed across targets (L1001/L1002/L3161/L4013 ceilings
regressed). L4011 still broken (23 Å).

### ✅ DONE — Phase 4 Outrank (implemented + evaluated; partial win)

Built `research_dock/outrank.py` (OutrankScorer: ΔA_NP buried-nonpolar SASA via `rdFreeSASA`;
heavy-atom geometric H-bonds; buried-unsatisfied polar count; receptor donor/acceptor from PDB
names, ligand via RDKit feature factory) + `eval_outrank.py` (re-ranks saved leaders, OST-scores,
compares energy_pick vs Outrank pick vs ceiling; supports "energy shortlist + Outrank re-rank").
Paper coefficients, unchanged. Full analysis in `RESULTS_phase4.md`.

**Result (partial, mechanistically understood):** median pick 8.58 → 7.06–7.97 Å (shortlist-
dependent); `<2 Å` 1→2/15. **Converts the polar-binder mis-rankings it was built for**
(L3083 8.58→2.25, L3136 7.25→1.68) **but sacrifices the hydrophobic showcase L3087**
(1.26→10.06). Net on CASP16 ≈ wash. **Mechanism:** the `0.02·ΔA_NP` term is ~constant (saturates
in a tight pocket → inert); all of Outrank's signal is `−4·S_hbond + 2.5·N_buried`. So it helps
H-bonders and blindsides hydrophobic binders (native makes 0 H-bonds, a decoy makes a spurious one).

**Two root causes:** (1) the docking ENERGY has no explicit H-bonds / polar H (Phase-1 heavy-atom
neutralized-charge simplification) → Outrank's crude H-bond count is the only discriminator;
(2) ΔA_NP saturates and needs a more discriminating burial/shape term.

### ✅ DONE — Phase 5 physics: explicit H-bond energy term (Option A)

Added a directional, attractive-only H-bond well to the docking energy (`ff/hbond.py`):
ligand explicit donor-H + RDKit-feature acceptors (`prep/ligand.py`), receptor backbone amide
H placed geometrically + donor/acceptor classification by PDB name (`prep/receptor.py`, shared
`hbond_role` now also used by outrank), wired into `Scorer` (`--no-hbond` flag). Smoke test
passes; default on. Full analysis in `RESULTS_phase5_hbond.md`.

**Result — improved SEARCH, did NOT fix RANKING.** Re-docked 32-conf sets + H-bond energy vs
Phase-3 (32-conf, no H-bond): **median ceiling 5.72 → 4.49 Å** (L3006 6.32→**1.74**; L1001/
L1002/L3161/L3185/L4013 better) — the H-bond gradient genuinely pulls the MC toward native.
**But median energy_pick stuck (8.58→8.88) and L3087 regressed 1.26→9.37** (the ~2 kcal well
is too weak to dominate vdW packing yet tips a hydrophobic binder toward a spurious-H-bond
decoy — the same failure as Outrank, now in the energy). Outrank on top still marginal (8.06).

**Decisive conclusion:** 3 phases moved the ceiling 6.17→5.72→4.49 (we now FIND native ≤2.5 Å
for ~6/15) but **ranking is stuck at ~9 Å — the bottleneck is firmly the rescorer**, exactly
the 1997 paper's central finding. Search-energy tweaks raise the ceiling but can't fix ranking.

### ✅ DONE — Phase 5b: gnina CNN rescore (chose option 3; ranking wall cracked)

User chose the modern ML rescorer. gnina v1.3.2 lives at `~/bin/gnina` (RTX 2070 GPU; 12 poses
score in ~5 s). Built `research_dock/rescore.py` (`gnina_rescore` — one `--score_only` call,
parse CNNaffinity/CNNscore/Vina, rank) + `run_casp.py --rescore gnina [--rescore-metric
cnnaffinity]` (ships the gnina pick as best.sdf, falls back to energy if gnina missing) +
`eval_gnina.py`. Full analysis in `RESULTS_phase5_gnina.md`.

**Result — gnina CNNaffinity is the winning ranker.** Re-ranking the H-bond leaders: pick
median BiSyRMSD **8.88 → 6.39 Å**, <2 Å **0→3/15**. Recovered FIVE targets to their search
ceiling: L3006 8.88→1.74, L3034 9.30→1.69, **L3087 9.37→1.55** (fixed the H-bond regression),
L3111 10.25→2.46, L3083 3.03→2.06. CNNscore (8.68) and Vina (9.80) lost to CNNaffinity.

**OFFICIAL SCORECARD (full stack = conformer sets + H-bond energy + gnina rescore) vs baseline:**
median BiSyRMSD 7.96→**6.39**, <2 Å 1→**3/15**, <5 Å 2→**6/15**, median LDDT_pli 0.22→**0.29**,
**high-quality (LDDT_pli>0.5) 2→5/15** (L3006 0.76, L3034 0.73, L3083 0.69, L3087 0.77,
L3111 0.64). `out/lddt_pli/summary.csv` holds the gnina-pick scores. Two compounding gains:
sampling (ceiling 6.17→4.49 via conformer sets + H-bond search) × ranking (8.88→6.39 via gnina).

### ⏳ RESUME HERE — the wall swung back to SAMPLING for the other ~9 targets

gnina can only pick what the search found. Remaining poor targets have poor *ceilings*
(L1001/L1002/L3058/L3161/L3185 6–8 Å; L4011 broken 23 Å). Next levers (sampling/setup, not
ranking): **Phase 2 floating algorithm** (clash-free starts), wider conformer pools, the
**L4011 outlier** (ligand escaping the constraint sphere?), constraint-sphere radius/centering.
Strong milestone — good point to **commit** (Phases 3–5 + 5 RESULTS docs are uncommitted).

---

## Roadmap after the diagnostic

- **Phase 2 — Floating algorithm** (`floating.py`): grid clash score MC-minimized before
  energy MC → restores the paper's clash-free-start + hard-rejection scheme.
- **Phase 3 — Conformer sets** (`conformers.py` already bridged): sample a random openconf
  conformer per MC start (+ conformer-swap moves). Needs pose/mc wiring to carry a base
  conformer index. Then re-baseline.
- **Phase 4 — Outrank** (`outrank.py`): `g = 0.02·ΔA_NP − 4.0·S_hbond + 2.5·N_buried +
  0.7·N_dihedrals + 14.0` (ΔA_NP via `rdFreeSASA`, geometric H-bonds, unsatisfied buried
  donors/acceptors) to re-rank leaders. Directly attacks the scoring bottleneck.
- **Phase 5 — Blind mode + batch:** `--box` from `pocket_finder` DockingBox; compare vs
  gnina/diffdock/etc.

## Environment notes

- Run everything from `~/github/sness23/research2` with `PYTHONPATH=.` (or `pip install -e .`).
- Deps present in system python3: RDKit 2025.09.3 (incl. `rdFreeSASA`), NumPy, SciPy, Biopython.
- OST scorer: `~/anaconda3/envs/ost/bin/ost` (invoked by `score_docking.py` / `diagnose.py`).
- openconf venv: `~/data/vaults/tools/openconf/.venv/bin/python` (env `OPENCONF_PYTHON`).
- Outputs land in `~/data/vaults/casp/casp16_ligands_research/out/` (gitignored, regenerable).
- Parallel runs: pin `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, ~10-way on 16 cores.

## What survives the reboot vs. needs re-running

- **Survives:** all research2 code/docs, the Ghostty config, memory files, the plan file,
  the baseline best-poses + `out/lddt_pli/summary.csv` in the casp vault.
- **Gone (re-run):** `/tmp/*` logs and any detached jobs; possibly-incomplete
  `out/<T>/leaders/` dirs — just re-run the diagnostic block above.
