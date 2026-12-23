# Phase 4 — Outrank rescorer: results

_Run 2026-06-22. Re-ranks the saved conformer-set leaders (Phase 3, 32 confs) with the
Outrank free-energy-like function; no re-docking. Each leader OST-scored for BiSyRMSD
(`eval_outrank.py`)._

    g = 0.02·ΔA_NP − 4.0·S_hbond + 2.5·N_buried + 0.7·N_dihedrals + 14.0   (lower = better)

`research_dock/outrank.py`: ΔA_NP = nonpolar SASA buried on binding (bound − free, via
`rdFreeSASA`); S_hbond = heavy-atom geometric ligand–receptor H-bonds (≤3.5 Å, complementary
donor/acceptor); N_buried = ligand polar atoms buried (bound SASA < 2 Å²) and not H-bonded;
N_dihedrals from RDKit. Receptor donor/acceptor from PDB atom names; ligand via RDKit's
feature factory. Coefficients are the paper's, unchanged.

## Pick strategy: energy proposes a shortlist, Outrank re-ranks within it

`or_topN` = Outrank picks the lowest-g leader among the N lowest-*energy* leaders
(`or_all` = no restriction).

| target | energy | or_all | or_top6 | or_top4 | or_top3 | ceiling |
|--------|-------:|-------:|--------:|--------:|--------:|--------:|
| L1001  |  8.15 |  8.46 |  9.21 |  9.21 |  8.15 | 7.42 |
| L1002  |  9.33 |  7.97 |  7.97 |  7.97 |  7.97 | 7.65 |
| L1003  |  7.06 |  7.68 |  7.06 |  7.06 |  7.06 | 5.62 |
| L3006  |  8.88 |  9.64 | 10.17 | 10.17 | 10.17 | 6.32 |
| L3034  |  5.33 |  7.99 | **1.76** |  8.13 |  5.33 | 1.72 |
| L3058  |  9.48 | 10.77 | 10.77 |  6.94 |  6.94 | 6.08 |
| L3083  |  8.58 | **2.25** | **2.25** | **2.25** | **2.25** | 1.63 |
| L3087  |  **1.26** |  9.16 | 10.06 | 10.06 | 10.06 | 1.26 |
| L3111  | 10.38 |  7.95 |  5.41 |  5.41 |  5.41 | 2.02 |
| L3136  |  7.25 | **1.68** | **1.68** | **1.68** | 1.86 | 1.68 |
| L3161  | 10.25 | 11.83 | 11.83 | 10.25 | 10.25 | 8.34 |
| L3185  | 12.04 | 11.18 | 11.18 | 11.18 | 11.18 | 7.35 |
| L4010  |  3.98 |  3.06 |  6.71 |  6.71 |  6.98 | 3.06 |
| L4011  | 24.73 | 25.36 | 24.73 | 24.73 | 24.73 | 23.46 |
| L4013  |  5.72 |  5.86 |  5.86 |  5.72 |  5.72 | 5.72 |
| **median** | **8.58** | 7.99 | 7.97 | 7.97 | **7.06** | 5.72 |
| **<2 Å** | 1/15 | 1/15 | **2/15** | 1/15 | 1/15 | 4/15 |

## Mechanism (term breakdown)

The `0.02·ΔA_NP` term is **nearly constant** (~−8 to −10 kcal) across every leader — all
poses bury similar nonpolar area inside the same tight pocket, so it **does not
discriminate**. Outrank's entire signal comes from **−4·S_hbond + 2.5·N_buried**: the pose
that makes the most H-bonds and buries the fewest unsatisfied polar atoms wins.

- **Where it works (its design goal):** L3083 (8.58→2.25) and L3136 (7.25→1.68) are exactly
  the diagnostic's "found-but-misranked" targets — the near-native pose makes 2–3 H-bonds
  (L3136 rank04: 3 H-bonds → g=−0.88, clear winner) and Outrank correctly selects it.
- **Where it fails:** **L3087 (1.26→10.06)** is a hydrophobic binder — its native pose makes
  **0 H-bonds**, so a higher-energy decoy that makes 1 spurious H-bond (or buries one fewer
  polar atom) wins. The energy-shortlist can't rescue it: rank 2–3 are themselves 10 Å
  decoys, so even `or_top3` picks wrong.

## Verdict

Partial, mechanistically-understood success — **not a clean win**:
- Median pick improves (8.58 → 7.06–7.97 depending on shortlist), and Outrank **converts the
  two polar-binder mis-rankings it was built for** (L3083, L3136).
- But the `<2 Å` count barely moves (1 → 2) and it **sacrifices the showcase hydrophobic
  target L3087** (1.26 → 10 Å). Net on CASP16 it's roughly a wash.

**Two root causes, both actionable:**
1. **The docking energy has no explicit H-bonds / polar hydrogens** (the Phase-1
   heavy-atom-only, neutralized-charge simplification). So neither the energy nor ΔA_NP
   ranks polar contacts — Outrank's crude H-bond *count* is the only discriminator, and it
   is blind to hydrophobic binders. Adding polar H + an explicit H-bond/electrostatic term
   to the energy itself is the higher-physics-leverage fix.
2. **ΔA_NP saturates** in a tight pocket (every pose buries ~the same area). A more
   discriminating burial term (per-contact, or buried *fraction*, or shape complementarity)
   would give Outrank a non-H-bond signal and protect hydrophobic binders.

## Options from here

- **(A) Strengthen the physics** — add polar H to the receptor + an explicit H-bond term to
  the docking energy (revisits the Phase-1 charge simplification). Attacks both root causes
  at the source; benefits the energy ranking *and* Outrank.
- **(B) Calibrate Outrank** — refit the 5 coefficients (and/or fix ΔA_NP) to this set.
  Fast proof-of-concept but overfits 15 targets.
- **(C) Hybrid/consensus** — keep energy as primary, use Outrank only to break ties or when
  it has clear H-bond signal; never override a confident energy pick (protects L3087).
- **(D) Bank Outrank as one signal and move on** to Phase 2 (floating) or Phase 5
  (blind mode + comparison vs gnina/diffdock).

Re-run: `python3 eval_outrank.py manifest_baseline.txt --year 16` (leaders already on disk).
