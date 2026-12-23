# Phase-1 baseline — casp16, 15 single-ligand targets

Run: `./run_baseline.sh manifest_baseline.txt 10 24 4000` (24 starts × 4000 MC
steps, seed 7, lowest-energy pose), scored with the suite's OST pipeline
(`score_docking.py`). Constraint sphere centered on the crystal-ligand centroid.

| target | BiSyRMSD (Å) | LDDT_pli | protein |
|---|---|---|---|
| L3087 | 1.47 | 0.76 | Autotaxin |
| L3136 | 2.33 | 0.66 | Autotaxin |
| L4010 | 5.52 | 0.26 | Mpro |
| L1002 | 6.51 | 0.26 | Chymase |
| L1003 | 6.56 | 0.22 | Chymase |
| L3034 | 7.44 | 0.25 | Autotaxin |
| L1001 | 7.47 | 0.18 | Chymase |
| L3006 | 7.96 | 0.21 | Autotaxin |
| L3083 | 8.75 | 0.30 | Autotaxin |
| L4013 | 9.32 | 0.15 | Mpro |
| L3111 | 9.33 | 0.11 | Autotaxin |
| L3058 | 10.20 | 0.11 | Autotaxin |
| L3161 | 10.44 | 0.29 | Autotaxin |
| L3185 | 10.86 | 0.19 | Autotaxin |
| L4011 | 23.50 | 0.00 | Mpro (outlier) |

**Distribution:** median BiSyRMSD 7.96 Å, mean 8.51 Å; **1/15 < 2 Å**, 2/15 < 5 Å;
median LDDT_pli 0.22.

## Reading

- The engine reliably *finds the pocket and packs a contacting, clash-free pose*
  (the search works — see L3087/L3136), but the **lowest-energy pose is usually
  not native**. This is the paper's own conclusion: search is largely solved;
  **scoring is the hard part**.
- The Phase-1 energy is deliberately rough: heavy-atom-only protein charges, a
  single ETKDG conformer per start, and lowest-energy ranking with no Outrank.
- L4011 (23.5 Å) is an outlier worth a look (ligand size / multiple reference
  copies skewing the constraint center).

## What should move the number (next phases)

1. **Conformer sets (Phase 3)** — replace the single ETKDG conformer with an
   openconf `docking` ensemble (already bridged in `research_dock/conformers.py`;
   250 confs in ~1.5 s). Better torsional coverage → native basin sampled more often.
2. **Outrank (Phase 4)** — re-rank cluster leaders by the paper's free-energy-like
   score instead of raw energy. Directly targets the scoring problem above.
3. **Floating algorithm (Phase 2)** — clash-free starts → cleaner low-energy basins.

## Diagnostic to run next

Save *all* cluster leaders per target and report best-RMSD-among-leaders
(search-quality ceiling) vs. best-by-energy (what ranking actually picks). If the
native pose is frequently among the leaders but not ranked #1, that confirms
scoring — not sampling — is the bottleneck and prioritizes Outrank.
