> Implemented 2026-12-07 — docs/visualisations.md "Occupancy (026, 026a, 034)" (colourbar label in notebooks/026, 026a, 034; paper Figs 4–9, 12, 14–22 redrawn).

# Dilution colourbar: "time-mean occupancy probability"

Authors 2026-12-07 (final): the colourbar of the released-normalised
dilution maps (026, 026a, 034) reads
"time-mean occupancy probability (km⁻²)" instead of
"fraction of released particle-time per km²".

Considered "residence time" wording (co-author); rejected, it hides the
released denominator. The value is unchanged:
Σ weight in hex over ages `[0, T)` / (`N_released` · `T`) / water km² — the
probability that a released particle, observed at a random moment of its
first `T` days, is adrift (not stranded) in that km²; × released biomass = mean biomass per
km² over the window. Stranding and exits lower it (Σ · area ≤ 1).

## Steps

1. Label: `COLUMN_LABEL["dilution"]` in 026, 026a, 034; explanatory
   comments / markdown that name the quantity (026a §intro and §Overview,
   026 column list, 034). Sync `.md` / `.ipynb`.
2. docs/visualisations.md "Occupancy (026, 026a, 034)" introduces the term
   with its definition; export-column description and 026a paragraph follow.
3. The parameter / column name `dilution` stays (internal). 025 and 026b
   keep their own `dilution (% per km² water)` (share of present weight per
   km², a different normalisation) — no clash with the new term.
4. Rerun only the paper's units (sbatch, existing job scripts):
   026 and 026a × {surface_stokes, bottom, bottom_ub49} × {production
   member, unweighted}, season ALL, r6000; 034 ALL unweighted.
5. Copy the regenerated PNGs into `paper/figures/` byte-identical; captions
   and FACTS comments in `paper/main.tex` name the new term; build.
