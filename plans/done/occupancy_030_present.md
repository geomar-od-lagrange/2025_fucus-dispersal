> Implemented 2026-12-07 — [docs/visualisations.md](../../docs/visualisations.md) "Notebook 030", [docs/survival_occupancy.md](../../docs/survival_occupancy.md); 030 paper units rerun (jobs 25151695–25151697, code c558766).

# 030: "present" row label; occupancy-name review nits

Authors 2026-12-07 (final), following
[occupancy_rename.md](occupancy_rename.md): "occupancy" now names the
released-normalised map family of 026/026a/034. 030's top row (% of released
drifters present per hex in a 10-day snapshot bin) is a different quantity
and must not carry that name.

## Steps

1. `notebooks/030_SurvivalHeatmaps.py`: in-figure row label "occupancy" →
   "present"; markdown/comments/printout that name the row quantity say
   "present (% of released)". Internal names (`occ`, `occ_gdfs`,
   `OCC_BOUNDS`) and PNG filenames stay (internal; the 024f store column is
   `occ`). `jupytext --sync`.
2. Rerun only the 030 units the paper uses (`% Source:` in paper/main.tex):
   `surface_stokes`, `bottom`, `bottom_ub49`, r6000 m, ALL, member
   `step_wc0p1_ts3_tcinf_tf1_tw0_b750`, three parallel
   `sbatch scripts/030_SurvivalHeatmaps_job.sh`. Copy the PNGs byte-identically
   to `paper/figures/r5_occupancy_surviving_{,bottom_,bottom_ub49_}ALL.png`;
   update the provenance lines.
3. paper/main.tex: 030 FACTS "occupancy" → "present (% of released)";
   `% [STALE]` above the prose "The occupancy weight counts…" (per-position
   weight, now distinct from the Occupancy map family; author to reword);
   median-age FACTS "the 1st percentile" → "the 1st percentile of share".
4. docs/visualisations.md: 030 row description and the "030's occupancy row
   is a different quantity" sentence.
5. Comment-only nits, no reruns: 026 (share/area floor, sliver mask,
   1st-percentile note; "dilution" → "occupancy" where the quantity is
   meant), 026a, 034 (also :28 "occupancy" for raw counts → particle-time
   weight), 025/026b docstrings "Occupancy is concentrated" →
   "Particle-time is concentrated". `jupytext --sync` each.
6. Build paper, commit main + paper, bump gitlink. Review agent.
