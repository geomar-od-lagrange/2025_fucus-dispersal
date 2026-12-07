# Per-release-year stranded curve export (029)

Implemented: [docs/visualisations.md](../../docs/visualisations.md) "Notebook 029", stranded-share curve bullet (`stranded_curve_by_year_*.csv`).

Fig 3 draft (stranded % vs age | √area holding 90 % vs horizon, merged
swarms, colour = regime) has season × release-year points in the √area panel
(026's `026_areas_*.csv` carries one row per horizon × `scope`, scope =
`pooled` or a release year) but only one point per season in the stranded %
panel: 029's `stranded_curve_<regime>_<season>_<member>.csv` carries the pooled
value plus `stranded_pct_year_min` / `_year_max` only.

## Change

- 029 already builds `curve_per_year` (one column per `release_year`, same
  `beached_fraction_curve` reduction restricted to that year) for the min/max.
  Export it long-form next to the existing CSV:
  `Exports/029/stranded_curve_by_year_<regime>_<season>_<member>.csv`,
  `#` provenance lines, columns `age_days, release_year, stranded_pct`, one row
  per (age, release year). Long form because that is how 026's area CSV
  carries its per-year rows, and a swarm/hue plot reads it without a melt.
  A separate file (not extra columns on the existing one) because the
  existing CSV is consumed by 032/035 and must stay byte-identical.
  The pooled row stays in the existing CSV only; no duplicate here.
- Docs: docs/visualisations.md 029 section + docs/job_scripts.md exports list.

## Run

029 for surface_stokes, bottom, bottom_ub49 × ALL/DJF/MAM/JJA/SON, r6000,
member `step_wc0p1_ts3_tcinf_tf1_tw0_b750`, one sbatch per unit with
`scripts/029_BeachingMaps_job.sh`. Check: existing CSVs byte-identical
(season PNGs may differ only via the a6de7c8 border change).

## Verify

Per-year values: min/max over years equal `stranded_pct_year_min/max`, pooled
value inside the range. Then redraw Fig 3 draft in `tmp_fig23_drafts/`.
