# Fig 3: season × release-year swarms (035 `layout = "seasons"`)

Implemented: [docs/visualisations.md](../../docs/visualisations.md) "Notebook 035" (season figure: swarms, line-drawn season markers, 180 × 240 mm; unplaced points accepted by the authors).

Author decision 2026-12-07 (final). Scope: 035 `layout = "seasons"` only
(paper Fig 3, `r4_r1_seasons.png`). The `regimes` layout (Fig 2) is a
separate code branch and must stay byte-identical.

## Change

- Replace the 3×2 line grid with two stacked panels: (a) stranded % of
  released vs age, (b) √area holding `q` (km) vs horizon T.
- Categorical x at checkpoints 10, 30, 60, 90, 120, 150, 180 d (new primitive
  parameter `checkpoints_csv`); a checkpoint missing from an export raises.
- One merged `seaborn.swarmplot` per checkpoint (`dodge=False`), hue = regime
  (default cycle by position in `regimes_csv`), one point per regime ×
  season × release year: (a) from 029's
  `Exports/029/stranded_curve_by_year_<regime>_<season>_<member>.csv`, (b) from
  026's per-year area rows (`scope` ≠ `pooled`).
- Season by line-drawn marker after the swarm layout: draw the figure once
  (seaborn places swarms at draw time), read every collection's offsets, map
  each point back to its row (offsets keep `y`; match by regime colour and
  exact `y` within the checkpoint, assert each row matched once), hide the
  seaborn collections and redraw one `ax.scatter` per (regime, season) with
  `MarkerStyle(m, fillstyle="none")`: DJF `x`, MAM `+`, JJA `o`, SON `^` — one
  default stroke width for all.
- Marker size 4.5 pt (`size=4.5`, `s = 4.5²`), `warn_thresh=0` so every swarm
  with unplaced points warns; the warnings are captured and printed.
- Page 180 mm wide; height grown from 210 mm (draft) until at most one swarm
  has unplaced points (cap ~240 mm). Never shrink markers below 4.5 pt.
- Legends above the panels: regime row (`fig.legend`, outside upper center),
  season row (panel (a) legend anchored above its top edge).
- y: (a) from 0, (b) from 250 km, top at a round value above the max.
- Panel letters (a), (b) top right inside, as in the regimes figure.
- seaborn from conda-forge in `pixi.toml` (done, c4fb57c).

## Follow-through

- 035 .py → sync .md/.ipynb; header (now reads 029's per-year CSVs for the
  seasons layout), the season-figure markdown cell.
- docs/visualisations.md 035 section: season figure description, the
  marker / size / page-height / neutral legend-colour overrides and why, the
  y-axis start at 250 km; table line 30 summary if needed.
- docs/job_scripts.md 035 row: seasons layout also reads 029's per-year
  export (029 must have written it). Job script comment likewise.
- Rerun `035 ALL 6000 <member> seasons` and `regimes` via sbatch; `cmp` Fig 2.
- paper: copy PNG, `% Source:` line, FACTS for Fig 3, caption panel encoding;
  `\todo{}` at printed text that refers to the old row layout (none found by
  grep: Fig 3 is only referenced by its label).

## Status (2026-12-07): the placement target cannot be met — accepted

Implemented in 035 (seasons layout) at 4.5 pt and 180 × 240 mm. The
"at most one swarm with unplaced points" target is out of reach by page
height alone (`warn_thresh=0`, counted per swarm of 108 points,
`tmp_fig23_drafts/height_search.py`):

| page height | swarms with unplaced points | worst swarm |
|---|---|---|
| 210 mm | 9 | stranded 10 d, 41.7 % |
| 240 mm | 8 | stranded 10 d, 38.9 % |
| 270 mm | 7 | stranded 10 d, 34.3 % |
| 300 mm | 6 | stranded 10 d, 29.6 % |
| 400 mm | 3 | stranded 10 d, 22.2 % |

Cause: 72 of the 10 d stranding swarm's points (bottom, bed-friction) lie
within a few % of zero on a 0–90 % axis. Paper Fig 3 not replaced; author
decision needed (e.g. log or broken y for (a), drop 10 d, accept the
crowding, smaller markers). Authors (2026-12-07): accept the crowding,
ship 240 mm (job 25152245, code af0bbd7).
