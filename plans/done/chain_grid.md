Implemented: see [visualisations.md "Notebook 040"](../../docs/visualisations.md#notebook-040--chain-grid-special-case).

# Chain grid: mean particle density along the friction / stranding chain at T = 180 d

Two figures showing what each model choice does to the 026 map quantity
(code `dilution`, "mean particle density (km⁻²)") at T = 180 d:

- bottom: unweighted → bottom_ub49 unweighted (+ bed friction) →
  bottom_ub49 survival-weighted (+ stranding, production member)
- surface_stokes: unweighted → survival-weighted (+ stranding)

## Where

`notebooks/040_ChainGrid.py` (+ `.md`, `.ipynb`) and
`scripts/040_ChainGrid_job.sh`, modelled on 037. Merit: it is a lightweight
reader of 026's per-horizon exports, the same shape as 037 (reads 026's
median-age exports); a separate stage keeps 026 a per-run notebook that
never reads other runs' outputs. Also a `040` case in the
`025-031_ConsumersAll_job.sh` `WORK_LIST` dispatch, like 037 (off the
matrix: it needs 026 finished for three regimes × two weightings).

## Input

`Exports/026/026_<regime>_<season>_<member|unweighted>_T<h>d.geojson`,
columns `hex_id, weight, percentage, dilution, geometry`. `dilution` is NaN
on zero-water and sliver hexes (026's `dilution_min_water_fraction` mask),
so those stay undrawn; every other hex with weight is drawn, below
`dilution_floor` in the under colour and above `dilution_top` in the over
colour — exactly 026's rendering. A missing file raises.

## Layout

Two figures from one run, one row each at 180 mm, panels left to right:

- `_friction`: bottom unweighted → bottom_ub49 unweighted → bottom_ub49
  with stranding;
- `_stranding`: surface_stokes unweighted → surface_stokes with stranding.

Constrained layout + 026/037's `fit_height` (the page width is fixed, so
the od-cartopy-maps `bbox_inches="tight"` crop, which changes the width,
does not apply; the measured-height loop is the skill's own exception for
exact-size figures). A first version drew one 2 × 3 grid with the surface
row's friction slot empty; the authors chose two figures, cited separately.

Scale: 026's — `BoundaryNorm` on `logspace(dilution_floor, dilution_top)`
at two classes per decade, `turbo` resampled, `extend="both"`, decade tick
labels. One horizontal colourbar per figure. Panel titles name regime +
weighting. 300 dpi.

## Parameters

`data_root, output_root, regimes/steps fixed in code, member, season="ALL",
horizon_days=180, hex_radius=6000, dilution_floor=1e-9, dilution_top=1e-3`,
extent (026's).

## Prints

Per panel: hexes in the file, hexes drawn in the extent, weight share
below floor / above top / undrawn (NaN dilution), max dilution. No Σ weight
ratio across panels: bottom and bottom_ub49 need not hold the same releases,
and the export carries no released total or water area to normalise by.
