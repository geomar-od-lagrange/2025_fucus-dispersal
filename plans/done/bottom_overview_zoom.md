# 026a: zoomed bottom overview panels

Implemented: see [visualisations.md, "Notebook 026a"](../../docs/visualisations.md#notebook-026a--per-origin-subbasin-special-case), "Overview zoom".

Bottom clouds stay near their origin; their overview panels zoom to the area
reached, the surface overviews keep the shared extent.

## Extent rule (per overview panel)

- Bounding box, in the plot frame (lon/lat, x scaled by cos of the panel's
  mid-latitude), of every hex with mean particle density ≥ `dilution_floor`
  plus the origin's ring.
- Grown by `overview_zoom_margin_km` on each side.
- Padded symmetrically to the shared extent's aspect, so the 4 × 4 grid
  stays regular and the figure has the surface overview's panel shape.
- Shifted inside the shared extent; one that cannot fit is the shared extent.

Considered: the union of the whole touched subbasins (key `helcom_subbasin`).
Rejected: stray hexes (1–3 hexes, < 0.01 % of particle-time) pull in big
subbasins such as Bornholm Basin, and panels reach 85 % of the Baltic.

## Parameter

`overview_zoom_margin_km = 0.0` (primitive). 0: shared extent (unchanged).
Above 0: zoom with that margin plus a scale bar (overview panels only).

## Scale bar

Each panel has its own scale. `AnchoredSizeBar`, 100 km (50 km on panels
under 400 km wide), no frame, small text, in the emptier lower corner: the
corner box (35 % × 12 % of the panel) with less drawn-hex area plus buffered
coast and border length. Considered: a Baltic locator inset with the zoom
box; rejected, it competes with the ring and data at 45 mm panel width.

## Jobs

- `scripts/026a_OriginSubbasinTimeHorizonMaps_job.sh`: optional 6th
  argument, default 0.
- `scripts/submit_land_seed_rerun.sh` stage O: 25 for `bottom*`, 0 for
  surface (future runs; job 25160588 was submitted without it).
