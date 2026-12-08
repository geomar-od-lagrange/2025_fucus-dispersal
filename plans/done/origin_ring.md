Implemented: see [docs/visualisations.md](../../docs/visualisations.md) "Origin ring".

# Origin ring: the origin subbasin outlined on every per-origin map

Author request (2026-12-08). Maps that show dispersal from a single origin
subbasin outline that origin in magenta, so the eye finds the source. The
approved draft is `tmp_origin_outline/fig22_origin_ring.png` (script
`tmp_origin_outline/draft_fig22.py`, variant `ring`).

## Geometry: built once, in 006

006 already owns the subbasin borders that every map draws, so it also writes
the origin regions. Every consumer reads one file and draws it; no consumer
repeats the geometry.

- Output: `output_root/SubbasinBorders/subbasin_regions.geojson`, one row per
  HELCOM subbasin (`subbasin` name, `subbasin_id`), geometry = the
  **exterior** ring(s) of that subbasin's model water, as lines.
- Recipe, taken from the draft (`origin_ring`, `open_edge`):
  1. Model water = the fine-first union of the wet-cell coastline polygons
     (the same model coast every map draws).
  2. Cut it along the 006 border segments plus Kattegat's Skagerrak edge
     (`OPEN_SEA_SUBBASINS = ["Kattegat"]`; the HELCOM Kattegat boundary,
     simplified 0.002°, clipped to model water, minus the parts within 0.1°
     of another subbasin or the model coast, grown back to the coast).
  3. Give each piece to the HELCOM subbasin it overlaps most (polygons
     simplified 0.002°); a piece needs at least 50 % of its area inside it.
     Skagerrak and the North Sea fall out.
  4. Union each subbasin's pieces; drop pieces under 0.01 deg²; keep each
     polygon's exterior only (no island coasts).
- Do not clip to a map extent in 006; consumers clip.

## Style (one documented override)

`color="magenta"`, `linewidth=0.6`, `zorder=3.7`: over the hexes, the grey
borders (3.5) and the coastline (3.6). Magenta because turbo has no
magenta/purple, so the ring separates from every occupancy class and from the
grey borders and black coast. Constants `origin_ring_lw = 0.6`,
`origin_ring_zorder = 3.7` in each consumer's style cell, beside
`basin_border_lw`.

## Consumers

Every panel that maps one origin subbasin:

- 026a: the overviews (paper Figs 14–22) and the per-origin horizon grids,
  both views (percentage, dilution/occupancy).
- 025: the per-origin-subbasin panel grid.
- 026b: per origin × release year horizon grids.

Not affected: maps pooled over all origins (025 pooled, 026, 027, 029, 030,
033, 034, 036, 037) and the 028/038 matrices.

## Status

Implemented 2026-12-08 for the paper figures only: 006 regions built, ring
code in 025, 026a and 026b. Rerun: the six 026a configurations behind paper
Figs 14–22 (`ALL`, three regimes × production member / unweighted). Every
other 025, 026a and 026b output on disk predates the ring and gets it at its
next run.

## Steps

1. 006: build and write `subbasin_regions.geojson`; rerun 006.
2. 025, 026a, 026b: read it, draw the origin's ring per panel; rerun every
   configuration their job scripts sweep.
3. Docs: docs/visualisations.md (origin ring layer + override rationale),
   AGENTS.md 006 stage line (writes the regions too).
4. Paper: copy the redrawn 026a overviews (Figs 14–22), update their
   `% Source:` provenance lines; captions get a FACTS comment only
   ("origin subbasin outlined in magenta"), no prose edits.
5. Review (Opus high) before any push.
