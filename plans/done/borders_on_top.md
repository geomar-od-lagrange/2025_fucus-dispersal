# Subbasin borders on top and thicker

Implemented: [docs/visualisations.md](../../docs/visualisations.md) "Subbasin borders on every map" (1.1 pt, zorder 3.5 under the coastline at 3.6).

Author decision 2026-12-07: the grey HELCOM subbasin borders guide the eye but
hardly read on the paper maps. In every map figure draw them over all data
layers and thicker.

## Now

Every map notebook (025, 026, 026a, 026b, 027, 029, 030, 033, 034, 036, 037)
draws `output_root/SubbasinBorders/subbasin_borders.geojson` with
`color="0.5"`, `linewidth=basin_border_lw` (0.52) at `zorder=1.5` — over the
hexes (1), under the coastline (2). 033 draws its release-site rings at 3 and
its code labels / key at 4, so the rings sit over the borders; 036 draws its
borders at 2 under its coastline at 3. 036 has no `basin_border_lw` constant.

## Change

- One pair of constants, identical in every map notebook (notebook-local copy):
  `basin_border_lw` (new width, picked below) and `basin_border_zorder = 3.5`.
- z-stack on every map: data layers (hex / cell patches 1, 033 release rings 3)
  < borders 3.5 < coastline 3.6 < in-map text (033 codes / key, 4). Inset
  colorbars are their own axes and unaffected.
- Coastline over the borders: each border ends on the coastline, and a wider
  grey stroke over the 0.5 pt black coast would nick a gap in the coast at
  every landfall. The coastline gets a literal `zorder=3.6`, so the stack
  reads off the call.
- Colour stays `color="0.5"` (the existing documented override, a neutral
  grey that reads neither as coastline nor as a hex fill).

## Width test

`tmp_borders_style/`: run a copy of 026 (surface_stokes, ALL, production
member `step_wc0p1_ts3_tcinf_tf1_tw0_b750`; paper Fig 4) with figure/export
dirs redirected into the tmp dir, at three widths (0.8, 1.1, 1.5 pt), the
new zorder. Judge at ~0.67× print scale (downsample the 2125 px PNG to ~1420
px and view), pick one.

## Rerun

Only the units whose PNGs `paper/main.tex` "% Source:" comments name: 026
(surface_stokes member, bottom_ub49 member, 3 unweighted), 026a (3 regimes ×
member, 3 unweighted), 029 (3), 030 (3), 033, 034, 037 (2 figures). 035 and
038 draw no maps. Parallel sbatch via the existing job scripts. Copy the
regenerated PNGs byte-identically into `paper/figures/` (cmp), no commit in
`paper/`; provenance updates (PNG, job ID, code commit, write time) go to
`tmp_borders_style/provenance_updates.md` for later application to
`paper/main.tex` (another agent is editing it).

## Docs

`docs/visualisations.md` "Subbasin borders on every map": new width, zorder
stack and why.
