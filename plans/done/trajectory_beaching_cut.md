# 039: crop each track at a sampled beaching time

Implemented: see [visualisations.md, "Notebook 039"](../../docs/visualisations.md#notebook-039--trajectory-overview-special-case).

Fig 1 (`039_TrajectoryOverview`) draws 3 000 matched `surface_stokes` /
`bottom_ub49` tracks for the full 180 d. Author decision: crop each track at
a beaching time drawn from the production beaching model, mark the cut with
a dot, so the figure shows where drifters end up rather than where they would
drift if nothing beached.

## Method: inverse-transform sampling of the beaching time

The production rate model (docs/beaching.md, member
`step_wc0p1_ts3_tcinf_tf1_tw0_b750`) gives per trajectory the per-hour
exponent `a(h)` and the running `A(h) = Σ_{h' ≤ h} a(h')`;
`W(h) = exp(−A(h))` is the survival (un-beached) fraction after hour `h`.
For a first-beaching process with that hazard, the beaching time `T*`
has `P(T* > h) = W(h)`. Inverse-transform sampling: draw `u ~ U(0, 1)` and
set `T* = first h with W(h) < u`; since `W` is non-increasing,
`P(T* ≤ h) = P(u > W(h)) = 1 − W(h)`, as required. If `W(h) ≥ u` over the
whole window `[0, 180 d)` the track is never cut and runs to 180 d.
The cut hour is the hour whose step deposits the weight in 024e
(`dep(h) = W(h−1) − W(h)` at `hex(h)`), so the dot sits where 024e books the
beached weight.

The expected cut share over the drawn tracks is `mean(1 − W(180 d))`; the
realised share differs from it by binomial noise (SE ≈ 0.9 points at
p = 0.67, n = 3000). Both are printed next to the pooled beached % at
180 d from `Exports/029/stranded_curve_<regime>_ALL_<member>.csv`.

## Rate logic: copied from 024e

`beaching_exponent` and the member tag construction are copied verbatim from
`024e_BuildBeaching` (notebooks own their utilities); the rate parameters
(`w_c`, `tau_strong_hours`, `tau_calm_days`, `delta`, `trap_flat`,
`trap_wall`, `band_m`, `output_dt_hours`, `max_age_days`) become 039
parameters with 024e's production defaults, and the built tag is asserted
equal to the `member` parameter. Window: half-open `[0, max_age_days·24)` as
024e.

**Validation.** 024e stores per `(release_hex, release_doy)` weights, not
per trajectory. For one picked release date per regime 039 reduces the
*whole* sidecar with the copied function and checks, per `release_hex`, the
residual `Σ W(180 d)` against the matching `beach_hex == -1` rows of the 024e
month partition (`release_doy` = the sidecar's), rel. tol 1e-5; and that the
partition's attrs equal 039's rate parameters. The pooled check above
(expected cut share vs 029's curve) is the population sanity check.

## Sidecar rows ↔ trajectory zarr

`BeachingForcing/<regime>/<year>/<trajectory zarr stem>.zarr` (024d), one per
trajectory zarr, same stem. Its `trajectory` coordinate is the int index into
the source zarr's `trajectory` dim, kept only for real drifters
(`land_seed == 0` and a finite release position), sorted ascending. Its
`obs` axis is hourly from release, the same hours as the trajectory zarr.

- **Eligibility becomes sidecar membership.** A pair is eligible when its
  trajectory index is in the sidecar of every regime — exactly the drifter
  set the beaching stores count. This replaces the separate `land_seed` read
  (the sidecar coordinate already encodes it, plus the finite-start
  condition); 039 no longer opens `land_seed`.
- **Release dates** are those with a trajectory zarr *and* a sidecar in
  every regime; unmatched dates per regime are printed and dropped.
- **Row lookup.** `np.searchsorted(sidecar.trajectory, idx)` gives the
  sidecar rows of the picked indices; an index not found raises (cannot
  happen after the eligibility rule, so no silent drop).
- Sidecar chunks are `(10 000 rows, nobs)` over real-drifter rows, so the
  picks of one 10 000-index trajectory chunk span at most two sidecar
  chunks. Only `w_on`, `dist`, `ff` are read.

## RNG

One `np.random.default_rng(seed)` as now: chunk draws, pair draw, then one
`u` per pair per regime (`rng.random((n_regimes, n_tracks))`), drawn after
the pair pick so the pick is independent of the beaching draw. Seed
printed. Regimes get independent `u` — matched pairs share date and cell,
not the beaching draw.

## Figure

Tracks cut at `T*` (positions `0 … T*`), uncut tracks to 180 d; same
colours C0/C1, `line_lw`, `line_alpha`, 600 dpi. Dot at the `T*` position:
regime colour with a thin black edge (`markersize` ~1.2 pt, edge 0.15 pt),
drawn above both regimes' tracks so the endpoints of the lower regime stay
visible; rings and coastline stay on top. Legend unchanged plus one dot
entry. A track whose position at `T*` is NaN (left the domain first; cannot
beach without being in band, so not expected) is counted and printed.

## Docs

docs/visualisations.md "Notebook 039" (cut rule, dot style override + why),
AGENTS.md 039 stage line, this plan to `plans/done/`.
