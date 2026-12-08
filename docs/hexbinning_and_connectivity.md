# Hex-aggregated dispersal store

The key file is shared by every counts/distance file at the same
`hex_radius`. Two aggregations write per-`(regime, year)` partitions:
024 occupancy counts and 024b distance histograms.

```
output_root/HexAggregates/
  HexAgg_key_r<radius>m.parquet         (notebook 024a — once per radius)
  HexAgg_key_r<radius>m.json            ( ditto, sidecar metadata     )
  HexAgg_counts_r<radius>m_<regime>_<year>.parquet
                                        (notebook 024  — once per (regime, year))
  HexAgg_distance_r<radius>m_<regime>_<year>.parquet
                                        (notebook 024b — once per (regime, year))
```

Flat layout deliberately: parallel 024/024b jobs (multiple regimes/years)
write disjoint filenames, so they can't race. Compact, query-friendly
sister of the multi-TB raw zarrs. The counts store is the substrate behind
`notebooks/025_HexHeatmaps.md` (density) and `notebooks/026_TimeHorizonMaps.md`
(density at a selected `age_bin`); the distance store is the substrate
behind `notebooks/027_HexDistanceQuantiles.md`. `notebooks/024c_BuildHexConnectivity.py`
re-aggregates the counts store a third way, into a subbasin→subbasin
connectivity table read by `notebooks/028_SubbasinConnectivityMatrix.py`;
`notebooks/024g_BuildSurvivalConnectivity.py` builds the survival-weighted
counterpart from the 024d sidecar.
Raw zarrs stay the source of truth for per-trajectory diagnostics.

## Counts schema

| column        | meaning                                                          |
|---------------|------------------------------------------------------------------|
| `release_hex` | hex containing the particle's release point; `-1` if land-seeded |
| `release_doy` | release day-of-year of the originating zarr                      |
| `age_bin`     | floor(particle age / `age_bin_days`) — default 10 d, no upper cap|
| `target_hex`  | hex containing the particle position at this obs; `-1` if NaN    |
| `n_obs`       | number of `(trajectory, obs)` pairs in this bin                  |

Dtypes are whatever pandas/dask pick by default (typically `int64`) —
parquet's RLE/dictionary encoding flattens the size cost, and counts
files are tiny next to the trajectory zarrs upstream.

`n_obs` is the residence proxy. For a "first-arrival" alternative,
dedupe `(trajectory_id, target_hex)` at query time against the raw
zarrs. Subbasin is **not** a grouping dim — recover via the key file.

`-1` is `hextraj.INVALID_HEX_ID`, surfaced when lon/lat is NaN — i.e.
land-seeded trajectories (010's `land_seed`, masked to NaN) and any
out-of-domain positions. Preserved on disk so the land-seeded fraction
is queryable (`counts[counts.release_hex == -1].n_obs.sum()`); filter
with `release_hex >= 0` / `target_hex >= 0` at query time when only
valid hexes are wanted.

## Distance schema

One row per `(release_hex, release_doy, distance_bin)`: the distribution
of per-trajectory crow-flies **final displacement** (release point → last
valid position, equirectangular 111 km/deg metric) binned per source hex.

| column         | meaning                                                         |
|----------------|-----------------------------------------------------------------|
| `release_hex`  | hex containing the particle's release point (≥ 0; land dropped) |
| `release_doy`  | release day-of-year of the originating zarr                     |
| `distance_bin` | floor(final displacement / `distance_bin_km`) — default 1 km, no cap |
| `n_traj`       | number of trajectories in this bin                              |

Unlike counts, land-seeded particles are **dropped** here (a displacement
from a land seed is meaningless), so `release_hex` carries no `-1`.

A histogram, not pre-computed quantiles, because histograms are
**additive**: pooling Aug/Sep across years is summing partitions, then
deriving quantiles from the pooled cumulative count (027). Per-year
quantiles cannot be correctly averaged across years. `distance_bin_km` is
the build↔consumer contract (like `hex_radius` / `age_bin_days`); it is
not stored, so 027 must read with the same value.

## Connectivity schema

`notebooks/024c_BuildHexConnectivity.py` re-aggregates the counts store into
a HELCOM subbasin→subbasin **residence** table, one parquet per
`(regime, year)`:

```
output_root/HexAggregates/
  HexAgg_connectivity_r<radius>m_<regime>_<year>.parquet
```

| column            | meaning                                                 |
|-------------------|----------------------------------------------------------|
| `origin_subbasin` | HELCOM subbasin id of `release_hex`; `-1` = unnamed |
| `target_subbasin` | HELCOM subbasin id of `target_hex`; `-1` = unnamed |
| `release_doy`     | release day-of-year of the originating zarr (kept axis)   |
| `age_bin`         | `age_bin` carried over unchanged from counts (kept axis)  |
| `n_obs`           | summed `(trajectory, obs)` particle-timesteps             |

`origin_subbasin`/`target_subbasin` come from the key's `helcom_subbasin`
column via `release_hex`/`target_hex` — each hex maps to exactly **one**
subbasin, so the `groupby` is a pure re-partition of `n_obs`, not a
re-aggregation: no counts row is dropped or duplicated, so the sum is
conserved and checked as the build's validation gate
(`conn["n_obs"].sum() == counts["n_obs"].sum()`). Two distinct unnamed
states fold to the single sentinel `-1` on each side: hexes absent from the
key (land-seed/NaN, `hex_id == -1` in counts) and in-key hexes outside every
named polygon (`helcom_subbasin == -1`, the `_outside` category). Filter with
`>= 0` at read time for named-subbasin-only views, same convention as the
counts store.

Connectivity here means **residence** (particle-time spent in the target
subbasin), not particle flux (a deduped first-arrival count) — the latter
needs trajectory identity, which the counts store has already collapsed, so
it would require a fresh pass over the zarrs rather than a re-partition of
counts.

## Survival-weighted connectivity schema

`notebooks/024g_BuildSurvivalConnectivity.py` is the same origin→target table
with beaching progressively removed: each `(trajectory, obs)` sample is
weighted by the surviving un-beached fraction `S = exp(−A)` at that age, the
rate model of [beaching.md](beaching.md) and
[survival_occupancy.md](survival_occupancy.md). It reduces the `024d`
beaching-forcing sidecar (never the counts store), mapping the hourly `hex`
and the per-trajectory `release_hex` through the key's `helcom_subbasin`
column, and is partitioned per `(regime, year, month, rate-model member)`:

```
output_root/HexAggregates/
  HexAgg_survconn_r<radius>m_<regime>_<year>_mMM_<member>.parquet
```

| column | meaning |
|--------|---------|
| `origin_subbasin` | subbasin of `release_hex`; `-1` = unnamed, as in 024c |
| `target_subbasin` | subbasin of the hourly position; `-1` = unnamed |
| `release_doy` | release day-of-year of the originating zarr |
| `age_bin` | `floor(age_days / age_bin_days)`, within the reduction window `max_age_days` |
| `n_obs` | unweighted particle-timesteps |
| `w_obs` | survival-weighted particle-timesteps (`Σ exp(−A)`) |

`n_obs` is emitted alongside `w_obs` — not read back from 024c — because the
two stores describe **different populations**: the sidecar holds water-seeded
("real") drifters only (024d drops 010's `land_seed` particles), while 024/024c keep land-seeded particles as `-1` sentinel rows.
Carrying both weights over the same rows is what makes 028's weighted vs.
unweighted comparison self-consistent. Build gates: `w_obs <= n_obs`
everywhere, the `n_obs` total equals every `(trajectory, obs)` sample in the
window (nothing dropped — `-1` targets are kept), and age bin 0 holds exactly
`released real drifters × age_bin_days × 24` samples.
Each partition records its window, binning and rate-model point as `df.attrs`
in the parquet metadata (`max_age_days`, `age_bin_days`, `member`, the rate
parameters, `git_sha`, `slurm_job_id`; full list in
[survival_occupancy.md](survival_occupancy.md)).

## Connectivity views (028)

`notebooks/028_SubbasinConnectivityMatrix.py` consumes either store, selected
by its `member` parameter: `""` reads the 024c partitions and plots `n_obs`;
a rate-model tag reads the 024g partitions and plots `w_obs`. It pools the
release years, restricts to one release `season` (DJF/MAM/JJA/SON/ALL — the
contract lives in [visualisations.md](visualisations.md)), drops `-1` rows
from the matrix and reports the dropped fraction. Origins and targets run
west → east (Kattegat … Bothnian Bay) under three-letter subbasin codes; the
CSVs keep the full HELCOM names in that row order. Three views:

- **Raw residence matrix**, log scale (half-decade classes, as below),
  pooled over the reduction window.
- **Row-normalised connectivity** `x / x.sum(axis=1)` — the share of an
  origin's cumulative particle-time spent in each target, one figure per age
  horizon `T`. Cumulative and half-open: ages `< T` days, i.e.
  `age_bin * age_bin_days < T`. Row-normalising is what makes origins
  comparable; raw rows differ by orders of magnitude with release count.
  Discrete 1–2–5 classes per decade over 1e-5 … 1, shared across horizons,
  regimes and members; style in
  [visualisations.md](visualisations.md#notebook-028--subbasin-connectivity-matrices-special-case).
- **Interannual range** — the row-normalised connectivity recomputed per release year,
  reduced to mean / min / max per (origin, target, horizon).

**Stranded column (survival-weighted runs).** `w_obs` counts each hour at
`exp(−A)`, so a weighted row falls short of the unweighted one by
`Σ_hours (1 − exp(−A))`. Since `1 − exp(−A(t))` is the weight stranded by age
`t`, that shortfall over `[0, T)` equals `Σ_deposits weight · (T − age)`. 028
rebuilds it from the [024e beaching store](beaching.md#store-schema) of the
same member (same release years and season; deposit age at the
`beach_age_bin` midpoint; origin = the key's `helcom_subbasin` of
`release_hex`, as in 024g; `-1` origins dropped) and appends it to views 2
and 3 as a last target column `stranded`, so the row denominator is
`Σ w_obs` over named targets + stranded ≈ the origin's unweighted
particle-time. Without it, row-normalising would show shares of the
*surviving* particle-time and hide per-origin beaching loss. The notebook
prints the closure `(Σw_obs + stranded)/Σn_obs − 1` per origin (all targets);
for the production member, 2016–2024, ALL it is −4.8 %…+0.05 % at 30 d and
−0.8 %…+0.01 % at 180 d (10-d deposit-age binning). The 024e partitions must
agree with the 024g ones on window, binning, `output_dt_hours` and the
rate-model point. Unweighted runs carry no stranded column.

Both stores are cut to one window, ages `< max_age_days` (a 028 parameter,
default 180 d; horizons default 30/60/90/180 d): 024g records its own window
in each partition's `df.attrs` and 028 asserts that every pooled partition
agrees on it and on the rate-model point and that it covers `max_age_days`,
while 024c is uncapped (220 d) and is cut — otherwise the weighted and the
unweighted raw matrix would cover different ages.

Exports land under `output_root/Exports/028/` as long-form CSV,
`connectivity_<regime>_<season>_<member-or-unweighted>_T<horizon>d_` +
`{n_obs, share, share_by_year}.csv` (value columns `n_obs`, `share`, and
`share_mean` / `share_min` / `share_max` / `n_years`; the two share files carry `target_subbasin == "stranded"` rows in a
survival-weighted run); figures under
`output_root/Figures/028/` with the same tags in the filename.

## Key file (geoparquet, one row per hex)

| column            | type             | meaning                                        |
|-------------------|------------------|------------------------------------------------|
| `hex_id`          | int32 (PK)       | matches `release_hex` / `target_hex`           |
| `geometry`        | geoparquet       | hex polygon in EPSG:4326                       |
| `area_m2`         | float32          | full hex area (m², EPSG:3035)                  |
| `water_area_m2`   | float32          | wet intersection (m², EPSG:3035)               |
| `mean_depth_m`    | float32          | mean over `H0 > 0` cells inside the hex        |
| `dist_to_coast_m` | float32          | centroid → always-wet coast (m, EPSG:3035)    |
| `fucus_area_m2`   | float32          | intersection with REDLIST `F_vesiculo != 0`    |
| `helcom_subbasin` | int8 (nullable)  | HELCOM level-2 ID, largest overlap + shoreward snap; -1 = outside |

Schema is additive — new attributes mean rebuilding the key with a
bumped version field; counts files don't move.

### Subbasin assignment: largest overlap, extended shoreward

The HELCOM level-2 polygons are a **marine** delineation, digitised
against the coastline, so they stop short of the shore and do not tile
the land. A `centroid within polygon` test therefore fails for exactly
the hexes the study is about: a hex that fronts a basin has its water in
that basin but its centroid on land or in an archipelago gap. The rule
`024a` applies instead, in EPSG:3035 so the areas and the cap are metric:

1. **Largest overlap** — the basin holding the most of the hex polygon.
2. **Shoreward snap** — a hex overlapping no basin takes the nearest
   basin within `subbasin_snap_m` (`subbasin_snap_hex_radii × hex_radius`,
   default one radius), **only if it carries land**
   (`water_area_m2 < area_m2`).

The land test is how the extension is kept landward-only. The HELCOM
outer boundary — Kattegat → Skagerrak, and the whole North Sea side of
the BSH domain — runs through open water, so a hex seaward of it is all
water, fails the test and stays `-1`; a shoreward hex the polygons missed
always holds some of the coast that stopped them. A correct result still
has an `_outside` class: the North Sea and Skagerrak, plus inland hexes.
Considered a plain nearest-polygon snap with no land test; rejected
because it absorbs Skagerrak water that is legitimately not Baltic.

Centroid-within left 39,145 of 43,601 hexes at `-1`, including 1,855 of
the 2,604 hexes that carry BSH coastline (71 % of the domain's coast
length) and 614 of the 1,207 hexes that ever receive stranded weight —
49.2 % of the stranded weight of `step_wc0p1_ts3_tcinf_tf1_tw0` (2000 m band) and
52.0 % of the inert `step_wc0p1_ts3_tcinf`. That is not an outside class,
it is a processing error, and it made every subbasin-level product a
subset of its own population.

## Sidecar metadata

`HexAgg_key_r<radius>m.json` next to the parquet carries:

- `hex_proj` — `projection_name`, `lon_origin`, `lat_origin`,
  `hex_size_meters`. `HexProj(**meta["hex_proj"])` rematerialises
  geometry from any `hex_id`.
- `area_crs` — `"EPSG:3035"`, the projection used for all area columns.
- `subbasin_id_to_name` — int → name lookup for the `helcom_subbasin`
  column. Keys are JSON strings (cast to int on load).
- `subbasin_rule` — `"largest_overlap+shoreward_snap"`, and
  `subbasin_snap_m`, the realised snap cap in metres.

Sidecar instead of parquet schema metadata so the layer that writes
the parquet (`GeoDataFrame.to_parquet`, `dask.dataframe.to_parquet`)
doesn't need to grow custom-metadata plumbing. Counts files carry no
metadata: the filename encodes `hex_radius`, `regime`, `release_year`,
and the projection comes from the matching key file.

## Unified hex grid

Release and target hexes share one `hex_id` space — clicking a hex as
source ("where do particles go?") is the same operation as clicking
it as sink ("where do they come from?"), with `release_hex` and
`target_hex` swapped on a self-join. Considered separate
release/target grids; rejected — id translation kills self-joins.

```python
# Source: where do particles from H go?
counts.query("release_hex == H").groupby("target_hex")["n_obs"].sum()

# Sink: where do particles arriving at H come from?
counts.query("target_hex == H").groupby("release_hex")["n_obs"].sum()
```

## Equal-area projection

Hexes live in Lambert Azimuthal Equal-Area centred on the coarse-grid
BSH bounding box midpoint (computed from H0 at build time). LAEA
keeps hex areas comparable basin-wide; Mercator was rejected (4× area
variation), Geodetic was rejected (hexes wouldn't be hexagons). The
projection lives in the key sidecar — without it `hex_id` values are
opaque, with it geometries are reproducible via `hextraj`.

`hex_radius` is the production parameter; multiple radii come from
papermill sweeps of 024a (key) and 024 (counts).

## Domain coverage

Key hexes = `hp.rectangle_of_hexes(BSH coarse bbox + 1 coarse cell)`.
Sampling H0 grid points directly under-counts because trajectories
use bilinear-interpolated currents and can land in hexes between
points (coastal pockets, coarse-grid periphery). `mean_depth_m` is
attached only where ≥1 wet H0 cell falls inside (fine priority via
`combine_first`), NaN elsewhere — so `hexes with H0` ⊆ `key`.

Out-of-key counts are warned but kept: particles can drift past the
bbox+margin (Stokes, numerical excursion). The build does not abort.

## Coastline merge (fine-precedes-coarse)

`water_area_m2` and `dist_to_coast_m` come from per-hex intersections
with `fine_polys ∪ (coarse_polys \ fine_bbox)`, where `fine_bbox` is
the fine grid's outer cell edge from the same linear fit 004 uses, so the
clipped coarse water abuts the fine polygons exactly (an edge from the
rounded `min ± half step` leaves a 1e-5° gap that is a self-intersection
once projected to EPSG:3035). Coarse is clipped to
coarse-only territory before union, making the two sides spatially
disjoint — fine has sole authority inside its bbox, coarse fills the
rest. A plain `unary_union` would wet pixels fine resolves as land.

## Source data and provenance

Key file derives from:

- BSH H0 statics (`data/bsh_hbmnoku_static/static_file_{fine,coarse}/H0_file_*.nc`)
- BSH wet-cell coastline geojsons under `data/bsh_hbmnoku_static/`
  (produced by `notebooks/004_extract_coastline.py`). Each wet cell spans
  its centre ∓ half the grid step, step and origin from a linear fit over
  all stored centres, so the edges are the NE F-points the 003 c_files and
  005 wall fields carry. The static coordinates are stored rounded to
  1e-4°; a step taken from the first difference (0.0834 for 1/12°, −0.0083
  for −1/120°) drifts the outline off the grid by up to 0.33 coarse and 1.5
  fine cells. 024d's H0 nearest-cell sampler takes the mean step for the
  same reason.
- HELCOM subbasins shapefile (`HELCOM_subbasins_2022_level2.shp`)
- REDLIST_SIS_Macrophytes shapefile (`F_vesiculo != 0`)

`mean_depth_m` filters to `H0 > 0` (see [h0_semantics.md](h0_semantics.md));
fine grid takes priority via `combine_first`, with coarse filling
where fine has no coverage.

Counts files self-identify via filename. Per-zarr provenance lives in
the `release_doy` column, not the metadata: a counts file aggregates
whatever zarrs were on disk at build time, so NESH job failures cause
coverage gaps (visible as missing `release_doy` values) rather than
aborting the build. Same `(release_time, regime)` zarrs from
independent reseeded reruns are summed additively by the groupby.

## Cross-references

- [seeding.md](seeding.md) — release set the `release_hex` derives from.
- [h0_semantics.md](h0_semantics.md) — `mean_depth_m` filter.
- [2d_field_extraction.md](2d_field_extraction.md) — coastline geojsons.
- [visualisations.md](visualisations.md) — notebooks 025–028.
