# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: tags,-all
#     formats: py:percent,md,ipynb
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.1
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Time-horizon relative-density maps
#
# Hex relative-density maps at successive elapsed-time horizons (e.g. 30,
# 60, 90, 180 days), showing how the dispersal cloud spreads and thins
# over time, the median particle age per hex over the whole window, and
# the water area that holds a given share of the cloud at
# every age-bin edge (a dense series for 035). One regime and one release
# season per run, pooled over the `release_years` range; no trajectory zarrs,
# no Dask cluster.
#
# Two stores feed this, selected by the `member` parameter, and the value
# read from either is called `weight` from then on:
#
# | `member` | store | `weight` |
# |---|---|---|
# | `""` | 024 counts (`HexAgg_counts_*`) | `n_obs`, every sample counts 1 |
# | rate-model tag | 024f survocc (`HexAgg_survocc_*_<member>`) | `surv`, each sample weighted by its un-beached fraction `exp(−A)` |
#
# A horizon `T` is **cumulative**: every `age_bin` whose window starts
# before `T`, i.e. elapsed time in `[0, T)`. The map is therefore the
# particle-time the cloud has accumulated by `T`, not a 10-day snapshot at
# `T`.
#
# Two views per horizon:
#
# - `percentage` — 100 · weight(hex) / Σ weight, normalised **per horizon**
#   over the particle-time still mapped, so each panel shows the shape of
#   the cloud present. Linear colour scale, one per figure.
# - occupancy (code: `dilution`) — weight(hex) / released particle-time /
#   water area (km², `water_area_m2` from the 024a key), labelled **time-mean
#   occupancy probability** (km⁻²): the **released** particle-time over `[0, T)` is
#   `N_released · T`, so the value is the probability that a released
#   particle, observed at a random moment of its first `T` days, is adrift
#   (not stranded) in that km² of water. A transfer function — multiplied by a site's released biomass it gives
#   the time-mean biomass per km² over `[0, T)` — so stranding loss (survival weights) and domain
#   exits lower it instead of being normalised away, and Σ dilution · area
#   ≤ 1. The fixed log scale shared by every occupancy figure of the
#   pipeline (`dilution_floor` to `dilution_top`, two classes per decade).

# %%
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.ticker import FuncFormatter
from shapely.geometry import box
from shapely.ops import unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the data twin (BSH static H0, wet-cell coastline).
data_root = "../data"
# Read root of the hex-aggregate store; write root for figures and exports.
output_root = "../output"
# Which regime's partitions to read; one regime per run.
regime = "surface_stokes"
# Rate-model member tag. "" reads the unweighted 024 counts store (n_obs);
# any other string reads the 024f survocc store for that member and maps its
# survival-weighted `surv`. Opaque — never parsed.
member = ""
# Release season: DJF, MAM, JJA, SON or ALL (every month).
season = "ALL"
# Release years pooled: "first-last" (inclusive) or one year ("2019").
# Partitions of other years stay on disk unopened (2025 is partial).
release_years = "2016-2024"
# Hex radius of the store (built by 024a/024). Must match the files on disk.
hex_radius = 6000
# Age-bin granularity of the store (must match 024 / 024f). Horizons must
# be whole multiples of this.
age_bin_days = 10
# Reduction window (days): only ages in [0, max_age_days) are read. Cuts the
# uncapped counts store to the window 024f was built with, so weighted and
# unweighted maps cover the same ages. A multiple of age_bin_days.
max_age_days = 180
# Elapsed-time horizons to map, in days. Each must be a multiple of
# age_bin_days and ≤ max_age_days.
time_horizons_days_csv = "30,60,90,180"
# Horizons of the area table (Exports/026/026_areas_*.csv), in days: same
# rules as the map horizons. "" = every age-bin edge up to max_age_days
# (10, 20, ..., 180 at the defaults), the dense series 035 plots.
area_horizons_days_csv = ""
# Shares of the weight whose smallest holding water area is reported per
# horizon (comma-separated, each in (0, 1]). 0.9 only: the 0.5 area is set by
# particles stalling in a few coastal hexes (docs/visualisations.md).
area_quantiles_csv = "0.9"

# Occupancy maps leave a hex blank (NaN `dilution`) when less than this
# fraction of its area is water: a sliver's tiny water area turns a few
# samples into an occupancy decades above its neighbours
# (docs/visualisations.md). Its percentage, and every non-occupancy product,
# keep it.
dilution_min_water_fraction = 0.1

# Floor and top of the occupancy colour scale, time-mean occupancy
# probability (km⁻²), whole decades. The same in every occupancy figure
# (026, 026a, 034): the authors' fixed scale, two classes per decade
# (docs/visualisations.md). Every hex with weight is drawn: values below the
# floor take the under colour, values above the top the over colour; white is
# "no particles", or a hex below `dilution_min_water_fraction` water.
dilution_floor = 1e-9
dilution_top = 1e-3

# Map extent (degrees), one for every map of the pipeline: the Baltic with
# the Belt Sea and Kattegat, North Sea cropped (docs/visualisations.md). Set
# all four to 0 to fall back to the key's full bounds.
extent_lon_min = 9.0
extent_lon_max = 30.7
extent_lat_min = 53.0
extent_lat_max = 66.0

# %% [markdown]
# # Parse parameters
#
# `SEASON_MONTHS` lives here rather than in the parameters cell because
# papermill only injects primitives; `season` selects one entry.

# %%
SEASON_MONTHS = {
    "DJF": [12, 1, 2],
    "MAM": [3, 4, 5],
    "JJA": [6, 7, 8],
    "SON": [9, 10, 11],
    "ALL": list(range(1, 13)),
}
if season not in SEASON_MONTHS:
    raise ValueError(f"season {season!r} not one of {sorted(SEASON_MONTHS)}")
season_months = SEASON_MONTHS[season]
# `release_years` is "first-last" (inclusive) or a single year.
first_year, _, last_year = release_years.partition("-")
analysis_years = range(int(first_year), int(last_year or first_year) + 1)
assert len(analysis_years), f"release_years {release_years!r} is an empty range"
print(f"release years in the analysis: {analysis_years[0]}–{analysis_years[-1]}")

output_root = Path(output_root)
borders_path = output_root / "SubbasinBorders" / "subbasin_borders.geojson"
data_root = Path(data_root)
store_root = output_root / "HexAggregates"
time_horizons_days = [int(x) for x in time_horizons_days_csv.split(",") if x]
area_horizons_days = [int(x) for x in area_horizons_days_csv.split(",") if x] or list(
    range(age_bin_days, max_age_days + 1, age_bin_days)
)
assert max_age_days % age_bin_days == 0, (
    f"max_age_days {max_age_days} d is not a multiple of age_bin_days {age_bin_days} d"
)
for h in [*time_horizons_days, *area_horizons_days]:
    assert h > 0, f"horizon {h} d holds no age bin"
    assert h % age_bin_days == 0, (
        f"horizon {h} d is not a multiple of age_bin_days {age_bin_days} d; "
        f"it would cut a bin in half"
    )
    assert h <= max_age_days, f"horizon {h} d is past max_age_days {max_age_days} d"
n_age_bins = max_age_days // age_bin_days
area_quantiles = [float(x) for x in area_quantiles_csv.split(",") if x]

member_tag = member or "unweighted"
# Plain-language figure label: regime and weighting in the figure itself,
# no run keys (docs/visualisations.md "Labels in the figure").
REGIME_LABELS = {
    "surface": "surface",
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}
figure_label = f"{REGIME_LABELS.get(regime, regime)}, {'with' if member else 'without'} stranding"
print(f"regime={regime}, season={season}, member={member_tag}, window [0, {max_age_days}) d")

# Print-ready output: every saved figure is one full text-width (180 mm)
# page-width figure at 300 dpi, so panels land in the manuscript at their
# final size (rationale in docs/visualisations.md).
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_DPI = 300
# Subbasin borders, the same stroke on every map of the pipeline
# (docs/visualisations.md): wide enough to read at print size, drawn over
# every data layer (hexes, cells, release rings) and under the coastline
# (zorder 3.6) each border ends on.
basin_border_lw = 1.1
basin_border_zorder = 3.5

# Shared occupancy scale: two classes per decade from `dilution_floor` up to
# `dilution_top`. The physical bound is 1 per km² (all of the released
# particle-time in one km² of water); the scale stops where the data do
# (docs/visualisations.md).
DILUTION_CLASSES_PER_DECADE = 2
for bound in (dilution_floor, dilution_top):
    assert np.isclose(np.log10(bound), round(np.log10(bound))), f"{bound} is not a whole decade"
dilution_bounds = np.logspace(
    np.log10(dilution_floor), np.log10(dilution_top),
    round(DILUTION_CLASSES_PER_DECADE * np.log10(dilution_top / dilution_floor)) + 1,
)
# turbo, not the default colormap (docs/visualisations.md): occupancy is
# multiplied by a per-site released biomass downstream, so it has to read in
# absolute terms over many decades — one high-contrast colour per half
# decade. Every hex with weight is drawn (masking sub-floor hexes made
# material look as if it vanished): below the floor in the under colour, above
# the top in the over colour — the lowest and highest class colours, shown as
# the colorbar's extend="both" triangles. White is "no particles", or a
# zero-water or sliver hex (below `dilution_min_water_fraction`).
dilution_cmap = plt.get_cmap("turbo").resampled(len(dilution_bounds) - 1)
dilution_norm = BoundaryNorm(dilution_bounds, dilution_cmap.N)
# Tick labels on the whole decades only; the half-decade edges stay unlabelled.
decade_format = FuncFormatter(
    lambda x, _: f"$10^{{{round(np.log10(x))}}}$"
    if np.isclose(np.log10(x), round(np.log10(x))) else ""
)
print(
    f"dilution scale: {dilution_floor:g}–{dilution_top:g} km⁻² time-mean occupancy probability, "
    f"{dilution_cmap.N} classes"
)

figure_dir = output_root / "Figures" / "026"
figure_dir.mkdir(parents=True, exist_ok=True)
export_dir = output_root / "Exports" / "026"
export_dir.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# # Read key + pool the store across years
#
# Layout: flat files under ``output_root/HexAggregates/`` — the key
# ``HexAgg_key_r<radius>m.parquet``, the counts partitions
# ``HexAgg_counts_r<radius>m_<regime>_<year>.parquet`` (one per release
# year) and the survocc partitions
# ``HexAgg_survocc_r<radius>m_<regime>_<year>[_mMM]_<member>.parquet`` (one
# per release month, or one per year when 024f ran with
# `release_month = 0`). Every partition is read and reduced immediately to
# per-`(release_year, age_bin, target_hex)` sums — a counts partition is
# O(10^8) rows, the reduction O(10^5). The season's release days and the
# age window are pushed into the parquet read as filters; the doy set is
# built per partition year so the month↔doy mapping is leap-correct, and a
# monthly survocc partition outside the season is not opened at all.
#
# Sentinels: `target_hex = -1` (no in-key position — the drifter left the
# BSH domain) in both stores, plus `release_hex = -1` (land-seeded
# particles) in the counts store; 024f holds water-seeded drifters only.
# Those rows carry no geometry and are excluded from the maps — numerator
# *and* normalisation denominator — and their share is reported.

# %%
key_path = store_root / f"HexAgg_key_r{hex_radius}m.parquet"
key = gpd.read_parquet(key_path)

# The glob is loose and the regex selects: it pins exactly four year digits
# after the regime (so `surface` does not also take `surface_stokes_*`) and,
# for a member, the whole tag after the optional month.
if member:
    store_glob = f"HexAgg_survocc_r{hex_radius}m_{regime}_*_{member}.parquet"
    part_re = re.compile(
        rf"HexAgg_survocc_r{hex_radius}m_{regime}_(?P<year>\d{{4}})(?:_m(?P<month>\d{{2}}))?"
        rf"_{re.escape(member)}\.parquet$"
    )
else:
    store_glob = f"HexAgg_counts_r{hex_radius}m_{regime}_*.parquet"
    part_re = re.compile(rf"HexAgg_counts_r{hex_radius}m_{regime}_(?P<year>\d{{4}})\.parquet$")

partitions = []
years_not_read = set()
for f in sorted(store_root.glob(store_glob)):
    m = part_re.search(f.name)
    if m is None:
        continue
    if int(m["year"]) not in analysis_years:
        years_not_read.add(int(m["year"]))
        continue
    month = m.groupdict().get("month")
    partitions.append((f, int(m["year"]), None if month is None else int(month)))
if years_not_read:
    print(f"on disk but outside release_years, not read: {sorted(years_not_read)}")
if not partitions:
    raise FileNotFoundError(
        f"no partitions matching {store_glob!r} for release years {release_years} "
        f"at {store_root} — "
        + ("run 024f." if member else "run 024.")
    )
partition_years = sorted({year for _, year, _ in partitions})
# A whole-year partition next to monthly ones of the same year covers the
# same releases twice.
mixed = sorted(
    year for f, year, month in partitions
    if month is None and sum(y == year for _, y, _ in partitions) > 1
)
if mixed:
    raise ValueError(f"years {mixed} carry both a whole-year and monthly partitions")

parts = []
store_attrs = []
weight_raw = 0.0
weight_sentinel = 0.0
# Released particle-time per age bin: every released water-seeded drifter
# contributes one sample per output step to age bin 0, sentinel rows
# included (024f's exact denominator, docs/survival_occupancy.md; the counts
# store holds the same identity over `release_hex ≥ 0`). Horizon T then
# releases this times T / age_bin_days.
released_per_bin = 0.0
for f, year, month in partitions:
    if month is not None and month not in season_months:
        continue
    days = pd.date_range(f"{year}-01-01", f"{year}-12-31")
    season_doys = set(days[days.month.isin(season_months)].dayofyear.tolist())
    filters = [("release_doy", "in", season_doys), ("age_bin", "<", n_age_bins)]
    if member:
        df = pd.read_parquet(f, columns=["target_hex", "age_bin", "surv", "occ"], filters=filters)
        store_attrs.append(df.attrs)
        released_per_bin += float(df.loc[df["age_bin"] == 0, "occ"].sum())
        df = df.drop(columns="occ").rename(columns={"surv": "weight"})
        sentinel = df["target_hex"] < 0
    else:
        df = pd.read_parquet(
            f, columns=["release_hex", "target_hex", "age_bin", "n_obs"], filters=filters
        )
        released_per_bin += float(
            df.loc[(df["age_bin"] == 0) & (df["release_hex"] >= 0), "n_obs"].sum()
        )
        df = df.rename(columns={"n_obs": "weight"})
        sentinel = (df["release_hex"] < 0) | (df["target_hex"] < 0)
    weight_raw += float(df["weight"].sum())
    weight_sentinel += float(df.loc[sentinel, "weight"].sum())
    parts.append(
        df[~sentinel]
        .groupby(["age_bin", "target_hex"], as_index=False)["weight"].sum()
        .assign(release_year=year)
    )
    print(f"  {f.name}: {int((~sentinel).sum()):,} in-season valid rows")
    del df, sentinel
if not parts:
    raise ValueError(f"no {season} partitions among {len(partitions)} on disk")
binned = (
    pd.concat(parts, ignore_index=True)
    .groupby(["release_year", "age_bin", "target_hex"], as_index=False)["weight"]
    .sum()
)
del parts

# A pooled store must be one reduction window, at least as long as the one
# mapped here (the horizons are ≤ max_age_days, asserted above).
if member:
    # One window, binning and rate-model point across every pooled partition;
    # provenance (builder, git_sha, slurm_job_id) and the partition's own
    # release_year/release_month are not compared.
    pooled_keys = (
        "max_age_days", "age_bin_days", "w_c", "tau_strong_hours",
        "tau_calm_days", "delta", "trap_flat", "trap_wall", "band_m",
    )
    if any("max_age_days" not in a for a in store_attrs):
        raise ValueError(
            "survocc partitions without build attrs (old schema, written before "
            "max_age_days was recorded) — rebuild them with the current 024f reducer"
        )
    settings = {tuple(a[k] for k in pooled_keys) for a in store_attrs}
    assert len(settings) == 1, (
        f"pooled survocc partitions disagree on {pooled_keys}: "
        f"{sorted(settings)} — rebuild 024f"
    )
    store_build = dict(zip(pooled_keys, settings.pop()))
    store_max_age_days = store_build["max_age_days"]
    store_age_bin_days = store_build["age_bin_days"]
    assert store_age_bin_days == age_bin_days, (
        f"store age_bin_days {store_age_bin_days} != {age_bin_days}"
    )
    assert store_max_age_days >= max_age_days, (
        f"store window {store_max_age_days} d < max_age_days {max_age_days} d — "
        f"rebuild 024f or lower max_age_days"
    )
    print(f"024f window: {store_max_age_days} d in {store_age_bin_days} d bins")

# Years are taken after the season filter: a year whose partitions hold no
# release in this season (the partial last release year has no JJA or SON)
# must not enter the per-year areas.
years = sorted(int(y) for y in binned["release_year"].unique())
for y in sorted(set(partition_years) - set(years)):
    print(f"no {season} releases in {y}; dropped from the per-year areas")
print(f"key: {len(key):,} hexes; season {season} (months {season_months}), years {years}")
print(f"{len(binned):,} (release_year, age_bin, target) rows")
print(
    f"released: {released_per_bin / (age_bin_days * 24):,.0f} water-seeded drifters "
    f"({released_per_bin:,.0f} samples per {age_bin_days} d age bin)"
)
print(
    f"sentinel (-1) hexes excluded: {weight_sentinel:,.0f} of {weight_raw:,.0f} weight "
    f"({100 * weight_sentinel / weight_raw:.4f} %)"
)

# %% [markdown]
# # Relative density
#
# `to_hex_gdf` sums `weight` per target hex over a selected release set,
# joins the key geometry and derives both views: `percentage` normalised
# over the weight passed in (each horizon panel reads as that horizon's own
# share of the particle-time present), `dilution` over the released
# particle-time `released` of the same release set and horizon.
#
# Hexes with less than `dilution_min_water_fraction` of their area in water
# get no `dilution` and stay blank on the occupancy maps: zero-water hexes
# (all land in the BSH coastline, yet a sub-grid trajectory position fell
# inside) and slivers, whose tiny water area makes weight / area unstable.
# They still carry a `percentage`.

# %%
def to_hex_gdf(binned_df, key_df, released):
    """Per-target-hex relative density as a GeoDataFrame. ``percentage``
    is the share of the passed-in particle-time; ``dilution`` is the hex's
    weight as a fraction of ``released`` (the release set's released
    particle-time over the same ages, in samples) per km² of water."""
    gdf = (
        binned_df.groupby("target_hex", as_index=False)["weight"].sum()
        .merge(
            key_df[["hex_id", "geometry", "area_m2", "water_area_m2"]],
            left_on="target_hex", right_on="hex_id",
        )
        .pipe(gpd.GeoDataFrame, geometry="geometry", crs="EPSG:4326")
    )
    gdf["percentage"] = 100 * gdf["weight"] / gdf["weight"].sum()
    gdf["dilution"] = gdf["weight"] / released / (
        gdf["water_area_m2"].where(
            (gdf["water_area_m2"] > 0)
            & (gdf["water_area_m2"] >= dilution_min_water_fraction * gdf["area_m2"])
        ) / 1e6
    )
    return gdf


COLUMN_LABEL = {
    "percentage": "share of particle-time (%)",
    "dilution": "time-mean occupancy probability (km⁻²)",
}

# %% [markdown]
# # Map backdrop: coastline and subbasin borders
#
# The `extent_*` parameters decide the extent, shared by every map of the
# pipeline. The key tiles the full BSH model domain (North Sea included), so
# some weight can lie outside it; each map prints that share.
#
# Coastline is the model's own: the outline of the BSH HBMnoku wet cells
# (`coastline.geojson`, the polygons 024a takes the hex water area from),
# merged fine-first as in 024a — fine polygons, plus the coarse ones outside
# the fine-grid bbox. The outline is drawn minus a 0.001° strip along that
# bbox, where the two grids' cells meet in open water.
#
# Subbasin borders: `006`'s `subbasin_borders.geojson` (output_root),
# continuous HELCOM level-2 borders ending on the model coastline
# (docs/visualisations.md "Subbasin borders"); drawn over the hexes and
# under the coastline.

# %%
if any((extent_lon_min, extent_lon_max, extent_lat_min, extent_lat_max)):
    domain_lon_min, domain_lat_min, domain_lon_max, domain_lat_max = (
        extent_lon_min, extent_lat_min, extent_lon_max, extent_lat_max
    )
else:
    domain_lon_min, domain_lat_min, domain_lon_max, domain_lat_max = key.total_bounds

h0_fine = xr.open_dataset(
    data_root / "bsh_hbmnoku_static/static_file_fine/H0_file_fine.nc"
).H0

wet = gpd.read_file(data_root / "bsh_hbmnoku_static/coastline.geojson")
# Fine bbox padded by half a fine cell, so every fine cell lies inside it.
fine_bbox = box(
    float(h0_fine.lon.min()) - 0.5 * abs(float(h0_fine.lon.diff("lon").mean())),
    float(h0_fine.lat.min()) - 0.5 * abs(float(h0_fine.lat.diff("lat").mean())),
    float(h0_fine.lon.max()) + 0.5 * abs(float(h0_fine.lon.diff("lon").mean())),
    float(h0_fine.lat.max()) + 0.5 * abs(float(h0_fine.lat.diff("lat").mean())),
)
wet_fine_first = unary_union([
    unary_union(wet.loc[wet["grid"] == "fine", "geometry"].tolist()),
    unary_union(wet.loc[wet["grid"] == "coarse", "geometry"].tolist()).difference(fine_bbox),
])
coast = (
    gpd.GeoSeries([wet_fine_first], crs="EPSG:4326").boundary
    .difference(fine_bbox.exterior.buffer(1e-3))
    .clip(box(domain_lon_min, domain_lat_min, domain_lon_max, domain_lat_max))
)

basin_borders = gpd.read_file(borders_path).geometry.clip(
    box(domain_lon_min, domain_lat_min, domain_lon_max, domain_lat_max)
)
print(f"subbasin borders: {len(basin_borders)} subbasin pairs (006)")

# Width/height of the extent in visually equal degrees — 1° lon at the
# extent's mid-latitude against 1° lat.
domain_aspect = (
    (domain_lon_max - domain_lon_min)
    * np.cos(np.radians(0.5 * (domain_lat_min + domain_lat_max)))
) / (domain_lat_max - domain_lat_min)


def map_grid(nrows, ncols):
    """A constrained-layout panel grid at full page width. The height is only
    a seed (the maps alone, no decorations); ``fit_height`` sets the final
    one once the figure is drawn."""
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, squeeze=False, layout="constrained")
    fig.set_size_inches(FIGURE_WIDTH_IN, nrows * FIGURE_WIDTH_IN / ncols / domain_aspect)
    return fig, axes


def fit_height(fig, axes):
    """Set the figure height at which every map fills its column width, with
    no blank band between rows. Measured, not estimated: per row, the height
    the map takes at its cell's full width (the cell's width times the drawn
    map's height/width) against the cell height constrained_layout gave it,
    summed over the rows and added to the figure height. The decorations are
    fixed inches up to the colorbar ``pad`` (a fraction of the grid height),
    so the correction shrinks a hundredfold per pass; it stops below half a
    pixel."""
    for _ in range(5):
        fig.draw_without_rendering()
        width_in, height_in = fig.get_size_inches()
        deficit_in = {}
        for ax in axes.flat:
            if not ax.get_visible():
                continue
            cell, drawn = ax.get_position(original=True), ax.get_position()
            full_width_height_in = cell.width * drawn.height / drawn.width * height_in
            deficit_in[ax.get_subplotspec().rowspan.start] = (
                full_width_height_in - cell.height * height_in
            )
        correction_in = sum(deficit_in.values())
        if abs(correction_in) < 0.5 / FIGURE_DPI:
            return
        fig.set_size_inches(width_in, height_in + correction_in)
    raise RuntimeError(f"figure height did not settle, last correction {correction_in:.4f} in")


def shared_colorbar(fig, axes, norm, cmap, label, extend, **kwargs):
    """One horizontal colorbar under the whole grid. pad override: the
    default 0.05 is a fraction of the whole grid's height, a blank band
    between the last row and the bar. panchor=False keeps the maps'
    top anchor (``hex_map``); the default re-anchors them to the bottom."""
    fig.colorbar(
        ScalarMappable(norm=norm, cmap=cmap), ax=axes, orientation="horizontal",
        label=label, extend=extend, pad=0.01, panchor=False, **kwargs,
    )


def share_outside_extent(gdf):
    """Share (%) of ``gdf``'s weight on hexes whose representative point lies
    outside the map extent — what the crop cuts off a map."""
    point = gdf.geometry.representative_point()
    inside = point.x.between(domain_lon_min, domain_lon_max) & point.y.between(
        domain_lat_min, domain_lat_max
    )
    return 100 * gdf.loc[~inside, "weight"].sum() / gdf["weight"].sum()


def hex_map(gdf, column, ax, norm, cmap=None, title=None):
    """Draw one relative-density panel: hex polygons through ``norm`` and
    ``cmap`` (None: the default colormap) and coastline,
    all on a plain (non-cartopy) lon/lat axis. Everything is already
    EPSG:4326, so no reprojection can push hexes and coastline out
    of register. An empty ``gdf`` skips the hex layer and still renders the
    backdrop, keeping the grid layout stable. The colorbar is the caller's
    (one per figure, ``shared_colorbar``)."""
    # Only hexes touching the extent: off-extent patches still count in
    # constrained_layout's bounding box and push the title off the page.
    gdf = gdf.cx[domain_lon_min:domain_lon_max, domain_lat_min:domain_lat_max]
    if not gdf.empty and gdf[column].notna().any():
        gdf.plot(
            ax=ax, column=column, norm=norm, cmap=cmap,
            missing_kwds={"color": "none"},
            # Default polygon stroke is a black hairline that dominates at
            # Baltic zoom; matching edge to fill makes the hexes read as a
            # continuous field.
            edgecolor="face", linewidth=0.4, zorder=1,
        )
    # Override: mid-grey subbasin borders, over the data and under the
    # coastline, so a border reads neither as coastline (black) nor as part of
    # the data (constants and rationale at the top).
    basin_borders.plot(
        ax=ax, color="0.5", linewidth=basin_border_lw, zorder=basin_border_zorder
    )
    coast.plot(ax=ax, color="black", linewidth=0.5, zorder=3.6)
    ax.set_xlim(domain_lon_min, domain_lon_max)
    ax.set_ylim(domain_lat_min, domain_lat_max)
    # Top anchor: while fit_height measures, any spare cell height falls under
    # the map, so the title above it keeps its place and the layout responds
    # linearly to the figure height.
    ax.set_aspect(
        1 / np.cos(np.radians(0.5 * (domain_lat_min + domain_lat_max))), anchor="N"
    )
    ax.set_xticks([])
    ax.set_yticks([])
    if title is not None:
        ax.set_title(title)


def export_geojson(gdf, name, **extra_columns):
    """Write one map product as GeoJSON for collaborators (EPSG:4326, hex
    geometry + the value columns)."""
    out = gdf[["hex_id", "geometry", "weight", "percentage", "dilution"]].assign(**extra_columns)
    path = export_dir / f"{name}.geojson"
    out.to_file(path, driver="GeoJSON")
    print(f"wrote {path}")


# %% [markdown]
# # Map per horizon
#
# Horizon `T` keeps every `age_bin` whose 10-day window starts before `T`
# — elapsed time in `[0, T)` — so the panels nest, each adding the
# particle-time accumulated since the previous one. One figure per view
# (percentage, occupancy) rather than one eight-panel grid, so each map
# keeps a readable size at 180 mm page width.
#
# Each figure has one colour scale and one colorbar under the grid.
# `percentage` is linear from 0 to the 99th percentile pooled over the
# panels: particle-time is concentrated enough that a few hexes sit two decades
# above the bulk, and scaling to the maximum would paint every other hex one
# colour; the over-range arrow marks the saturation. `dilution` is the fixed log
# scale: every hex with weight is drawn, below `dilution_floor` in the under
# colour, above `dilution_top` in the over colour; the share of each panel's
# weight below the floor is printed.

# %%
gdfs = {
    h: to_hex_gdf(
        binned[binned["age_bin"] * age_bin_days < h], key,
        released_per_bin * h // age_bin_days,
    )
    for h in time_horizons_days
}
for h in time_horizons_days:
    # Σ mapped weight / released particle-time: what stranding (survival
    # weights) and domain exits have taken by T. Σ dilution · area is the
    # same ratio minus the hexes without dilution (zero-water and slivers).
    print(
        f"{h} d: remaining / released particle-time "
        f"{gdfs[h]['weight'].sum() / (released_per_bin * h // age_bin_days):.4f}"
    )
for h in time_horizons_days:
    print(f"{h} d: {share_outside_extent(gdfs[h]):.3f} % of the mapped weight outside the map extent")

for h in time_horizons_days:
    dilution = gdfs[h]["dilution"]
    print(
        f"{h} d: {gdfs[h].loc[dilution < dilution_floor, 'percentage'].sum():.3f} % of the "
        f"weight below the dilution floor (under colour), "
        f"{gdfs[h].loc[dilution.isna(), 'percentage'].sum():.3f} % on zero-water and sliver hexes (no dilution), "
        f"{gdfs[h].loc[dilution > dilution_top, 'percentage'].sum():.3f} % above the top"
    )
for h in time_horizons_days:
    # Hex counts, not weight: the share of the drawn hexes inside the extent
    # that take the under / over colour, and the weight on zero-water hexes
    # alone (the sliver mask's limiting case).
    point = gdfs[h].geometry.representative_point()
    inside = point.x.between(domain_lon_min, domain_lon_max) & point.y.between(
        domain_lat_min, domain_lat_max
    )
    drawn = gdfs[h].loc[inside, "dilution"].dropna()
    print(
        f"{h} d: of {len(drawn):,} hexes with dilution inside the extent, "
        f"{100 * (drawn < dilution_floor).mean():.2f} % below the floor, "
        f"{100 * (drawn > dilution_top).mean():.2f} % above the top; "
        f"max dilution {drawn.max():.3g}; weight on zero-water hexes "
        f"{gdfs[h].loc[gdfs[h]['water_area_m2'] == 0, 'percentage'].sum():.2e} %"
    )

ncols = 2
nrows = int(np.ceil(len(time_horizons_days) / ncols))
percentage_all = pd.concat([gdfs[h]["percentage"] for h in time_horizons_days])
VIEWS = {
    "percentage": {
        "norm": Normalize(vmin=0, vmax=percentage_all.quantile(0.99)),
        "cmap": None, "extend": "max",
    },
    "dilution": {
        "norm": dilution_norm, "cmap": dilution_cmap, "extend": "both",
        "colorbar_kwargs": {"format": decade_format},
    },
}
for column, view in VIEWS.items():
    fig, axes = map_grid(nrows, ncols)
    for ax, h in zip(axes.flat, time_horizons_days):
        hex_map(
            gdfs[h], column, ax, view["norm"], cmap=view["cmap"],
            title=f"{h} d",
        )
    for ax in axes.flat[len(time_horizons_days):]:
        ax.set_visible(False)
    shared_colorbar(
        fig, axes, view["norm"], view["cmap"], COLUMN_LABEL[column], view["extend"],
        **view.get("colorbar_kwargs", {}),
    )
    fig_path = (
        figure_dir
        / f"TimeHorizonMaps_{regime}_{season}_r{hex_radius}m_{member_tag}_{column}.png"
    )
    fig.suptitle(figure_label)
    fit_height(fig, axes)
    # Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path} ({fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
    plt.show()

for h in time_horizons_days:
    export_geojson(gdfs[h], f"026_{regime}_{season}_{member_tag}_T{h}d")

# %% [markdown]
# # Median particle age per hex
#
# The same per-`(age_bin, target_hex)` weights read the other way: per hex,
# the median age of its particle-time over the whole window
# `[0, max_age_days)`, pooled over the release years and the season — the
# age at which the hex's weight, accumulated over `age_bin`, reaches half its
# total. Ages are taken as uniform within a bin, so the median is
# interpolated linearly inside the crossing bin:
#
#     median_age = (b + (W/2 − C_{b−1}) / w_b) · age_bin_days,
#
# with `w_b` the hex's weight in bin `b`, `C_b` its cumulative weight, `W`
# the total and `b` the first bin with `C_b ≥ W/2`. The median rather than
# the mean: a hex's age distribution need not be symmetric, and the median
# reads directly as "half of the particle-time here is younger than this".
#
# Young water sits where the releases are; old water where material arrives
# late or lingers. A hex reached by a handful of samples gets an arbitrary
# age, so the map floors on **share**: a hex is drawn only if its share of
# the window's weight (`percentage`) is at or above the 5th percentile of the
# per-hex shares. A floor on share per water area (025's dilution) would let
# near-empty hexes with a tiny water area through, which in the Elbe and Ems
# estuaries are bright isolated old-age dots. Zero-water hexes carry no
# `dilution` and stay out, as on the occupancy maps.
#
# Colour: eleven classes of the default colormap at 0, 5, 10, 15, 20, 30, 40,
# 60, 80, 100, 140 and 180 d — finer below 100 d, where the class edges are closest —
# with no over class (the median of ages < `max_age_days` cannot exceed it),
# the classes every "days" colourbar of the pipeline uses. Fixed, so every regime and season reads on the same classes.
# Exported as
# `026_medianage_<regime>_<season>_<tag>.geojson`, mapped hexes only.

# %%
def median_age_days(weight_by_bin):
    """Median age (d) per row of a (rows × age_bin) weight table: the age at
    which the row's cumulative weight reaches half its total, linear within
    the crossing bin (ages uniform within a bin)."""
    w = weight_by_bin.to_numpy(dtype=float)
    cum = np.cumsum(w, axis=1)
    half = 0.5 * cum[:, -1]
    # First bin whose cumulative weight reaches half the total.
    b = (cum < half[:, None]).sum(axis=1)
    rows = np.arange(len(w))
    below = cum[rows, b] - w[rows, b]
    return pd.Series(
        (b + (half - below) / w[rows, b]) * age_bin_days,
        index=weight_by_bin.index, name="median_age_days",
    )


hex_weight = binned.groupby("target_hex")["weight"].sum()
median_age = median_age_days(
    binned.groupby(["target_hex", "age_bin"])["weight"].sum()
    .unstack("age_bin", fill_value=0)
    .reindex(columns=range(n_age_bins), fill_value=0)
    .loc[hex_weight > 0]
)
# Median age describes the age of the cloud present, so it stays on the
# weight present (`released` only feeds the unused dilution column). Hexes
# with no weight (no median) and zero-water hexes are dropped; slivers stay:
# the sliver mask is for the occupancy maps alone.
gdf_age = to_hex_gdf(binned, key, released_per_bin * n_age_bins).join(
    median_age, on="target_hex"
)
gdf_age = gdf_age[(gdf_age["water_area_m2"] > 0) & (gdf_age["weight"] > 0)]
# 5th percentile, not the 1st: the
# isolated estuary hexes sit at the 0.2nd–4.3rd percentile of share (surface,
# ALL, 2016–2024, production member).
age_share_floor = gdf_age["percentage"].quantile(0.05)
gdf_age = gdf_age[gdf_age["percentage"] >= age_share_floor]

# The default colormap, discretised: eleven classes.
AGE_BOUNDS_DAYS = [0, 5, 10, 15, 20, 30, 40, 60, 80, 100, 140, 180]
age_cmap = plt.get_cmap().resampled(len(AGE_BOUNDS_DAYS) - 1)
age_norm = BoundaryNorm(AGE_BOUNDS_DAYS, age_cmap.N)
print("median-age hexes per class:")
print(
    pd.cut(gdf_age["median_age_days"], AGE_BOUNDS_DAYS, right=False)
    .value_counts(sort=False).to_string()
)

fig, axes = map_grid(1, 1)
hex_map(
    gdf_age, "median_age_days", axes[0, 0], age_norm, cmap=age_cmap,
    title=f"median particle age, ages < {max_age_days} d",
)
# The title names the quantity; the bar only needs the unit. Every class
# edge is ticked: the classes are unequal, and the default locator would
# label only some of them.
shared_colorbar(fig, axes, age_norm, age_cmap, "days", "neither", ticks=AGE_BOUNDS_DAYS)
print(f"median age: {share_outside_extent(gdf_age):.3f} % of the mapped weight outside the map extent")
fig_path = figure_dir / f"MedianAge_{regime}_{season}_r{hex_radius}m_{member_tag}.png"
fig.suptitle(figure_label)
fit_height(fig, axes)
# Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
fig.savefig(fig_path, dpi=FIGURE_DPI)
print(f"wrote {fig_path} ({fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
plt.show()

export_geojson(
    gdf_age, f"026_medianage_{regime}_{season}_{member_tag}",
    median_age_days=gdf_age["median_age_days"],
)

# Weighted median of the hex median ages: the hex age the median unit of
# particle-time sits in.
by_age = gdf_age.sort_values("median_age_days")
cum_weight = by_age["weight"].cumsum() / by_age["weight"].sum()
weighted_median_age = by_age["median_age_days"].iloc[int(np.searchsorted(cum_weight, 0.5))]
basin_median_age = median_age_days(
    binned.groupby("age_bin")["weight"].sum()
    .reindex(range(n_age_bins), fill_value=0)
    .to_frame().T
).iloc[0]
print(
    f"{regime}, {season}, {member_tag}: {len(gdf_age):,} of {len(median_age):,} hexes mapped "
    f"(share ≥ {age_share_floor:.3g} %), holding "
    f"{100 * gdf_age['weight'].sum() / hex_weight.sum():.3f} % of the weight"
)
print(
    f"  hex median age: weight-weighted median {weighted_median_age:.1f} d, "
    f"unweighted median {gdf_age['median_age_days'].median():.1f} d, "
    f"range {gdf_age['median_age_days'].min():.1f}–{gdf_age['median_age_days'].max():.1f} d; "
    f"basin-wide median age {basin_median_age:.1f} d"
)

# %% [markdown]
# # Water area holding a share of the cloud
#
# For each horizon `T` and share `q`: the smallest water area that holds a
# share `q` of the cumulative weight — hexes ranked by density
# `weight / water_area_m2` (descending) and accumulated until the share
# reaches `q`. The hex that crosses `q` counts only the fraction of its area
# needed: a 6 km hex is 93.5 km² of water, so whole hexes would quantise
# the small-T areas. Hexes with weight but no water area (all land in the
# BSH coastline, yet reached by a sub-grid position) rank first at zero
# area. `length_km = sqrt(area_km2)` is the side of the equal-area square —
# a length scale, not a distance travelled.
#
# `pooled` ranks the weights summed over every release year; each year is
# the same reduction on that year's releases alone, so their min–max is the
# interannual range (a pooled value need not lie inside it).
#
# The area keeps its own normalisation (shares of the weight present, not
# of the released particle-time): it measures the shape of the cloud that
# is there, and stranding loss would otherwise shrink it for the wrong
# reason.
#
# The table runs at `area_horizons_days` (default: every age-bin edge), not
# the four map horizons, so 035 can draw it as a time series. Each scope's
# per-`(target_hex, age_bin)` weights are accumulated over `age_bin` once;
# horizon `T` is then the column of the last bin starting before `T`.

# %%
water_area_km2 = key.set_index("hex_id")["water_area_m2"] / 1e6


def area_to_hold(weight_by_hex, quantiles):
    """Water area (km²) of the densest hexes that together hold each share
    ``q`` of ``weight_by_hex`` (a Series indexed by hex id), the hex that
    crosses ``q`` taken fractionally."""
    w = weight_by_hex[weight_by_hex > 0]
    a = water_area_km2.reindex(w.index).to_numpy()
    w = w.to_numpy(dtype=float)
    with np.errstate(divide="ignore"):
        density = w / a  # +inf where a hex has no water area: ranks first
    order = np.argsort(-density, kind="stable")
    share = w[order] / w.sum()
    area = a[order]
    cum_share = np.cumsum(share)
    cum_area = np.cumsum(area)
    out = []
    for q in quantiles:
        i = min(int(np.searchsorted(cum_share, q)), len(share) - 1)
        out.append(cum_area[i] - area[i] + area[i] * (q - (cum_share[i] - share[i])) / share[i])
    return out


def cumulative_by_hex(binned_df):
    """Weight per target hex (rows) accumulated over age bins (columns):
    column ``b`` holds elapsed time in ``[0, (b + 1) · age_bin_days)``."""
    return (
        binned_df.groupby(["target_hex", "age_bin"])["weight"].sum()
        .unstack("age_bin", fill_value=0)
        .reindex(columns=range(n_age_bins), fill_value=0)
        .cumsum(axis=1)
    )


scopes = {"pooled": cumulative_by_hex(binned)}
for y, g in binned.groupby("release_year"):
    scopes[str(y)] = cumulative_by_hex(g)

area_rows = []
for h in area_horizons_days:
    for scope, cumulative in scopes.items():
        weight_by_hex = cumulative[h // age_bin_days - 1]
        for q, a in zip(area_quantiles, area_to_hold(weight_by_hex, area_quantiles)):
            area_rows.append(
                {"horizon_days": h, "q": q, "scope": scope, "area_km2": a, "length_km": np.sqrt(a)}
            )
areas = pd.DataFrame(area_rows)
areas_path = export_dir / f"026_areas_{regime}_{season}_{member_tag}.csv"
areas.to_csv(areas_path, index=False)
print(f"wrote {areas_path}")

year_range = (
    areas[areas["scope"] != "pooled"]
    .groupby(["horizon_days", "q"])["area_km2"].agg(["min", "max"])
    .add_prefix("year_").add_suffix("_km2")
)
summary = (
    areas[areas["scope"] == "pooled"]
    .set_index(["horizon_days", "q"])[["area_km2", "length_km"]]
    .join(year_range)
)
print(f"{regime}, {season}, {member_tag}: pooled over {len(years)} release year(s) {years}")
print(summary.round(1).to_string())

# %% [markdown]
# # Validation prints

# %%
print(f"regime={regime}, season={season} {season_months}, hex_radius={hex_radius} m")
print(f"member={member_tag}, age_bin_days={age_bin_days}, max_age_days={max_age_days}")
print(f"release years pooled: {years}")
print(f"sentinel (-1) share of raw weight: {100 * weight_sentinel / weight_raw:.4f} %")
for h in time_horizons_days:
    gdf_h = gdfs[h]
    print(
        f"  {h:>4} d: {len(gdf_h):,} occupied target hexes, "
        f"sum(weight)={gdf_h['weight'].sum():,.0f}, "
        f"max percentage={gdf_h['percentage'].max():.4f} %, "
        f"top-10 hexes={gdf_h['percentage'].nlargest(10).sum():.2f} %"
    )

# %% [markdown]
# # Per-target-hex particle-time share quantile function
#
# Quantile function of each hex's share of particle-time — one line per
# horizon, log y-axis (the share spans decades). A lifting upper tail at
# later horizons means a few hexes accumulate an ever larger share: the
# coastal/convergence trapping expected from an advection-only run with no
# diffusion or beaching kernel. Each horizon is normalised to 100 %, so a
# rising upper tail is redistribution into fewer hexes, not more particles.

# %%
q = np.linspace(0, 1, 31)
share_quantiles = pd.DataFrame(
    {f"{h} d": gdfs[h]["percentage"].quantile(q).to_numpy() for h in time_horizons_days},
    index=pd.Index(q, name="quantile"),
)
ax = share_quantiles.plot(logy=True)
ax.set_ylabel("share of particle-time per target hex (%)")
plt.show()
