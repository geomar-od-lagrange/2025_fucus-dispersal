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
# # Hex relative-density maps
#
# Relative particle-density maps on the hex-aggregated dispersal store.
# Reads the 024a key plus every release-year partition of one regime; no
# trajectory zarrs, no Dask cluster. Two stores feed this, selected by the
# `member` parameter, and the value read from either is called `weight`
# from then on:
#
# | `member` | store | `weight` |
# |---|---|---|
# | `""` | 024 counts (`HexAgg_counts_*`) | `n_obs`, every sample counts 1 |
# | rate-model tag | 024f survocc (`HexAgg_survocc_*_<member>`) | `surv`, each sample weighted by its un-beached fraction `exp(−A)` |
#
# Both are read over the same age window `[0, max_age_days)`.
#
# Density is reported in **relative** units, not raw particle counts:
#
# - `percentage` — 100 · weight(hex) / Σ weight over the selected release
#   set (regime, season, the `release_years` pooled): the share of
#   particle-time the cloud spends in each hex. Linear colour scale.
# - `dilution` — `percentage` per km² of hex **water** area
#   (`water_area_m2` from the 024a key): how far the source concentration
#   has thinned, independent of how much of a hex is land. Log colour
#   scale.
#
# Figures:
#
# - **Baltic** — percentage + dilution over the whole basin
# - **German waters** — the same two views, viewport-clipped to
#   `de_extent` (one hex size for the whole basin, so the zoom is purely
#   visual)
# - **Per origin subbasin** — percentage, normalised per panel, so each
#   HELCOM release subbasin shows its own share

# %%
import json
import re
import unicodedata
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
import shapely
from shapely.geometry import MultiLineString, box

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the data twin (BSH static H0, wet-cell coastline).
data_root = "../data"
# Read root of the hex-aggregate stores built by 024a/024/024f, and write
# root for figures and exports.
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
# Hex radius of the aggregate store (built by 024). One radius covers
# the whole BSH domain; the DE figure is a viewport clip, not a separate
# store.
hex_radius = 6000
# Age-bin granularity of the store (must match 024 / 024f).
age_bin_days = 10
# Reduction window (days): only ages in [0, max_age_days) are mapped. Cuts the
# uncapped counts store to the window 024f was built with, so weighted and
# unweighted maps cover the same ages. A multiple of age_bin_days.
max_age_days = 180

# Map extent (degrees), one for every map of the pipeline: the Baltic with
# the Belt Sea and Kattegat, North Sea cropped (docs/visualisations.md). The
# German-waters zoom below is the one exception.
extent_lon_min = 9.0
extent_lon_max = 30.7
extent_lat_min = 53.0
extent_lat_max = 66.0

# DE-zoom map extent (degrees E / degrees N).
de_lon_min = 8
de_lon_max = 15
de_lat_min = 53.2
de_lat_max = 55.5

# Dilution maps leave a hex blank (NaN dilution) when less than this
# fraction of its area is water: a sliver's tiny water area turns a few
# samples into a dilution decades above its neighbours
# (docs/visualisations.md). Its percentage, and every non-dilution product,
# keep it.
dilution_min_water_fraction = 0.1

# Origin ring (docs/visualisations.md "Origin ring"): the outline of the key
# hexes 024a assigns to the subbasin (`helcom_subbasin`, the assignment that
# makes a release's origin) and the mean particle density (dilution) maps
# colour, grown outward by this many hex radii so the ring runs just outside
# the origin's edge hexes instead of over them; 0 traces the edges.
origin_ring_buffer_hex_radii = 0.25

# Most panels a facet grid may carry before it is split across figures —
# at 180 mm page width more panels shrink each map below readable size.
max_panels_per_figure = 12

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

data_root = Path(data_root)
output_root = Path(output_root)
borders_path = output_root / "SubbasinBorders" / "subbasin_borders.geojson"
store_root = output_root / "HexAggregates"

assert max_age_days % age_bin_days == 0, (
    f"max_age_days {max_age_days} d is not a multiple of age_bin_days {age_bin_days} d"
)
n_age_bins = max_age_days // age_bin_days
member_tag = member or "unweighted"
print(f"regime={regime}, season={season}, member={member_tag}, window [0, {max_age_days}) d")

# Print-ready output: every saved figure is one full text-width (180 mm)
# page-width figure at 300 dpi, so panels land in the manuscript at their
# final size. This is the deliberate figsize/dpi override for this
# notebook (rationale in docs/visualisations.md).
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_DPI = 300
# Subbasin borders, the same stroke on every map of the pipeline
# (docs/visualisations.md): wide enough to read at print size, drawn over
# every data layer (hexes, cells, release rings) and under the coastline
# (zorder 3.6) each border ends on.
basin_border_lw = 1.1
basin_border_zorder = 3.5
# Origin ring: the panel's origin subbasin outlined in magenta (no magenta in
# the colormap) over hexes, borders and coastline (docs/visualisations.md).
origin_ring_lw = 0.6
origin_ring_zorder = 3.7
# Vertical inches a panel needs on top of its map for the horizontal
# colorbar, the colorbar label and the panel title.
PANEL_DECORATION_IN = 0.62
# One page: a taller grid is capped here, its maps turn height-limited and
# the spare width becomes side margin.
MAX_FIGURE_HEIGHT_IN = 230 / 25.4

figure_dir = output_root / "Figures" / "025"
figure_dir.mkdir(parents=True, exist_ok=True)
export_dir = output_root / "Exports" / "025"
export_dir.mkdir(parents=True, exist_ok=True)


def _slug(name):
    """Filename-safe slug of a HELCOM subbasin name. NFKD + ASCII fold
    transliterates accents (Å → A) before collapsing every non-alphanumeric
    run to a single underscore."""
    ascii_name = unicodedata.normalize("NFKD", name).encode("ascii", "ignore").decode()
    return re.sub(r"[^0-9A-Za-z]+", "_", ascii_name).strip("_")


# %% [markdown]
# # Read the key
#
# Layout: flat files under ``output_root/HexAggregates/`` —
# ``HexAgg_key_r<radius>m.parquet`` (+ a ``.json`` sidecar carrying the
# subbasin id→name map), the counts partitions
# ``HexAgg_counts_r<radius>m_<regime>_<year>.parquet`` and the survocc
# partitions ``HexAgg_survocc_r<radius>m_<regime>_<year>[_mMM]_<member>.parquet``.

# %%
key_path = store_root / f"HexAgg_key_r{hex_radius}m.parquet"
key = gpd.read_parquet(key_path)
subbasin_id_to_name = {
    int(k): v
    for k, v in json.loads(key_path.with_suffix(".json").read_text())["subbasin_id_to_name"].items()
}
print(f"key: {len(key):,} hexes")

# %% [markdown]
# # Pool the store across release years
#
# Every partition of the regime is read and reduced immediately to
# per-`(origin_subbasin, target_hex)` sums — a counts partition is O(10^8)
# rows, the reduction O(10^5). The season's release days and the age window
# are pushed into the parquet read as filters; the doy set is built per
# partition year so the month↔doy mapping is leap-correct, and a monthly
# survocc partition outside the season is not opened at all.
#
# Origin subbasin: 024f carries it as `origin_subbasin`; for the counts
# store it is the key's `helcom_subbasin` of each `release_hex`. Either way
# `-1` means a release hex outside every named HELCOM polygon (or absent
# from the key) — such releases stay in the basin-wide maps and are left
# out of the per-origin panels.
#
# Sentinel: `target_hex = -1` (no in-key position — the drifter left the
# BSH domain). Both stores hold water-seeded drifters only. Those rows carry
# no geometry and are excluded from the maps — from the numerator *and* from
# the normalisation denominator — and accounted for below.

# %%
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
# A whole-year partition next to monthly ones of the same year covers the
# same releases twice.
mixed = sorted(
    year for f, year, month in partitions
    if month is None and sum(y == year for _, y, _ in partitions) > 1
)
if mixed:
    raise ValueError(f"years {mixed} carry both a whole-year and monthly partitions")

subbasin_of_hex = key.set_index("hex_id")["helcom_subbasin"]

parts = []
store_attrs = []
pooled_years = set()
weight_raw = 0.0
weight_sentinel = 0.0
for f, year, month in partitions:
    if month is not None and month not in season_months:
        continue
    days = pd.date_range(f"{year}-01-01", f"{year}-12-31")
    season_doys = set(days[days.month.isin(season_months)].dayofyear.tolist())
    filters = [("release_doy", "in", season_doys), ("age_bin", "<", n_age_bins)]
    if member:
        df = pd.read_parquet(
            f, columns=["origin_subbasin", "target_hex", "surv"], filters=filters
        )
        store_attrs.append(df.attrs)
        df = df.rename(columns={"surv": "weight"})
    else:
        df = pd.read_parquet(f, columns=["release_hex", "target_hex", "n_obs"], filters=filters)
        df = df.rename(columns={"n_obs": "weight"})
    sentinel = df["target_hex"] < 0
    weight_raw += float(df["weight"].sum())
    weight_sentinel += float(df.loc[sentinel, "weight"].sum())
    df = df[~sentinel]
    if not member:
        df["origin_subbasin"] = (
            subbasin_of_hex.reindex(df["release_hex"].to_numpy())
            .fillna(-1).astype("int64").to_numpy()
        )
    parts.append(df.groupby(["origin_subbasin", "target_hex"], as_index=False)["weight"].sum())
    if len(df):
        pooled_years.add(year)
    print(f"  {f.name}: {len(df):,} in-season valid rows")
    del df, sentinel
if not parts:
    raise ValueError(f"no {season} partitions among {len(partitions)} on disk")
binned = (
    pd.concat(parts, ignore_index=True)
    .groupby(["origin_subbasin", "target_hex"], as_index=False)["weight"]
    .sum()
)
del parts

# A pooled store must be one reduction window, at least as long as the one
# mapped here.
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

pooled_years = sorted(pooled_years)
print(f"season {season} (months {season_months}): release years {pooled_years}, "
      f"{len(binned):,} (origin, target) pairs")
print(
    f"sentinel (-1) hexes excluded: {weight_sentinel:,.0f} of {weight_raw:,.0f} weight "
    f"({100 * weight_sentinel / weight_raw:.4f} %)"
)


# %% [markdown]
# # Relative density
#
# `to_hex_gdf` sums `weight` per target hex over a selected release set,
# joins the key geometry, and derives both relative views. The
# normalisation is over whatever subset is passed in, so a per-origin panel
# reads as that origin's own share of particle-time.
#
# Hexes with less than `dilution_min_water_fraction` of their area in water
# get no `dilution` and stay blank on the dilution maps: zero-water hexes
# (all land in the BSH coastline, yet a sub-grid trajectory position fell
# inside) and slivers, whose tiny water area makes share / area unstable.
# They still carry a `percentage`.

# %%
def to_hex_gdf(binned_df, key_df):
    """Per-target-hex relative density as a GeoDataFrame. ``percentage``
    is the share of the passed-in release set's particle-time; ``dilution``
    is that share per km² of hex water area."""
    gdf = (
        binned_df.groupby("target_hex", as_index=False)["weight"].sum()
        .merge(
            key_df[["hex_id", "geometry", "area_m2", "water_area_m2"]],
            left_on="target_hex", right_on="hex_id",
        )
        .pipe(gpd.GeoDataFrame, geometry="geometry", crs="EPSG:4326")
    )
    gdf["percentage"] = 100 * gdf["weight"] / gdf["weight"].sum()
    gdf["dilution"] = gdf["percentage"] / (
        gdf["water_area_m2"].where(
            (gdf["water_area_m2"] > 0)
            & (gdf["water_area_m2"] >= dilution_min_water_fraction * gdf["area_m2"])
        ) / 1e6
    )
    return gdf


COLUMN_LABEL = {
    "percentage": "share of particle-time (%)",
    "dilution": "dilution (% per km² water)",
}

# %% [markdown]
# # Map backdrop: coastline and subbasin borders
#
# Coastline is the model's: the BSH HBMnoku wet-cell outline
# (`coastline.geojson`, the water 024a's key areas and the particles'
# advection use), so the hexes are read against the water they are
# registered on. The file holds both grids' wet polygons; the coarse grid is
# masked inside the fine nest except an overlap strip, so the merge is the
# fine polygons plus the coarse ones outside the fine bbox (half a fine cell
# beyond the outermost fine centres), unioned on a 1e-3° precision grid —
# the cell edges are stored rounded to 1e-4°, and an exact union leaves a
# sliver outline along the nest seam.
#
# Subbasin borders: `006`'s `subbasin_borders.geojson` (output_root),
# continuous HELCOM level-2 borders ending on the model coastline
# (docs/visualisations.md "Subbasin borders"); drawn over the hexes and
# under the coastline.
#
# Origin rings, one per subbasin; each per-origin panel draws its origin's:
# the key hexes of each subbasin that a mean particle density (dilution) map
# can colour (water fraction ≥ `dilution_min_water_fraction`; the land and
# sliver hexes the assignment also holds stay white, and a ring round them
# would float off the coloured edge), dissolved, grown by
# `origin_ring_buffer_hex_radii` (in EPSG:3035, metres), exterior only — no
# ring around the unassigned island hexes inside.

# %%
h0_fine = xr.open_dataset(
    data_root / "bsh_hbmnoku_static/static_file_fine/H0_file_fine.nc"
).H0

half_lon = 0.5 * abs(float(h0_fine.lon.diff("lon").mean()))
half_lat = 0.5 * abs(float(h0_fine.lat.diff("lat").mean()))
fine_bbox = box(
    float(h0_fine.lon.min()) - half_lon, float(h0_fine.lat.min()) - half_lat,
    float(h0_fine.lon.max()) + half_lon, float(h0_fine.lat.max()) + half_lat,
)
wet = gpd.read_file(data_root / "bsh_hbmnoku_static/coastline.geojson")
model_water = shapely.union_all(
    [
        *wet.loc[wet["grid"] == "fine", "geometry"],
        *wet.loc[wet["grid"] == "coarse", "geometry"].difference(fine_bbox),
    ],
    grid_size=1e-3,
)
_coast = gpd.GeoSeries([model_water], crs="EPSG:4326").boundary
coast_baltic = _coast.clip(
    box(extent_lon_min, extent_lat_min, extent_lon_max, extent_lat_max)
)
coast_de = _coast.clip(box(de_lon_min, de_lat_min, de_lon_max, de_lat_max))

basin_borders = gpd.read_file(borders_path).geometry
print(f"subbasin borders: {len(basin_borders)} subbasin pairs (006)")
borders_baltic = basin_borders.clip(
    box(extent_lon_min, extent_lat_min, extent_lon_max, extent_lat_max)
)
borders_de = basin_borders.clip(box(de_lon_min, de_lat_min, de_lon_max, de_lat_max))


def hex_origin_rings(key_df, buffer_m):
    """Per subbasin name, the exterior of the union of its key hexes that
    the mean particle density (dilution) maps colour (water fraction ≥
    `dilution_min_water_fraction`), grown by ``buffer_m`` metres, as
    EPSG:4326 lines."""
    drawn = (key_df["water_area_m2"] > 0) & (
        key_df["water_area_m2"] >= dilution_min_water_fraction * key_df["area_m2"]
    )
    named = key_df[(key_df["helcom_subbasin"] >= 0) & drawn].to_crs(3035)
    regions = named.dissolve(by="helcom_subbasin").geometry.buffer(buffer_m)
    exteriors = regions.map(
        lambda g: MultiLineString([p.exterior for p in getattr(g, "geoms", [g])])
    )
    return exteriors.set_crs(3035).to_crs(4326).rename(subbasin_id_to_name).rename_axis("subbasin")


rings_baltic = hex_origin_rings(key, origin_ring_buffer_hex_radii * hex_radius).clip(
    box(extent_lon_min, extent_lat_min, extent_lon_max, extent_lat_max)
)
print(f"origin rings: {len(rings_baltic)} subbasins "
      f"(key hexes, +{origin_ring_buffer_hex_radii:g} hex radius)")

baltic_extent = [extent_lon_min, extent_lon_max, extent_lat_min, extent_lat_max]
de_extent = [de_lon_min, de_lon_max, de_lat_min, de_lat_max]


def extent_aspect(extent):
    """Width/height of an extent in visually equal degrees — 1° lon at the
    extent's mid-latitude against 1° lat."""
    lon_min_, lon_max_, lat_min_, lat_max_ = extent
    return (
        (lon_max_ - lon_min_) * np.cos(np.radians(0.5 * (lat_min_ + lat_max_)))
    ) / (lat_max_ - lat_min_)


def map_grid(nrows, ncols, extent):
    """A constrained-layout panel grid at full page width. Each map is
    width-limited, so the panel height follows from the page width and the
    extent aspect — no figsize arithmetic against the layout engine and no
    draw-measure-rescale loop. The colorbars sit *under* the maps (see
    ``hex_map``), so the fixed allowance is vertical only."""
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, squeeze=False, layout="constrained")
    fig.set_size_inches(
        FIGURE_WIDTH_IN,
        min(
            nrows * ((FIGURE_WIDTH_IN / ncols) / extent_aspect(extent) + PANEL_DECORATION_IN),
            MAX_FIGURE_HEIGHT_IN,
        ),
    )
    return fig, axes


def share_outside_extent(gdf):
    """Share (%) of ``gdf``'s weight on hexes whose representative point lies
    outside the Baltic map extent — what the crop cuts off a map."""
    point = gdf.geometry.representative_point()
    inside = point.x.between(extent_lon_min, extent_lon_max) & point.y.between(
        extent_lat_min, extent_lat_max
    )
    return 100 * gdf.loc[~inside, "weight"].sum() / gdf["weight"].sum()


def percentage_norm(gdf):
    """Linear colour scale for the ``percentage`` view, saturating at the
    99th percentile. Particle-time is concentrated enough that a few hexes sit
    two decades above the bulk; scaling to the maximum paints every other
    hex the same dark colour and the map says nothing. The colorbar is
    drawn with an over-range arrow so the saturation is explicit."""
    if gdf.empty:
        return Normalize()
    return Normalize(vmin=0, vmax=gdf["percentage"].quantile(0.99))


def dilution_norm(gdf):
    """Log colour scale for the ``dilution`` view — the whole point of the
    view is the several decades the source concentration thins over."""
    finite = gdf["dilution"].where(gdf["dilution"] > 0).dropna()
    if not len(finite):
        return LogNorm()
    # Floor at the 1st percentile: a handful of near-empty hexes sit many
    # decades below the bulk and would otherwise eat most of the colour
    # range. The colorbar arrows mark both saturated ends.
    return LogNorm(vmin=finite.quantile(0.01), vmax=finite.max())


def hex_map(
    gdf, column, ax, extent, norm, coast, borders, origin_ring=None, title=None,
    cbar_label=True,
):
    """Draw one relative-density panel: hex polygons through ``norm``,
    subbasin borders, coastline and the ``origin_ring`` (GeoSeries; None: no
    ring), all on a plain
    (non-cartopy) lon/lat axis. Everything is already EPSG:4326, so no reprojection can push
    hexes and coastline out of register. An empty ``gdf`` (a
    subbasin with no releases) skips the hex layer and still renders the
    backdrop, keeping the grid layout stable."""
    # Only hexes touching the extent: off-extent patches still count in
    # constrained_layout's bounding box and push the title off the page.
    gdf = gdf.cx[extent[0]:extent[1], extent[2]:extent[3]]
    if not gdf.empty and gdf[column].notna().any():
        # Colorbar as an inset *under* the map at axes-fraction width 1.0,
        # so it is exactly the map width at any figure size and the panels
        # keep the full page width instead of losing a quarter of it to
        # side-by-side colorbars and their tick labels.
        cax = ax.inset_axes([0.0, -0.09, 1.0, 0.035])
        over = bool(gdf[column].max() > norm.vmax)
        under = bool(norm.vmin is not None and gdf[column].min() < norm.vmin)
        gdf.plot(
            ax=ax, column=column, norm=norm, legend=True, cax=cax,
            legend_kwds={
                "label": COLUMN_LABEL[column] if cbar_label else "",
                "orientation": "horizontal",
                "extend": {
                    (False, False): "neither", (True, False): "max",
                    (False, True): "min", (True, True): "both",
                }[(over, under)],
            },
            missing_kwds={"color": "none"},
            # Default polygon stroke is a black hairline that dominates at
            # Baltic zoom; matching edge to fill makes the hexes read as a
            # continuous field.
            edgecolor="face", linewidth=0.4, zorder=1,
        )
    # Override: mid-grey subbasin borders, over the data and under the
    # coastline, so a border reads neither as coastline (black) nor as part of
    # the data (constants and rationale at the top).
    borders.plot(
        ax=ax, color="0.5", linewidth=basin_border_lw, zorder=basin_border_zorder
    )
    coast.plot(ax=ax, color="black", linewidth=0.5, zorder=3.6)
    if origin_ring is not None:
        # Override: magenta origin ring over everything (constants and
        # rationale at the top).
        origin_ring.plot(
            ax=ax, color="magenta", linewidth=origin_ring_lw, zorder=origin_ring_zorder
        )
    lon_min_, lon_max_, lat_min_, lat_max_ = extent
    ax.set_xlim(lon_min_, lon_max_)
    ax.set_ylim(lat_min_, lat_max_)
    ax.set_aspect(1 / np.cos(np.radians(0.5 * (lat_min_ + lat_max_))))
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
# # Baltic-wide relative density

# %%
gdf_full = to_hex_gdf(binned, key)
print(f"Baltic: {share_outside_extent(gdf_full):.3f} % of the mapped weight outside the map extent")

fig, axes = map_grid(1, 2, baltic_extent)
hex_map(
    gdf_full, "percentage", axes[0, 0], baltic_extent,
    percentage_norm(gdf_full), coast_baltic, borders_baltic, title="percentage",
)
hex_map(
    gdf_full, "dilution", axes[0, 1], baltic_extent,
    dilution_norm(gdf_full), coast_baltic, borders_baltic, title="dilution",
)
fig_path = figure_dir / f"HexRelativeDensity_{regime}_{season}_r{hex_radius}m_{member_tag}.png"
# Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
fig.savefig(fig_path, dpi=FIGURE_DPI)
print(f"wrote {fig_path}")
plt.show()

export_geojson(gdf_full, f"025_{regime}_{season}_{member_tag}")

# %% [markdown]
# # German waters
#
# Same data and same normalisation as the Baltic figure — only the
# viewport changes, so the percentages still read as shares of the whole
# basin's particle-time.

# %%
fig, axes = map_grid(1, 2, de_extent)
hex_map(
    gdf_full, "percentage", axes[0, 0], de_extent,
    percentage_norm(gdf_full), coast_de, borders_de, title="percentage",
)
hex_map(
    gdf_full, "dilution", axes[0, 1], de_extent,
    dilution_norm(gdf_full), coast_de, borders_de, title="dilution",
)
fig_path = (
    figure_dir / f"HexRelativeDensityDE_{regime}_{season}_r{hex_radius}m_{member_tag}.png"
)
# Print-ready: full 180 mm page width at 300 dpi.
fig.savefig(fig_path, dpi=FIGURE_DPI)
print(f"wrote {fig_path}")
plt.show()

# %% [markdown]
# # Per origin subbasin
#
# One panel per HELCOM subbasin that seeds releases, each normalised over
# its own releases — the panel answers "where does *this* source's
# particle-time go?", not "how big is this source". Grids are split into
# figures of at most `max_panels_per_figure` panels so each map keeps a
# readable size at 180 mm page width.

# %%
origin_codes = sorted(
    int(c) for c in binned["origin_subbasin"].unique() if c >= 0
)
print(
    f"origin subbasins with releases ({len(origin_codes)}): "
    f"{', '.join(subbasin_id_to_name[c] for c in origin_codes)}"
)
print(
    f"origin -1 (no named subbasin), basin-wide maps only: "
    f"{binned.loc[binned['origin_subbasin'] < 0, 'weight'].sum():,.0f} weight"
)

origin_gdfs = {
    code: to_hex_gdf(binned[binned["origin_subbasin"] == code], key)
    for code in origin_codes
}
# Four columns: at three, a 12-panel grid on the tall Baltic extent overruns
# the page height.
ncols = 4
for i in range(0, len(origin_codes), max_panels_per_figure):
    chunk = origin_codes[i : i + max_panels_per_figure]
    nrows = int(np.ceil(len(chunk) / ncols))
    fig, axes = map_grid(nrows, ncols, baltic_extent)
    for j, (ax, code) in enumerate(zip(axes.flat, chunk)):
        gdf_sb = origin_gdfs[code]
        hex_map(
            gdf_sb, "percentage", ax, baltic_extent,
            percentage_norm(gdf_sb), coast_baltic, borders_baltic,
            origin_ring=rings_baltic.loc[[subbasin_id_to_name[code]]],
            title=subbasin_id_to_name[code],
            # The colour column is the same in every panel; naming it once
            # per figure, under the bottom row, keeps the grid uncluttered.
            cbar_label=j >= len(chunk) - ncols,
        )
    for ax in axes.flat[len(chunk):]:
        ax.set_visible(False)
    part = i // max_panels_per_figure + 1
    print(
        f"part {part}: mapped weight outside the map extent "
        + ", ".join(
            f"{subbasin_id_to_name[code]} {share_outside_extent(origin_gdfs[code]):.3f} %"
            for code in chunk
        )
    )
    fig_path = (
        figure_dir
        / f"HexRelativeDensityByOrigin_{regime}_{season}_r{hex_radius}m_{member_tag}_part{part}.png"
    )
    # Print-ready: full 180 mm page width at 300 dpi.
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path}")
    plt.show()

for code in origin_codes:
    export_geojson(
        origin_gdfs[code],
        f"025_{regime}_{season}_{member_tag}_{_slug(subbasin_id_to_name[code])}",
        origin_subbasin=subbasin_id_to_name[code],
    )

# %% [markdown]
# # Validation prints

# %%
print(f"regime={regime}, season={season} {season_months}, hex_radius={hex_radius} m")
print(f"member={member_tag}, age window [0, {max_age_days}) d, release years {pooled_years}")
print(f"  mapped weight: {gdf_full['weight'].sum():,.0f}")
print(f"  occupied target hexes: {len(gdf_full):,}")
print(
    f"  sentinel (-1) share of raw weight: "
    f"{100 * weight_sentinel / weight_raw:.4f} %"
)
print(
    f"  zero-water and sliver hexes (no dilution): "
    f"{int(gdf_full['dilution'].isna().sum()):,}"
)
print(f"  max percentage in one hex: {gdf_full['percentage'].max():.4f} %")
print(
    f"  top-10 hexes carry "
    f"{gdf_full['percentage'].nlargest(10).sum():.2f} % of particle-time"
)
print(f"  max dilution: {gdf_full['dilution'].max():.4g} % per km²")
print(f"  origin subbasins mapped: {len(origin_codes)}")
