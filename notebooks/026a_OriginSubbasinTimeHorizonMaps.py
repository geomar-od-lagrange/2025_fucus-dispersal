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
# # Time-horizon relative-density maps per origin subbasin
#
# 026 split by **origin** (HELCOM) subbasin: for each subbasin that seeds
# releases, the same elapsed-time-horizon relative-density maps 026
# produces, but restricted to trajectories released from that subbasin.
# Target hexes still range over the whole domain (a subbasin's particles
# disperse anywhere); only the release side is filtered.
#
# Two stores feed this, selected by the `member` parameter, and the value
# read from either is called `weight` from then on:
#
# | `member` | store | `weight` | origin subbasin |
# |---|---|---|---|
# | `""` | 024 counts (`HexAgg_counts_*`) | `n_obs`, every sample counts 1 | key `helcom_subbasin` of `release_hex` |
# | rate-model tag | 024f survocc (`HexAgg_survocc_*_<member>`) | `surv`, each sample weighted by its un-beached fraction `exp(−A)` | the store's `origin_subbasin` |
#
# Both are read over the same age window `[0, max_age_days)`. The
# subbasin id→name map lives in the key's JSON sidecar. Releases outside
# any named subbasin (origin -1) carry no origin and are reported, not
# mapped.
#
# Each origin is normalised over **its own** releases, so a panel answers
# "where does *this* source's particle-time go?", not "how big is this
# source". Every occupancy map (code: `dilution`) — the per-origin grids and
# the overview figures (one per `overview_horizons_days_csv` horizon, every
# origin's occupancy map on one page) — draws through the fixed log scale shared
# with 026 and 034, so a colour is the same mean particle
# density (km⁻²) of *that origin's* released particles in every panel.
#
# A horizon `T` is **cumulative**: every `age_bin` whose window starts
# before `T`, i.e. elapsed time in `[0, T)`. The map is therefore the
# particle-time the cloud has accumulated by `T`, not a 10-day snapshot at
# `T`.
#
# Two views per horizon:
#
# - `percentage` — 100 · weight(hex) / Σ weight, normalised **per horizon**
#   over the origin's particle-time still mapped (the shape of the cloud
#   present). Linear colour scale, one per figure.
# - mean particle density (`dilution`) — weight(hex) / the origin's released particle-time over
#   `[0, T)` (`N_released · T`) / water area (km², `water_area_m2` from the
#   024a key), labelled **mean particle density** (km⁻²): the
#   probability that one of the origin's released particles, observed at a
#   random moment of its first `T` days, is adrift (not beached) in that km². A transfer
#   function — times the origin's released biomass it
#   gives the time-mean biomass per km² over `[0, T)` — so beaching loss and domain exits lower
#   it, and Σ dilution · area ≤ 1. The fixed log scale shared by every
#   occupancy figure (`dilution_floor` to `dilution_top`, two classes per decade).

# %%
import json
import re
import unicodedata
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.ticker import FuncFormatter
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from shapely.geometry import MultiLineString, box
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
# Horizons of the overview figures (one figure per horizon, one occupancy
# panel per origin on a shared colour scale), in days: same rules as the map
# horizons.
overview_horizons_days_csv = "30,180"

# Origin subbasins to map, by HELCOM name (comma-separated). Empty ⇒ every
# named subbasin that seeds releases.
origin_subbasins_csv = ""

# Occupancy maps leave a hex blank (NaN `dilution`) when less than this
# fraction of its area is water: a sliver's tiny water area turns a few
# samples into an occupancy decades above its neighbours
# (docs/visualisations.md). Its percentage, and every non-occupancy product,
# keep it.
dilution_min_water_fraction = 0.1

# Floor and top of the density colour scale, mean particle density
# (km⁻²), whole decades. The same in every density figure
# (026, 026a, 034, 040): the authors' fixed scale, two classes per decade
# (docs/visualisations.md). Every hex with weight is drawn: values below the
# floor take the under colour, values above the top the over colour; white is
# "no particles", or a hex below `dilution_min_water_fraction` water.
dilution_floor = 1e-9
dilution_top = 1e-3

# Map extent (degrees), one for every map of the pipeline — the per-origin
# grids and the overview alike: the Baltic with the Belt Sea and Kattegat,
# North Sea cropped (docs/visualisations.md). Set all four to 0 to fall back
# to the key's full bounds.
extent_lon_min = 9.0
extent_lon_max = 30.7
extent_lat_min = 53.0
extent_lat_max = 66.0

# Origin ring (docs/visualisations.md "Origin ring"): the outline of the key
# hexes 024a assigns to the subbasin (`helcom_subbasin`, the assignment that
# makes a release's origin) and the mean particle density (dilution) maps
# colour, grown outward by this many hex radii so the ring runs just outside
# the origin's edge hexes instead of over them; 0 traces the edges.
origin_ring_buffer_hex_radii = 0.25

# Overview zoom (docs/visualisations.md, 026a "Overview"): 0 draws every
# overview panel on the shared extent; > 0 crops each panel to the bounding
# box of its hexes at or above `dilution_floor` and its origin ring, grown by
# this margin (km), padded to the shared extent's aspect ratio, with a scale
# bar. Set by the bottom regimes' overview runs, whose clouds stay near their
# origin.
overview_zoom_margin_km = 0.0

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
overview_horizons_days = [int(x) for x in overview_horizons_days_csv.split(",") if x]
assert max_age_days % age_bin_days == 0, (
    f"max_age_days {max_age_days} d is not a multiple of age_bin_days {age_bin_days} d"
)
for h in [*time_horizons_days, *overview_horizons_days]:
    assert h > 0, f"horizon {h} d holds no age bin"
    assert h % age_bin_days == 0, (
        f"horizon {h} d is not a multiple of age_bin_days {age_bin_days} d; "
        f"it would cut a bin in half"
    )
    assert h <= max_age_days, f"horizon {h} d is past max_age_days {max_age_days} d"
n_age_bins = max_age_days // age_bin_days

member_tag = member or "unweighted"
# Plain-language figure label: regime and weighting in the figure itself,
# no run keys (docs/visualisations.md "Labels in the figure").
REGIME_LABELS = {
    "surface": "surface",
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}
figure_label = f"{REGIME_LABELS.get(regime, regime)}, {'with' if member else 'without'} beaching"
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
# Origin ring: the panel's origin subbasin outlined in magenta (no magenta in
# turbo) over hexes, borders and coastline (docs/visualisations.md).
origin_ring_lw = 0.6
origin_ring_zorder = 3.7

origin_subbasins_filter = [s.strip() for s in origin_subbasins_csv.split(",") if s.strip()]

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
    f"dilution scale: {dilution_floor:g}–{dilution_top:g} km⁻² mean particle density, "
    f"{dilution_cmap.N} classes"
)

figure_dir = output_root / "Figures" / "026a"
figure_dir.mkdir(parents=True, exist_ok=True)
export_dir = output_root / "Exports" / "026a"
export_dir.mkdir(parents=True, exist_ok=True)


def _slug(name):
    """Filename-safe slug of a HELCOM subbasin name. NFKD + ASCII fold
    transliterates accents (Å → A) before collapsing every non-alphanumeric
    run to a single underscore."""
    ascii_name = unicodedata.normalize("NFKD", name).encode("ascii", "ignore").decode()
    return re.sub(r"[^0-9A-Za-z]+", "_", ascii_name).strip("_")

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
# per-`(origin_subbasin, age_bin, target_hex)` sums — a counts partition is O(10^8) rows, the reduction
# O(10^6). The season's release days and the age window are pushed into the
# parquet read as filters; the doy set is built per partition year so the
# month↔doy mapping is leap-correct, and a monthly survocc partition outside
# the season is not opened at all. The release year comes from the filename.
#
# Sentinel: `target_hex = -1` (no in-key position — the drifter left the
# BSH domain). Both stores hold water-seeded drifters only. Those rows carry
# no geometry and are excluded from the maps — numerator *and*
# normalisation denominator — and their share is reported.

# %%
key_path = store_root / f"HexAgg_key_r{hex_radius}m.parquet"
key = gpd.read_parquet(key_path)
subbasin_id_to_name = {
    int(k): v
    for k, v in json.loads(key_path.with_suffix(".json").read_text())["subbasin_id_to_name"].items()
}
subbasin_of_hex = key.set_index("hex_id")["helcom_subbasin"]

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
# Released particle-time per age bin and origin: every released water-seeded
# drifter contributes one sample per output step to age bin 0, sentinel rows
# included (024f's exact denominator, docs/survival_occupancy.md; the counts
# store holds the same identity). Horizon T releases
# this times T / age_bin_days.
released_per_bin = {}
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
            f, columns=["origin_subbasin", "target_hex", "age_bin", "surv", "occ"],
            filters=filters,
        )
        store_attrs.append(df.attrs)
        released_bin0 = df[df["age_bin"] == 0].groupby("origin_subbasin")["occ"].sum()
        df = df.drop(columns="occ").rename(columns={"surv": "weight"})
    else:
        df = pd.read_parquet(
            f, columns=["release_hex", "target_hex", "age_bin", "n_obs"], filters=filters
        )
        df["origin_subbasin"] = (
            subbasin_of_hex.reindex(df["release_hex"].to_numpy())
            .fillna(-1).astype("int64").to_numpy()
        )
        released_bin0 = df[df["age_bin"] == 0].groupby("origin_subbasin")["n_obs"].sum()
        df = df.rename(columns={"n_obs": "weight"})
    sentinel = df["target_hex"] < 0
    for code, n in released_bin0.items():
        released_per_bin[int(code)] = released_per_bin.get(int(code), 0.0) + float(n)
    weight_raw += float(df["weight"].sum())
    weight_sentinel += float(df.loc[sentinel, "weight"].sum())
    df = df[~sentinel]
    parts.append(
        df.groupby(["origin_subbasin", "age_bin", "target_hex"], as_index=False)["weight"].sum()
    )
    if len(df):
        pooled_years.add(year)
    print(f"  {f.name}: {len(df):,} in-season valid rows")
    del df, sentinel
if not parts:
    raise ValueError(f"no {season} partitions among {len(partitions)} on disk")
binned = (
    pd.concat(parts, ignore_index=True)
    .groupby(["origin_subbasin", "age_bin", "target_hex"], as_index=False)["weight"]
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
# is reported, not pooled.
pooled_years = sorted(pooled_years)
for y in sorted(set(partition_years) - set(pooled_years)):
    print(f"no {season} releases in {y}; dropped")
print(f"key: {len(key):,} hexes; season {season} (months {season_months}), "
      f"release years {pooled_years}")
print(f"{len(binned):,} (origin, age_bin, target) rows")
print(
    f"sentinel (-1) hexes excluded: {weight_sentinel:,.0f} of {weight_raw:,.0f} weight "
    f"({100 * weight_sentinel / weight_raw:.4f} %)"
)

# %% [markdown]
# # Resolve the origin subbasins to map
#
# `origin_subbasin` is -1 for releases whose hex sits outside every named
# HELCOM polygon (or is absent from the key); they carry no named origin, so
# they are reported here and dropped from the maps.

# %%
origin_codes_present = sorted(
    int(c) for c in binned["origin_subbasin"].unique() if c >= 0
)
name_to_id = {v: k for k, v in subbasin_id_to_name.items()}
unknown = [n for n in origin_subbasins_filter if n not in name_to_id]
if unknown:
    raise KeyError(f"unknown subbasin name(s) {unknown}; known: {sorted(name_to_id)}")
filter_ids = {name_to_id[n] for n in origin_subbasins_filter}
origin_codes = [c for c in origin_codes_present if not filter_ids or c in filter_ids]

print(
    f"origin subbasins to map ({len(origin_codes)}): "
    f"{', '.join(subbasin_id_to_name[c] for c in origin_codes)}"
)
print(
    f"excluded origin -1 (no named subbasin): "
    f"{binned.loc[binned['origin_subbasin'] < 0, 'weight'].sum():,.0f} weight"
)

# %% [markdown]
# # Relative density
#
# `to_hex_gdf` sums `weight` per target hex over a selected release set,
# joins the key geometry and derives both views: `percentage` normalised
# over the weight passed in (that horizon's own share of the particle-time
# present), `dilution` over the released particle-time `released` of the
# same release set and horizon. `released_of(code, h)` is an origin's.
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


def released_of(code, h):
    """Released particle-time (samples) of origin ``code`` over ``[0, h)``."""
    return released_per_bin[code] * h // age_bin_days


COLUMN_LABEL = {
    "percentage": "share of particle-time (%)",
    "dilution": "mean particle density (km⁻²)",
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
#
# Origin rings, one per subbasin; each per-origin panel draws its origin's:
# the key hexes of each subbasin that a mean particle density (dilution) map
# can colour (water fraction ≥ `dilution_min_water_fraction`; the land and
# sliver hexes the assignment also holds stay white, and a ring round them
# would float off the coloured edge), dissolved, grown by
# `origin_ring_buffer_hex_radii` (in EPSG:3035, metres), exterior only — no
# ring around the unassigned island hexes inside.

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


origin_rings = hex_origin_rings(key, origin_ring_buffer_hex_radii * hex_radius).clip(
    box(domain_lon_min, domain_lat_min, domain_lon_max, domain_lat_max)
)
print(f"origin rings: {len(origin_rings)} subbasins "
      f"(key hexes, +{origin_ring_buffer_hex_radii:g} hex radius)")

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


def hex_map(gdf, column, ax, norm, cmap=None, title=None, origin=None, extent=None):
    """Draw one relative-density panel: hex polygons through ``norm`` and
    ``cmap`` (None: the default colormap), coastline, and the ring of the
    ``origin`` subbasin (name; None: no ring), over ``extent``
    (lon_min, lon_max, lat_min, lat_max; None: the shared extent),
    all on a plain (non-cartopy) lon/lat axis. Everything is already
    EPSG:4326, so no reprojection can push hexes and coastline out
    of register. An empty ``gdf`` skips the hex layer and still renders the
    backdrop, keeping the grid layout stable. The colorbar is the caller's
    (one per figure, ``shared_colorbar``)."""
    lon_min, lon_max, lat_min, lat_max = extent or (
        domain_lon_min, domain_lon_max, domain_lat_min, domain_lat_max
    )
    # Only hexes touching the extent: off-extent patches still count in
    # constrained_layout's bounding box and push the title off the page.
    gdf = gdf.cx[lon_min:lon_max, lat_min:lat_max]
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
    if origin is not None:
        # Override: magenta origin ring over everything (constants and
        # rationale at the top).
        origin_rings.loc[[origin]].plot(
            ax=ax, color="magenta", linewidth=origin_ring_lw, zorder=origin_ring_zorder
        )
    ax.set_xlim(lon_min, lon_max)
    ax.set_ylim(lat_min, lat_max)
    # Top anchor: while fit_height measures, any spare cell height falls under
    # the map, so the title above it keeps its place and the layout responds
    # linearly to the figure height.
    ax.set_aspect(1 / np.cos(np.radians(0.5 * (lat_min + lat_max))), anchor="N")
    ax.set_xticks([])
    ax.set_yticks([])
    if title is not None:
        ax.set_title(title)


def below_floor_report(gdf):
    """Shares (%) of ``gdf``'s weight that the occupancy maps leave out:
    below the floor, and on zero-water or sliver hexes (no dilution)."""
    dilution = gdf["dilution"]
    return (
        gdf.loc[dilution < dilution_floor, "percentage"].sum(),
        gdf.loc[dilution.isna(), "percentage"].sum(),
    )


def export_geojson(gdf, name, **extra_columns):
    """Write one map product as GeoJSON for collaborators (EPSG:4326, hex
    geometry + the value columns)."""
    out = gdf[["hex_id", "geometry", "weight", "percentage", "dilution"]].assign(**extra_columns)
    path = export_dir / f"{name}.geojson"
    out.to_file(path, driver="GeoJSON")
    print(f"wrote {path}")


# %% [markdown]
# # Map per origin subbasin
#
# One figure per (origin subbasin, view) — the 026 horizon grid restricted
# to that subbasin's releases. Horizon `T` keeps every `age_bin` whose
# 10-day window starts before `T` (elapsed time in `[0, T)`), so the panels
# nest. Percentage and occupancy go to separate figures rather than one
# eight-panel grid, so each map keeps a readable size at 180 mm page width.
# One colour scale and one colorbar per figure: `percentage` linear from 0
# to the 99th percentile pooled over the panels (a few hexes sit decades
# above the bulk; the over-range arrow marks the saturation), `dilution` the
# fixed log scale, below-floor hexes in the under colour.

# %%
ncols = 2
nrows = int(np.ceil(len(time_horizons_days) / ncols))

for code in origin_codes:
    name = subbasin_id_to_name[code]
    binned_sb = binned[binned["origin_subbasin"] == code]
    gdfs = {
        h: to_hex_gdf(
            binned_sb[binned_sb["age_bin"] * age_bin_days < h], key, released_of(code, h)
        )
        for h in time_horizons_days
    }
    if all(g.empty for g in gdfs.values()):
        print(f"{name}: no occupied target hexes — skipping")
        continue
    print(
        f"{name}: mapped weight outside the map extent "
        + ", ".join(f"{h} d {share_outside_extent(gdfs[h]):.3f} %" for h in time_horizons_days)
    )
    # Σ mapped weight / released particle-time: what beaching (survival
    # weights) and domain exits have taken from this origin by T.
    print(
        f"{name}: remaining / released "
        + ", ".join(
            f"{h} d {gdfs[h]['weight'].sum() / released_of(code, h):.4f}"
            for h in time_horizons_days
        )
    )
    print(
        f"{name}: weight below the dilution floor "
        + ", ".join(f"{h} d {below_floor_report(gdfs[h])[0]:.3f} %" for h in time_horizons_days)
    )
    percentage_all = pd.concat([gdfs[h]["percentage"] for h in time_horizons_days])
    views = {
        "percentage": (
            Normalize(vmin=0, vmax=percentage_all.quantile(0.99)), None, "max", {},
        ),
        "dilution": (dilution_norm, dilution_cmap, "both", {"format": decade_format}),
    }
    for column, (norm, cmap, extend, colorbar_kwargs) in views.items():
        fig, axes = map_grid(nrows, ncols)
        fig.suptitle(f"{figure_label}; origin: {name}")
        for ax, h in zip(axes.flat, time_horizons_days):
            hex_map(gdfs[h], column, ax, norm, cmap=cmap, title=f"{h} d", origin=name)
        for ax in axes.flat[len(time_horizons_days):]:
            ax.set_visible(False)
        shared_colorbar(fig, axes, norm, cmap, COLUMN_LABEL[column], extend, **colorbar_kwargs)
        fig_path = (
            figure_dir
            / f"OriginSubbasinTimeHorizonMaps_{regime}_{season}_r{hex_radius}m_{member_tag}"
            f"_{_slug(name)}_{column}.png"
        )
        fit_height(fig, axes)
        # Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
        fig.savefig(fig_path, dpi=FIGURE_DPI)
        print(f"wrote {fig_path} ({fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
        plt.show()
    for h in time_horizons_days:
        export_geojson(
            gdfs[h], f"026a_{regime}_{season}_{member_tag}_T{h}d_{_slug(name)}",
            origin_subbasin=name,
        )

# %% [markdown]
# # Overview: every origin on one page
#
# One figure per `overview_horizons_days` horizon: one occupancy panel per
# origin subbasin in a 4-column grid, panel title = origin name, panels
# ordered geographically from the entrance (Kattegat) to the north-east.
# Each panel is still normalised over its own origin's releases, and every
# panel draws through the fixed log scale under a single colorbar for
# the whole figure, so a colour means the same mean particle
# density (km⁻²) of an origin's released particles in every panel — and in every other occupancy figure
# — and a compact cloud reads directly against a spread-out one. Hexes below
# `dilution_floor` take the under colour; the share of each origin's weight
# they hold is printed.
#
# Panels share the extent of every other map, unless
# `overview_zoom_margin_km` > 0: then each panel is cropped to the bounding
# box of its hexes at or above `dilution_floor` and its origin ring, grown by
# that margin, padded to the shared extent's aspect (so the grid stays
# regular), shifted inside the shared extent, and gets a scale bar on its
# clearest spot (corners first, then edge midpoints).

# %%
# West → east, south → north: entrance, western Baltic, Baltic Proper, gulfs,
# Bothnia. Origins not listed here are appended in code order.
OVERVIEW_ORDER = [
    "Kattegat", "The Sound", "Great Belt", "Kiel Bay", "Bay of Mecklenburg",
    "Arkona Basin", "Bornholm Basin", "Gdansk Basin", "Eastern Gotland Basin",
    "Western Gotland Basin", "Gulf of Riga", "Northern Baltic Proper",
    "Gulf of Finland", "Åland Sea", "Bothnian Sea", "The Quark",
]
overview_codes = [name_to_id[n] for n in OVERVIEW_ORDER if name_to_id[n] in origin_codes]
overview_codes += [c for c in origin_codes if c not in overview_codes]
overview_ncols = 4
overview_nrows = int(np.ceil(len(overview_codes) / overview_ncols))

KM_PER_DEG_LAT = 111.32


def zoom_extent(gdf, origin, margin_km):
    """(lon_min, lon_max, lat_min, lat_max) of the panel: the bounding box of
    ``gdf``'s hexes at or above `dilution_floor` and the ``origin``'s ring
    (name), grown by ``margin_km`` and padded symmetrically to the shared
    extent's aspect, in the plot's frame (lon scaled by cos of the panel's
    mid-latitude).
    The box is shifted inside the shared extent; one that cannot fit is the
    shared extent itself (which has that aspect)."""
    lon_min, lat_min, lon_max, lat_max = pd.concat([
        gdf.loc[gdf["dilution"] >= dilution_floor, "geometry"], origin_rings.loc[[origin]],
    ]).total_bounds
    coslat = np.cos(np.radians(0.5 * (lat_min + lat_max)))
    half_h = 0.5 * (lat_max - lat_min) + margin_km / KM_PER_DEG_LAT
    half_w = 0.5 * (lon_max - lon_min) + margin_km / (KM_PER_DEG_LAT * coslat)
    lon_c, lat_c = 0.5 * (lon_min + lon_max), 0.5 * (lat_min + lat_max)
    # Pad the short side; shifting changes the mid-latitude and so the
    # lon scale, hence a few passes until the aspect holds.
    for _ in range(5):
        half_h = max(half_h, half_w * coslat / domain_aspect)
        if 2 * half_h >= domain_lat_max - domain_lat_min:
            return None
        lat_c = np.clip(lat_c, domain_lat_min + half_h, domain_lat_max - half_h)
        coslat = np.cos(np.radians(lat_c))
        half_w = max(half_w, half_h * domain_aspect / coslat)
        if abs(half_w * coslat / half_h - domain_aspect) < 1e-6:
            break
    if 2 * half_w >= domain_lon_max - domain_lon_min:
        return None
    lon_c = np.clip(lon_c, domain_lon_min + half_w, domain_lon_max - half_w)
    return (lon_c - half_w, lon_c + half_w, lat_c - half_h, lat_c + half_h)


# Scale-bar spots in order of preference: corners, then edge midpoints.
SCALE_BAR_LOCS = [
    "lower right", "lower left", "upper right", "upper left",
    "lower center", "upper center", "center right", "center left",
]


def scale_bar(ax, gdf, origin):
    """A 100 km bar (50 km on panels under 400 km wide), its length in
    degrees of longitude at the latitude of its own box (the plot frame is
    scaled at mid-latitude), on the clearest spot: of `SCALE_BAR_LOCS`, the
    first whose drawn bar + label box (padded by 2 pt) covers the least ink,
    i.e. area of drawn hexes plus coast, border and ``origin`` ring (name)
    strokes taken as 2 pt wide; the label above the bar on the top edge.
    Call once the layout is final (after ``fit_height``): the box is
    measured in the drawn figure."""
    lon_min, lon_max = ax.get_xlim()
    lat_min, lat_max = ax.get_ylim()
    width_km = (lon_max - lon_min) * KM_PER_DEG_LAT * np.cos(np.radians(0.5 * (lat_min + lat_max)))
    length_km = 100 if width_km >= 400 else 50
    hexes = gdf.loc[gdf["dilution"].notna(), "geometry"].to_numpy()
    lines = np.concatenate([
        coast.to_numpy(), basin_borders.to_numpy(), origin_rings.loc[[origin]].to_numpy(),
    ])
    renderer = ax.figure.canvas.get_renderer()
    to_data = ax.transData.inverted()
    pad_px = 2 * ax.figure.dpi / 72
    stroke = to_data.transform((pad_px, 0))[0] - to_data.transform((0, 0))[0]

    def bar(loc, lat):
        return AnchoredSizeBar(
            ax.transData, length_km / (KM_PER_DEG_LAT * np.cos(np.radians(lat))),
            f"{length_km} km", loc,
            # Override: no frame (the default white box hides hexes) and small
            # label text, sized to a 45 mm panel; on the top edge the label
            # goes above the bar, so the bar does not merge with the frame.
            frameon=False, fontproperties={"size": "small"},
            label_top=loc.startswith("upper"),
        )

    def footprint(artist):
        ax.add_artist(artist)
        extents = to_data.transform_bbox(artist.get_window_extent(renderer).padded(pad_px)).extents
        artist.remove()
        return box(*extents)

    def placed(loc):
        # Measure at mid-panel latitude, then rebuild at the box's own one.
        lat = footprint(bar(loc, 0.5 * (lat_min + lat_max))).centroid.y
        return bar(loc, lat), footprint(bar(loc, lat))

    def ink(spot):
        return (
            shapely.area(shapely.intersection(hexes, spot)).sum()
            + shapely.area(shapely.buffer(shapely.intersection(lines, spot), stroke)).sum()
        )

    candidates = [placed(loc) for loc in SCALE_BAR_LOCS]
    artist, spot = min(candidates, key=lambda c: ink(c[1]))
    ax.add_artist(artist)
    return ink(spot)


for h in overview_horizons_days:
    gdfs = {
        code: to_hex_gdf(
            binned[(binned["origin_subbasin"] == code) & (binned["age_bin"] * age_bin_days < h)],
            key, released_of(code, h),
        )
        for code in overview_codes
    }
    extents = {}
    if overview_zoom_margin_km > 0:
        for code in overview_codes:
            extents[code] = zoom_extent(
                gdfs[code], subbasin_id_to_name[code], overview_zoom_margin_km
            )
            print(f"  {h} d {subbasin_id_to_name[code]}: zoom to "
                  + ("the shared extent (the reached area spans it)" if extents[code] is None
                     else "lon {:.2f}–{:.2f}, lat {:.2f}–{:.2f}".format(*extents[code])))
    fig, axes = map_grid(overview_nrows, overview_ncols)
    for ax, code in zip(axes.flat, overview_codes):
        hex_map(
            gdfs[code], "dilution", ax, dilution_norm, cmap=dilution_cmap,
            origin=subbasin_id_to_name[code], extent=extents.get(code),
        )
        # Panel titles one step below the default size: at four maps per
        # 180 mm row the longest HELCOM names would run into the neighbours.
        ax.set_title(subbasin_id_to_name[code], fontsize="medium")
    for ax in axes.flat[len(overview_codes):]:
        ax.set_visible(False)
    shared_colorbar(
        fig, axes, dilution_norm, dilution_cmap, COLUMN_LABEL["dilution"], "both",
        format=decade_format,
    )
    fig.suptitle(f"{figure_label}; by origin subbasin, ages < {h} d")
    fig_path = (
        figure_dir
        / f"OriginSubbasinOverview_{regime}_{season}_r{hex_radius}m_{member_tag}_T{h}d_dilution.png"
    )
    fit_height(fig, axes)
    if overview_zoom_margin_km > 0:
        for ax, code in zip(axes.flat, overview_codes):
            covered = scale_bar(ax, gdfs[code], subbasin_id_to_name[code])
            if covered > 0:
                print(f"  {h} d {subbasin_id_to_name[code]}: no clear scale-bar spot, "
                      f"least-covered one has {covered:.2e} deg² of ink")
    # Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path} ({fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
    plt.show()
    # Per origin: the share of the origin's particle-time below the floor
    # (under colour) and on zero-water or sliver hexes (NaN dilution, not
    # drawn), and the share of the mapped weight outside the map extent.
    outside = {code: share_outside_extent(gdfs[code]) for code in overview_codes}
    for code in overview_codes:
        below, no_water = below_floor_report(gdfs[code])
        print(
            f"    {subbasin_id_to_name[code]}: {below:.2f} % below floor, "
            f"{no_water:.2f} % on zero-water and sliver hexes (no dilution), "
            f"{outside[code]:.3f} % of the mapped weight outside the map extent, "
            f"remaining / released {gdfs[code]['weight'].sum() / released_of(code, h):.4f}"
        )
    below_all = {code: below_floor_report(gdfs[code])[0] for code in overview_codes}
    print(
        f"  {h} d: weight below the dilution floor at most "
        f"{max(below_all.values()):.3f} % ({subbasin_id_to_name[max(below_all, key=below_all.get)]}), "
        f"mean over origins {np.mean(list(below_all.values())):.3f} %, "
        f"above the top at most "
        f"{max(g.loc[g['dilution'] > dilution_top, 'percentage'].sum() for g in gdfs.values()):.3f} %"
    )
    # Over colour per origin: the share of its weight and of its hexes with
    # dilution above the top (each origin normalised by its own releases, so
    # release-site hexes can exceed a top set on the basin-wide maps).
    over = {
        code: (
            gdfs[code].loc[gdfs[code]["dilution"] > dilution_top, "percentage"].sum(),
            100 * (gdfs[code]["dilution"].dropna() > dilution_top).mean(),
        )
        for code in overview_codes
    }
    worst_over = max(over, key=lambda c: over[c][0])
    print(
        f"  {h} d: above the top at most {over[worst_over][0]:.1f} % of an origin's weight "
        f"in {over[worst_over][1]:.2f} % of its hexes ({subbasin_id_to_name[worst_over]}); "
        f"hex share above the top at most {max(v[1] for v in over.values()):.2f} %"
    )
    worst = max(outside, key=outside.get)
    print(
        f"  {h} d: mapped weight outside the map extent at most {outside[worst]:.3f} % "
        f"({subbasin_id_to_name[worst]})"
    )

# %% [markdown]
# # Validation prints

# %%
print(f"regime={regime}, season={season} {season_months}, hex_radius={hex_radius} m")
print(f"member={member_tag}, age_bin_days={age_bin_days}, max_age_days={max_age_days}")
print(f"release years pooled: {pooled_years}")
print(f"sentinel (-1) share of raw weight: {100 * weight_sentinel / weight_raw:.4f} %")
print(f"origin subbasins mapped: {len(origin_codes)}")
longest = max(time_horizons_days)
for code in origin_codes:
    binned_sb = binned[
        (binned["origin_subbasin"] == code) & (binned["age_bin"] * age_bin_days < longest)
    ]
    gdf_sb = to_hex_gdf(binned_sb, key, released_of(code, longest))
    print(
        f"  {subbasin_id_to_name[code]} (to {longest} d): "
        f"{len(gdf_sb):,} occupied target hexes, "
        f"sum(weight)={binned_sb['weight'].sum():,.0f}, "
        f"max percentage={gdf_sb['percentage'].max():.4f} %"
    )
