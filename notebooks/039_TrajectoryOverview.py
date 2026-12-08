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
# # Trajectory overview: matched tracks of two regimes on one map
#
# An illustration of the run setup: `n_tracks` full trajectories (hourly
# positions, release to `max_age_days`) per regime, overlaid on one map with
# the model coastline and `006`'s subbasin borders, one default-cycle colour
# per regime.
#
# **Sampling.** Releases are matched on the release date (zarr name) and
# the trajectory index. `010` seeds `particles_per_cell` particles per
# release cell in a fixed cell order, so index `i` is the same release cell
# and slot in every regime; the within-cell position is jittered by each
# run's own RNG, so matched tracks start in the same cell, not at the same
# point. A pair is eligible when it is a real drifter (`land_seed == 0`) in
# every regime. No stranding is applied: tracks run their full length.
#
# **Read cost.** The zarrs are chunked along `trajectory`, so a scattered
# pick reads whole chunks. Per release date one trajectory chunk is drawn
# with probability proportional to its eligible count (cluster sampling),
# and the `n_tracks` pairs are drawn uniformly from the eligible pairs of
# the drawn chunks: one chunk column per file and regime.
#
# Reads `land_seed`, `lon` and `lat` of the trajectory zarrs, the data
# twin's coastline and `006`'s subbasin borders; no Dask cluster.

# %%
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from shapely.geometry import box
from shapely.ops import unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the trajectory zarrs and the 006 borders; write root for the
# figure.
output_root = "../output"
# Read root of the data twin: the BSH static grid and wet-cell coastline.
data_root = "../data"
# Regimes overlaid, comma-separated; drawn in this order (first = bottom),
# coloured C0, C1, ... of the default cycle.
regimes_csv = "surface_stokes,bottom_ub49"
# Release years pooled: "first-last" (inclusive) or a single year, as 026.
release_years = "2016-2024"
# Matched pairs drawn (tracks per regime).
n_tracks = 3000
# Track length from release (days); obs are hourly.
max_age_days = 180
# Track line width (pt) and alpha; see the figure cell for the rationale.
line_lw = 0.12
line_alpha = 0.7
# RNG seed of the chunk and pair draws.
seed = 20261208
# Trajectory chunk of the 010 zarrs (the cluster-sampling unit).
traj_chunk = 10000
# Reader threads (blosc releases the GIL).
n_workers = 6

# Map extent (degrees), as 026.
lon_min = 9.0
lon_max = 30.7
lat_min = 53.0
lat_max = 66.0
# Subbasin borders: width (pt) and zorder, as every map.
basin_border_lw = 1.1
basin_border_zorder = 3.5
# Release-site rings, as Fig 1 (033): hollow magenta circles, one per
# REDLIST release cell; rationale in docs/visualisations.md (033).
release_marker_color = "magenta"
release_marker_size = 2.5
release_marker_lw = 0.4

# %%
t_start = time.time()
output_root = Path(output_root)
data_root = Path(data_root)
regimes = regimes_csv.split(",")
first_year, _, last_year = release_years.partition("-")
years_read = range(int(first_year), int(last_year or first_year) + 1)
max_age_h = max_age_days * 24

REGIME_LABELS = {
    "surface_stokes": "surface + Stokes drift",
    "surface": "surface",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}

# Print-ready: 180 mm page width; 600 dpi, not 300 (see the figure cell).
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_DPI = 600

figure_dir = output_root / "Figures" / "039"
figure_dir.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# # Matched releases

# %%
files = {}
for r in regimes:
    files[r] = {}
    for year in years_read:
        for z in sorted((output_root / "Trajectories" / r / str(year)).glob("*.zarr")):
            files[r][z.name.split("_")[2]] = z
dates = sorted(set.intersection(*(set(f) for f in files.values())))
print(
    f"release dates: {len(dates)} common; unmatched per regime "
    + str({r: len(files[r]) - len(dates) for r in regimes})
)


# %%
def read_land_seed(date):
    return [xr.open_zarr(files[r][date]).land_seed.values for r in regimes]


with ThreadPoolExecutor(n_workers) as ex:
    land_seed = list(ex.map(read_land_seed, dates))
print(f"land_seed read: {time.time() - t_start:.0f} s")

# %% [markdown]
# # Draw the matched pairs

# %%
rng = np.random.default_rng(seed)
print(f"RNG seed: {seed}")
n_traj_total = 0
n_real = dict.fromkeys(regimes, 0)
n_all_real = 0
pool = []  # (date index, trajectory index) of eligible pairs in the drawn chunks
for di, seeds in enumerate(land_seed):
    assert len({s.size for s in seeds}) == 1, dates[di]
    n_traj_total += seeds[0].size
    for r, s in zip(regimes, seeds):
        n_real[r] += int((s == 0).sum())
    elig = np.flatnonzero(np.logical_and.reduce([s == 0 for s in seeds]))
    n_all_real += elig.size
    counts = np.bincount(elig // traj_chunk)
    c = rng.choice(counts.size, p=counts / counts.sum())
    e = elig[elig // traj_chunk == c]
    pool.append(np.stack([np.full(e.size, di), e], axis=1))
pool = np.concatenate(pool)
pick = pool[np.sort(rng.choice(len(pool), n_tracks, replace=False))]
print(
    f"trajectories per regime: {n_traj_total:,}; real drifters "
    + ", ".join(f"{r} {n:,}" for r, n in n_real.items())
    + f"; real in all regimes: {n_all_real:,}"
)
print(f"eligible pairs in the drawn chunks: {len(pool):,}; drawn: {len(pick):,}")

# %%
picked_dates = np.array([dates[di] for di in pick[:, 0]])
per_date = np.unique(pick[:, 0], return_counts=True)[1]
print(
    f"release dates contributing: {per_date.size}; pairs per date "
    f"min {per_date.min()} / median {int(np.median(per_date))} / max {per_date.max()}"
)
years, n_year = np.unique([d[:4] for d in picked_dates], return_counts=True)
print("pairs per release year:", dict(zip(years.tolist(), n_year.tolist())))
season = np.array(["DJF", "DJF", "MAM", "MAM", "MAM", "JJA", "JJA", "JJA", "SON", "SON", "SON", "DJF"])[
    np.array([int(d[4:6]) for d in picked_dates]) - 1
]
seasons, n_season = np.unique(season, return_counts=True)
print("pairs per release season:", dict(zip(seasons.tolist(), n_season.tolist())))


# %% [markdown]
# # Read the tracks

# %%
def read_tracks(di):
    idx = pick[pick[:, 0] == di, 1]
    out = []
    for r in regimes:
        ds = xr.open_zarr(files[r][dates[di]])[["lon", "lat"]].isel(
            trajectory=idx, obs=slice(0, max_age_h + 1)
        )
        out.append(np.stack([ds.lon.values, ds.lat.values], axis=-1).astype(np.float32))
    return out


with ThreadPoolExecutor(n_workers) as ex:
    res = list(ex.map(read_tracks, np.unique(pick[:, 0])))
tracks = {r: np.concatenate([x[i] for x in res]) for i, r in enumerate(regimes)}
print(f"tracks read: {time.time() - t_start:.0f} s")
for r, a in tracks.items():
    n_valid = np.isfinite(a[..., 0]).sum(axis=1)
    print(
        f"{r}: {a.shape[0]} tracks x {a.shape[1]} obs; valid obs per track "
        f"min {n_valid.min()} / median {int(np.median(n_valid))}"
    )

# %% [markdown]
# # Map backdrop
#
# The model coastline (fine grid first, coarse outside it; 026's "Map
# backdrop") and 006's subbasin borders, clipped to the extent.

# %%
h0_fine = xr.open_dataset(data_root / "bsh_hbmnoku_static/static_file_fine/H0_file_fine.nc").H0
wet = gpd.read_file(data_root / "bsh_hbmnoku_static/coastline.geojson")
dlon = abs(float(h0_fine.lon.diff("lon").mean()))
dlat = abs(float(h0_fine.lat.diff("lat").mean()))
fine_bbox = box(
    float(h0_fine.lon.min()) - 0.5 * dlon,
    float(h0_fine.lat.min()) - 0.5 * dlat,
    float(h0_fine.lon.max()) + 0.5 * dlon,
    float(h0_fine.lat.max()) + 0.5 * dlat,
)
wet_fine_first = unary_union([
    unary_union(wet.loc[wet["grid"] == "fine", "geometry"].tolist()),
    unary_union(wet.loc[wet["grid"] == "coarse", "geometry"].tolist()).difference(fine_bbox),
])
extent_box = box(lon_min, lat_min, lon_max, lat_max)
coast = (
    gpd.GeoSeries([wet_fine_first], crs="EPSG:4326").boundary
    .difference(fine_bbox.exterior.buffer(1e-3))
    .clip(extent_box)
)
basin_borders = gpd.read_file(
    output_root / "SubbasinBorders" / "subbasin_borders.geojson"
).geometry.clip(extent_box)
release_pt = gpd.read_file(
    data_root / "helcom_fucus_redlist" / "fucus_release_points.geojson"
).representative_point()
print(f"release cells: {len(release_pt):,}")

# %% [markdown]
# # Figure

# %%
aspect = (lon_max - lon_min) * np.cos(np.radians(0.5 * (lat_min + lat_max))) / (lat_max - lat_min)
fig, ax = plt.subplots(layout="constrained")
fig.set_size_inches(FIGURE_WIDTH_IN, FIGURE_WIDTH_IN / aspect)
for i, r in enumerate(regimes):
    # Override: 1-px lines (0.12 pt at 600 dpi), mostly opaque, so each of
    # the n_tracks tracks stays a visible line (docs/visualisations.md).
    ax.add_collection(LineCollection(
        list(tracks[r]), colors=f"C{i}", linewidths=line_lw, alpha=line_alpha, zorder=2,
    ))
# Override: mid-grey borders under the black coastline (026 rationale)
basin_borders.plot(ax=ax, color="0.5", linewidth=basin_border_lw, zorder=basin_border_zorder)
coast.plot(ax=ax, color="black", linewidth=0.5, zorder=3.6)
# Hollow magenta rings at the release cells, over the tracks (033 style)
ax.plot(
    release_pt.x, release_pt.y, linestyle="none", marker="o",
    markersize=release_marker_size, markerfacecolor="none",
    markeredgecolor=release_marker_color, markeredgewidth=release_marker_lw,
    zorder=3,
)
ax.set_xlim(lon_min, lon_max)
ax.set_ylim(lat_min, lat_max)
ax.set_aspect(1 / np.cos(np.radians(0.5 * (lat_min + lat_max))), anchor="N")
ax.set_xticks([])
ax.set_yticks([])
ax.legend(
    handles=[Line2D([], [], color=f"C{i}", label=REGIME_LABELS[r]) for i, r in enumerate(regimes)],
    loc="upper left",
)

# Shrink the figure height until the map fills its cell width (026).
for _ in range(5):
    fig.draw_without_rendering()
    w_in, h_in = fig.get_size_inches()
    cell, drawn = ax.get_position(original=True), ax.get_position()
    corr = cell.width * drawn.height / drawn.width * h_in - cell.height * h_in
    if abs(corr) < 0.5 / FIGURE_DPI:
        break
    fig.set_size_inches(w_in, h_in + corr)

fig_path = figure_dir / f"TrajectoryOverview_{'_'.join(regimes)}_n{n_tracks}.png"
# 600 dpi, not 300: 1-px lines at 300 dpi would be 0.24 pt; thinner lines
# render as antialiasing haze (docs/visualisations.md).
fig.savefig(fig_path, dpi=FIGURE_DPI)
w_px, h_px = fig.get_size_inches() * FIGURE_DPI
print(f"wrote {fig_path} ({w_px:.0f}x{h_px:.0f} px, {fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
print(f"runtime {time.time() - t_start:.0f} s")
