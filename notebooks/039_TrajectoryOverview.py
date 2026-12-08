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
# per regime, each cut at a beaching time drawn from the production
# beaching model and marked with a dot there.
#
# **Sampling.** Releases are matched on the release date (zarr name) and
# the trajectory index. `010` seeds `particles_per_cell` particles per
# release cell in a fixed cell order, so index `i` is the same release cell
# and slot in every regime; the within-cell position is jittered by each
# run's own RNG, so matched tracks start in the same cell, not at the same
# point. A pair is eligible when its index is in the `024d` beaching-forcing
# sidecar of every regime: the sidecar's `trajectory` coordinate lists the
# real drifters (`land_seed == 0`, finite release position) of its source
# zarr, the drifter set every beaching store counts.
#
# **Beaching cut.** Per track, `W(h) = exp(−A(h))` is the surviving
# (un-beached) fraction after hour `h` under the rate-model `member`, `A`
# the running sum of 024e's per-hour exponent, rebuilt from the sidecar with
# 024e's code. The beaching time `T*` has `P(T* > h) = W(h)`; inverse-
# transform sampling draws `u ~ U(0, 1)` per track and sets `T*` to the first
# hour with `W(h) < u`. The track is drawn to `T*` with a dot there (the
# hour and position where 024e books the beached weight); a track with
# `W ≥ u` over the whole window runs to `max_age_days`.
#
# **Read cost.** The zarrs are chunked along `trajectory`, so a scattered
# pick reads whole chunks. Per release date one trajectory chunk is drawn
# with probability proportional to its eligible count (cluster sampling),
# and the `n_tracks` pairs are drawn uniformly from the eligible pairs of
# the drawn chunks: one chunk column per file and regime.
#
# Reads `lon` and `lat` of the trajectory zarrs, `w_on`, `dist` and `ff` of
# the matching sidecars, one 024e partition per regime (validation), 029's
# beached curve, the data twin's coastline and `006`'s subbasin borders; no
# Dask cluster.

# %%
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from shapely.geometry import box
from shapely.ops import unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the trajectory zarrs, the 024d sidecars, the 024e store, the
# 029 export and the 006 borders; write root for the figure.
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
# RNG seed of the chunk, pair and beaching (u) draws.
seed = 20261208
# Trajectory chunk of the 010 zarrs (the cluster-sampling unit).
traj_chunk = 10000
# Reader threads (blosc and zstd release the GIL).
n_workers = 10

# --- beaching cut: 024e's rate model, production member ---
# Rate-model member (docs/beaching.md); the tag built from the parameters
# below with 024e's code must equal it.
member = "step_wc0p1_ts3_tcinf_tf1_tw0_b750"
w_c = 0.1
tau_strong_hours = 3.0
tau_calm_days = 0.0
delta = 0.0
band_m = 750.0
trap_flat = 1.0
trap_wall = 0.0
# Sidecar cadence (hours), as 024e.
output_dt_hours = 1
# Hex radius of the sidecars and the 024e store checked against.
hex_radius = 6000
# Beaching dots: regime colour, thin black edge; see the figure cell.
beach_marker_size = 1.5
beach_marker_lw = 0.15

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

# Member tag, as 024e builds it; must name the rate-model point above.
member_tag = (
    f"step_wc{w_c:g}_ts{tau_strong_hours:g}"
    f"_tc{f'{tau_calm_days:g}' if tau_calm_days > 0 else 'inf'}"
    + (f"_d{delta:g}" if delta > 0 else "")
    + (f"_tf{trap_flat:g}_tw{trap_wall:g}"
       if (trap_flat != 1.0 or trap_wall != 1.0) else "")
    + (f"_b{band_m:g}" if band_m != 2000.0 else "")
).replace(".", "p")
assert member_tag == member, (member_tag, member)
print(f"member: {member}")

# %% [markdown]
# # Matched releases
#
# A release date counts when every regime has its trajectory zarr and the
# 024d sidecar of the same stem.

# %%
files = {}
sidecars = {}
for r in regimes:
    files[r] = {}
    sidecars[r] = {}
    for year in years_read:
        for z in sorted((output_root / "Trajectories" / r / str(year)).glob("*.zarr")):
            sc = output_root / "BeachingForcing" / r / str(year) / z.name
            if sc.exists():
                files[r][z.name.split("_")[2]] = z
                sidecars[r][z.name.split("_")[2]] = sc
            else:
                print(f"no sidecar, dropped: {r}/{z.name}")
dates = sorted(set.intersection(*(set(f) for f in files.values())))
print(
    f"release dates: {len(dates)} common; unmatched per regime "
    + str({r: len(files[r]) - len(dates) for r in regimes})
)


# %%
def read_real(date):
    # The sidecar's trajectory coord: indices of the real drifters of the
    # source zarr, ascending. Pairing by index means "same release cell" only
    # if every regime's zarr holds the same trajectories.
    n_traj = {xr.open_zarr(files[r][date]).sizes["trajectory"] for r in regimes}
    assert len(n_traj) == 1, (date, n_traj)
    return [xr.open_zarr(sidecars[r][date]).trajectory.values for r in regimes]


with ThreadPoolExecutor(n_workers) as ex:
    real = list(ex.map(read_real, dates))
print(f"sidecar trajectory coords read: {time.time() - t_start:.0f} s")

# %% [markdown]
# # Draw the matched pairs

# %%
rng = np.random.default_rng(seed)
print(f"RNG seed: {seed}")
n_real = dict.fromkeys(regimes, 0)
n_all_real = 0
pool = []  # (date index, trajectory index) of eligible pairs in the drawn chunks
for di, idx in enumerate(real):
    for r, i in zip(regimes, idx):
        n_real[r] += i.size
    elig = idx[0]
    for i in idx[1:]:
        elig = np.intersect1d(elig, i)
    n_all_real += elig.size
    counts = np.bincount(elig // traj_chunk)
    c = rng.choice(counts.size, p=counts / counts.sum())
    e = elig[elig // traj_chunk == c]
    pool.append(np.stack([np.full(e.size, di), e], axis=1))
pool = np.concatenate(pool)
pick = pool[np.sort(rng.choice(len(pool), n_tracks, replace=False))]
# One beaching draw per track and regime, after the pick so the pick does
# not depend on it; regimes draw independently.
u = rng.random((len(regimes), n_tracks))
print(
    "real drifters "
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
# # Survival per track
#
# 024e's per-step exponent, copied (notebooks own their utilities): inside
# the near-shore band `1/τ = 1/τ_calm + trap · r(w_on) / τ_strong`, else 0;
# `a = Δt/τ`. `A = cumsum(a)` over the half-open window
# `[0, max_age_days)` in hours, and `W = exp(−A)`.

# %%
def beaching_exponent(w_on, dist, ff):
    """Per-step beaching exponent `a = Δt/τ` from the sidecar ingredients.

    Returns `(in_band, r, a)` — the band gate, the forcing ramp (the share of
    the strong-wave rate that is on), and the per-step exponent, all
    `(trajectory, obs)`.
    """
    in_band = (dist.astype("int16") * 25 < band_m) & (dist != 255)
    w = w_on.astype("float32")
    # Linear in the flat fraction, so a half-flat cell traps halfway between.
    trap = (
        trap_wall + (trap_flat - trap_wall) * ff.astype("float32") / np.float32(100.0)
    ).astype("float32")
    if delta > 0:
        r = np.clip((w - w_c + delta / 2) / delta, 0.0, 1.0).astype("float32")
    else:
        r = (w >= w_c).astype("float32")
    inv_tau_h = np.float32(
        1.0 / (tau_calm_days * 24.0) if tau_calm_days > 0 else 0.0
    ) + trap * r / np.float32(tau_strong_hours)
    a = np.where(in_band, output_dt_hours * inv_tau_h, np.float32(0.0))
    return in_band, r, a


def survival(sc):
    """`W = exp(−A)`, `(trajectory, max_age_h)`, of a sidecar (selection)."""
    sc = sc.isel(obs=slice(0, max_age_h))
    _, _, a = beaching_exponent(sc.w_on.values, sc.dist.values, sc.ff.values)
    return np.exp(-np.cumsum(a, axis=1))


# %% [markdown]
# # Read the tracks and their survival

# %%
def read_tracks(di):
    idx = pick[pick[:, 0] == di, 1]
    out = []
    for r in regimes:
        ds = xr.open_zarr(files[r][dates[di]])[["lon", "lat"]].isel(
            trajectory=idx, obs=slice(0, max_age_h + 1)
        )
        sc = xr.open_zarr(sidecars[r][dates[di]])
        assert sc.attrs["band_max_m"] >= band_m, (sc.attrs["band_max_m"], band_m)
        assert sc.attrs["window_days"] >= max_age_days, (sc.attrs["window_days"], max_age_days)
        assert sc.sizes["obs"] >= max_age_h, (sc.sizes["obs"], max_age_h)
        assert sc.attrs["hex_radius"] == hex_radius, (sc.attrs["hex_radius"], hex_radius)
        rows = np.searchsorted(sc.trajectory.values, idx)
        assert (sc.trajectory.values[rows] == idx).all(), dates[di]
        out.append((
            np.stack([ds.lon.values, ds.lat.values], axis=-1).astype(np.float32),
            survival(sc[["w_on", "dist", "ff"]].isel(trajectory=rows)),
        ))
    return out


with ThreadPoolExecutor(n_workers) as ex:
    res = list(ex.map(read_tracks, np.unique(pick[:, 0])))
tracks = {r: np.concatenate([x[i][0] for x in res]) for i, r in enumerate(regimes)}
W = {r: np.concatenate([x[i][1] for x in res]) for i, r in enumerate(regimes)}
print(f"tracks and survival read: {time.time() - t_start:.0f} s")
for r, a in tracks.items():
    n_valid = np.isfinite(a[..., 0]).sum(axis=1)
    print(
        f"{r}: {a.shape[0]} tracks x {a.shape[1]} obs; valid obs per track "
        f"min {n_valid.min()} / median {int(np.median(n_valid))}"
    )

# %% [markdown]
# # Validation against 024e
#
# 024e stores weights per `(release_hex, release_doy)`, not per trajectory.
# For the first picked release date per regime the whole sidecar is reduced
# with the copied exponent and the residual `Σ W(max_age_days)` per
# `release_hex` is compared with that date's `beach_hex == -1` rows of the
# 024e month partition, whose attrs must also carry this rate-model point.

# %%
for i, r in enumerate(regimes):
    date = dates[pick[0, 0]]
    sc = xr.open_zarr(sidecars[r][date])
    W_all = survival(sc)
    rows = np.searchsorted(sc.trajectory.values, pick[pick[:, 0] == pick[0, 0], 1])
    assert np.array_equal(W_all[rows], W[r][: rows.size]), r
    ours = pd.Series(W_all[:, -1]).groupby(sc.release_hex.values).sum()
    part = (
        output_root / "HexAggregates"
        / f"HexAgg_beaching_r{hex_radius}m_{r}_{date[:4]}_m{date[4:6]}_{member}.parquet"
    )
    store = pd.read_parquet(part)
    for k, v in {
        "member": member, "max_age_days": max_age_days, "w_c": w_c,
        "tau_strong_hours": tau_strong_hours, "tau_calm_days": tau_calm_days,
        "delta": delta, "trap_flat": trap_flat, "trap_wall": trap_wall,
        "band_m": band_m, "output_dt_hours": output_dt_hours,
    }.items():
        assert store.attrs[k] == v, (part.name, k, store.attrs[k], v)
    theirs = (
        store.loc[(store.release_doy == sc.attrs["release_doy"]) & (store.beach_hex == -1)]
        .set_index("release_hex")["weight"]
        .reindex(ours.index, fill_value=0.0)
    )
    rel = ((ours - theirs).abs() / ours.clip(lower=1e-12)).max()
    print(
        f"{r} {date}: {ours.size} release hexes, residual {ours.sum():,.2f} "
        f"(ours) vs {theirs.sum():,.2f} (024e {part.name}); max rel. diff {rel:.1e}"
    )
    assert rel < 1e-5, (r, date, rel)

# %% [markdown]
# # Beaching cut
#
# `T*` = first hour with `W(h) < u`. The expected cut share is the mean
# beached fraction `1 − W(max_age_days)` of the drawn tracks; the realised
# share scatters around it binomially. The pooled beached % at
# `max_age_days` from 029's curve (all release years and seasons) is the
# population reference.

# %%
cut = {}
cut_h = {}
for i, r in enumerate(regimes):
    below = W[r] < u[i][:, None]
    cut[r] = below.any(axis=1)
    cut_h[r] = np.where(cut[r], below.argmax(axis=1), max_age_h)
    p = 1 - W[r][:, -1]
    se = np.sqrt((p * (1 - p)).sum()) / p.size
    curve = pd.read_csv(
        output_root / "Exports" / "029" / f"beached_curve_{r}_ALL_{member}.csv", comment="#"
    ).set_index("age_days")
    n_nan = int(np.isnan(tracks[r][np.flatnonzero(cut[r]), cut_h[r][cut[r]], 0]).sum())
    print(
        f"{r}: cut {cut[r].sum()} of {cut[r].size} tracks ({100 * cut[r].mean():.1f} %); "
        f"expected {100 * p.mean():.1f} ± {100 * se:.1f} % (mean 1 − W, ±1 SE); "
        f"029 pooled at {max_age_days} d {curve.loc[max_age_days, 'beached_pct']:.1f} %; "
        f"cut age median {np.median(cut_h[r][cut[r]]) / 24:.1f} d; "
        f"NaN position at the cut: {n_nan}"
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
        [t[: h + 1] for t, h in zip(tracks[r], cut_h[r])],
        colors=f"C{i}", linewidths=line_lw, alpha=line_alpha, zorder=2,
    ))
for i, r in enumerate(regimes):
    # Override: small regime-coloured dots with a thin black edge at the
    # beaching points, on top of everything so the coastline and the other
    # regime's tracks do not hide them (docs/visualisations.md).
    end = tracks[r][np.flatnonzero(cut[r]), cut_h[r][cut[r]]]
    ax.plot(
        end[:, 0], end[:, 1], linestyle="none", marker="o", color=f"C{i}",
        markersize=beach_marker_size, markeredgecolor="black",
        markeredgewidth=beach_marker_lw, zorder=4,
    )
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
    handles=[Line2D([], [], color=f"C{i}", label=REGIME_LABELS[r]) for i, r in enumerate(regimes)]
    + [Line2D(
        [], [], linestyle="none", marker="o", color=f"C{i}", markeredgecolor="black",
        label=f"beached ({REGIME_LABELS[r]})",
    ) for i, r in enumerate(regimes)],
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
