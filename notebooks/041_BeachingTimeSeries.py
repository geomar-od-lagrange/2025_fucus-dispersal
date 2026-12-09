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
# # Beaching time series: the rate model along single drifters
#
# How the production beaching model plays out along a few real drifters,
# the author's pick (`cases`). Two figures:
#
# **Time series.** Per drifter (one column each), five panels share the age
# axis (hourly, `[0, max_age_days)`):
#
# 1. distance to land (the sidecar's `dist`, 25 m steps; beyond the sampled
#    `band_max_m` it is not resolved and left blank), the `band_m` band marked;
# 2. onshore Stokes `w_on`, the threshold `w_c` marked;
# 3. the shore trap factor `trap = trap_wall + (trap_flat − trap_wall)·ff/100`,
#    shown in band only (outside it the rate is zero whatever the shore);
# 4. the beaching time scale `τ` (h) on a log axis, one dot per hour with a
#    finite `τ`; blank where `τ = ∞` (outside the band or `w_on < w_c`);
# 5. the surviving weight `W = exp(−A)`, `A` the running sum of the per-hour
#    exponent `a = Δt/τ`, linear, with guides at the map's tint-class edges
#    `w_hi`, `w_lo`.
#
# **Map.** The same drifters' tracks over `[0, max_age_days)`, line
# tint encoding `W(t)`, on the model coastline with its points coloured
# by shore class (flat fraction of the BSH coastline), `006`'s subbasin
# borders, and a zoom inset on one drifter.
#
# Everything beaching-related comes from the `024d` beaching-forcing sidecar
# with `024e`'s per-step exponent, copied (notebooks own their utilities), at
# the rate-model `member`; per `(regime, release date)` used, the residual is
# validated against `024e` as `039` does. Tracks come from the `010`
# trajectory zarrs.
#
# **Selection.** `cases` lists the drifters as
# `label|regime|YYYYMMDD|trajectory` separated by `;`, coloured C0, C1, …
# of the default cycle in that order. Each must be a real drifter (in the
# sidecar's `trajectory` coord: `land_seed == 0`, finite release position).
#
# No Dask cluster.

# %%
import textwrap
import time
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from pyproj import Transformer
from shapely.geometry import box
from shapely.ops import unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the trajectory zarrs, the 024d sidecars, the 024e store and
# the 006 borders; write root for the figures.
output_root = "../output"
# Read root of the data twin: BSH static grid, wet-cell coastline, shore class.
data_root = "../data"
# Drifters drawn: "label|regime|YYYYMMDD|trajectory;...", coloured C0, C1, ...
cases = (
    "one event|surface_stokes|20160225|65587;"
    "partial steps|surface_stokes|20190829|81677;"
    "no beaching (steep shores)|surface_stokes|20160225|12187;"
    "bottom, bed friction|bottom_ub49|20190829|70488"
)
# Window from release (days); obs are hourly.
max_age_days = 180
# Line width (pt) of time series and tracks; see the figure cells.
line_lw = 0.8
# Time series: y range (h) of the log tau row; 1000 h holds tau_strong/trap
# down to trap ~0.003 (the partial-steps case reaches 300 h).
tau_axis_min_h = 1.0
tau_axis_max_h = 1000.0
# Map: W(t) class edges of the track tint (W >= w_hi full colour, w_lo <= W
# < w_hi lighter, W < w_lo pale).
w_hi = 0.5
w_lo = 0.25
# Map: zoom inset extent (degrees), on the bottom drifter.
zoom_lon_min = 10.12
zoom_lon_max = 10.45
zoom_lat_min = 55.70
zoom_lat_max = 56.10
# Map: margin (degrees) around all tracks.
map_margin_deg = 0.6
# Subbasin borders: width (pt) and zorder, as every map.
basin_border_lw = 1.1
basin_border_zorder = 1

# --- 024e's rate model, production member ---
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

# %%
t_start = time.time()
output_root = Path(output_root)
data_root = Path(data_root)
max_age_h = max_age_days * 24
picked = pd.DataFrame(
    [c.split("|") for c in cases.split(";")], columns=["label", "regime", "date", "trajectory"]
).astype({"trajectory": int})
picked["colour"] = [f"C{j}" for j in range(len(picked))]
print(picked.to_string())

REGIME_LABELS = {
    "surface_stokes": "surface + Stokes",
    "surface": "surface",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}

# Print-ready: 180 mm page width, 300 dpi (docs/visualisations.md); the
# time-series height gives each of the five rows ~25 mm.
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_HEIGHT_IN = 150 / 25.4
FIGURE_DPI = 300

figure_dir = output_root / "Figures" / "041"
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
# # Exponent per hour
#
# 024e's per-step exponent, copied: inside the near-shore band
# `1/τ = 1/τ_calm + trap · r(w_on) / τ_strong`, else 0; `a = Δt/τ`.
# `A = cumsum(a)` over the half-open window `[0, max_age_days)` in hours,
# and `W = exp(−A)`.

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


# %% [markdown]
# # Sidecars and validation against 024e
#
# Per `(regime, release date)` used, the whole sidecar is reduced and its
# residual `Σ W(max_age_days)` per `release_hex` compared with that date's
# `beach_hex == -1` rows of the 024e month partition, whose attrs must also
# carry this rate-model point (024e stores weights per
# `(release_hex, release_doy)`, not per trajectory). The picked drifters'
# rows are kept.

# %%
rows = {}  # case index: sidecar row Dataset (w_on, dist, ff) and its a, W
for (r, date), grp in picked.groupby(["regime", "date"]):
    sidecar = next((output_root / "BeachingForcing" / r / date[:4]).glob(f"*_{date}T*.zarr"))
    ds = xr.open_zarr(sidecar)
    assert ds.attrs["band_max_m"] >= band_m, (ds.attrs["band_max_m"], band_m)
    assert ds.attrs["window_days"] >= max_age_days, (ds.attrs["window_days"], max_age_days)
    assert ds.attrs["hex_radius"] == hex_radius, (ds.attrs["hex_radius"], hex_radius)
    sc = ds[["w_on", "dist", "ff"]].isel(obs=slice(0, max_age_h)).load()
    _, _, a = beaching_exponent(sc.w_on.values, sc.dist.values, sc.ff.values)
    W = np.exp(-np.cumsum(a, axis=1))

    ours = pd.Series(W[:, -1]).groupby(sc.release_hex.values).sum()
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
        f"{r} {date}: {sc.sizes['trajectory']:,} real drifters, {ours.size} release hexes, "
        f"residual {ours.sum():,.2f} (ours) vs {theirs.sum():,.2f} (024e {part.name}); "
        f"max rel. diff {rel:.1e}"
    )
    assert rel < 1e-5, (r, date, rel)

    for j, traj in grp.trajectory.items():
        k = int(np.searchsorted(sc.trajectory.values, traj))
        assert sc.trajectory.values[k] == traj, f"{r} {date} #{traj} is not a real drifter"
        rows[j] = (sc.isel(trajectory=k), a[k], W[k])
print(f"sidecars read and validated: {time.time() - t_start:.0f} s")

# %%
summary = []
for j, case in picked.iterrows():
    s, a, W = rows[j]
    d = s.dist.values
    summary.append({
        "case": case.label,
        "release_hex": int(s.release_hex),
        "band_h": int(((d.astype("int16") * 25 < band_m) & (d != 255)).sum()),
        "beyond_band_max_h": int((d == 255).sum()),
        "rate_on_h": int((a > 0).sum()),
        **{f"W_{t}d": float(W[t * 24 - 1]) for t in (30, 90, max_age_days)},
    })
print(pd.DataFrame(summary).set_index("case").round(3).to_string())

# %% [markdown]
# # Time-series figure
#
# Cases as columns, quantities as rows, each row on one y scale: every
# quantity compared across cases at a glance. Each column in its case's map
# colour.

# %%
age = xr.DataArray(
    np.arange(max_age_h) / 24, dims="obs", attrs={"long_name": "age", "units": "d"}
)
fig, axes = plt.subplots(5, len(picked), sharex=True, sharey="row", layout="constrained")
fig.set_size_inches(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN)
for j, case in picked.iterrows():
    s, a, W = rows[j]
    dist = s.dist.values
    in_band = (dist.astype("int16") * 25 < band_m) & (dist != 255)
    trap = trap_wall + (trap_flat - trap_wall) * s.ff.values / 100
    # Short labels: a 25 mm row holds no more; the markdown above spells them out.
    panel = xr.Dataset(
        {
            "dist": ("obs", np.where(dist != 255, dist * 0.025, np.nan),
                     {"long_name": "distance", "units": "km"}),
            "w_on": ("obs", s.w_on.values.astype("float32"),
                     {"long_name": "$w_\\mathrm{on}$", "units": "m s⁻¹"}),
            "trap": ("obs", np.where(in_band, trap, np.nan), {"long_name": "trap"}),
            "tau": ("obs", np.where(a > 0, output_dt_hours / np.where(a > 0, a, 1.0), np.nan),
                    {"long_name": "τ", "units": "h"}),
            "W": ("obs", W, {"long_name": "W"}),
        },
        coords={"age": age},
    ).swap_dims(obs="age")
    for k, v in enumerate(panel.data_vars):
        if v == "tau":
            # Override: dots, no line; finite-τ hours are often isolated and a
            # line through NaN gaps would drop them. Small, in the case colour.
            panel[v].plot(ax=axes[k, j], linestyle="none", marker=".", markersize=2,
                          color=case.colour)
            continue
        # Override: thinner lines; 4320 hourly samples share a ~40 mm panel
        # and the default 1.5 pt merges neighbouring spikes into a block.
        # Override: the case colour, to match the map.
        panel[v].plot(ax=axes[k, j], linewidth=line_lw, color=case.colour)
    tau = panel.tau.where(np.isfinite(panel.tau), drop=True)
    print(
        f"{case.label}: {tau.size} h with finite τ, range "
        f"{float(tau.min()) if tau.size else np.nan:.2f}–{float(tau.max()) if tau.size else np.nan:.2f} h, "
        f"{int((tau > tau_axis_max_h).sum())} h above the axis"
    )
    # Override: titles at the body font size ("medium", not the default
    # "large") and wrapped labels, so four columns' titles do not collide.
    axes[0, j].set_title(
        f"{textwrap.fill(case.label, 20)}\n{REGIME_LABELS[case.regime]}\n"
        f"{case.date[:4]}-{case.date[4:6]}-{case.date[6:8]}, #{case.trajectory}",
        fontsize="medium",
    )
    # Override: thresholds in mid-grey; every cycle colour names a case.
    axes[0, j].axhline(band_m / 1000, color="0.5")
    axes[1, j].axhline(w_c, color="0.5")
    # Override: thin (0.5 pt) guides at the map's W tint-class edges.
    for w in (w_hi, w_lo):
        axes[4, j].axhline(w, color="0.5", linewidth=0.5)
for k in range(1, 5):
    for ax in axes[k]:
        ax.set_title("")
for ax in axes.flat:
    ax.label_outer()
axes[3, 0].set_yscale("log")
axes[3, 0].set_ylim(tau_axis_min_h, tau_axis_max_h)
axes[-1, 0].set_xlim(0, max_age_days)
axes[-1, 0].set_xticks(np.arange(0, max_age_days + 1, 60))
fig.suptitle(
    f"member {member}\n"
    f"grey: band {band_m:g} m (distance), $w_c$ = {w_c:g} m s⁻¹ ($w_\\mathrm{{on}}$),\n"
    f"map tint-class edges W = {w_hi:g}, {w_lo:g} (W)"
)

fig_path = figure_dir / f"BeachingTimeSeries_{member}.png"
fig.savefig(fig_path, dpi=FIGURE_DPI)
print(f"wrote {fig_path}")

# %% [markdown]
# # Tracks
#
# `lon`/`lat` of each picked drifter from its `010` trajectory zarr, over the
# same window.

# %%
tracks = {}
for j, case in picked.iterrows():
    zarr = next(
        (output_root / "Trajectories" / case.regime / case.date[:4]).glob(f"*_{case.date}T*.zarr")
    )
    tr = xr.open_zarr(zarr)[["lon", "lat"]].sel(trajectory=case.trajectory).isel(obs=slice(0, max_age_h))
    tracks[j] = np.stack([tr.lon.values, tr.lat.values], axis=-1)
xy = np.concatenate([t[np.isfinite(t).all(axis=1)] for t in tracks.values()])
lon_min, lat_min = xy.min(axis=0) - map_margin_deg
lon_max, lat_max = xy.max(axis=0) + map_margin_deg
print(f"map extent: {lon_min:.2f}–{lon_max:.2f} °E, {lat_min:.2f}–{lat_max:.2f} °N")

# %% [markdown]
# # Map backdrop
#
# The model coastline (fine grid first, coarse outside it; 026's "Map
# backdrop") and 006's subbasin borders, clipped to the extent; the BSH
# coastline's shore-class points (the table 024d's `ff` comes from), seam
# points and unclassified ones dropped, in three flat-fraction classes.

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

shore = pd.read_parquet(data_root / "shoreclass_bsh_coastline/bsh_coastline_k2_flatfraction.parquet")
shore = shore[~shore["on_seam"] & shore["flat_fraction"].notna()]
shore_lon, shore_lat = Transformer.from_crs(3035, 4326, always_xy=True).transform(
    shore["x_3035"].to_numpy(), shore["y_3035"].to_numpy()
)
ff = shore["flat_fraction"].to_numpy()
SHORE_CLASSES = [  # label, colour, mask
    ("flat shore (ff ≥ 0.5)", "C9", ff >= 0.5),
    ("mixed shore (0.1 ≤ ff < 0.5)", "C8", (ff >= 0.1) & (ff < 0.5)),
    ("steep / wall shore (ff < 0.1)", "C5", ff < 0.1),
]
for label, _, m in SHORE_CLASSES:
    print(f"{label}: {m.sum():,} coastline points")

# %% [markdown]
# # Map figure
#
# Line tint encodes `W(t)` in three classes: the case colour blended towards
# white, `f·colour + (1 − f)·white`, with `f` = 1 (`W ≥ w_hi`), 0.55
# (`w_lo ≤ W < w_hi`) and 0.25 (`W < w_lo`), so a drifter that has beached
# pales but stays traceable, and the classes read off the legend. The inset
# repeats the map at `zoom_*` over Norway / the Skagerrak at the left.

# %%
# Share of the case colour per W class (W >= w_hi, w_lo <= W < w_hi, W < w_lo).
TINT = [1.0, 0.55, 0.25]


def draw_map(ax, shore_s, legend):
    """Borders, coastline, shore-class points and the picked tracks on `ax`."""
    # Override: mid-grey borders under the black coastline (026 rationale)
    basin_borders.plot(ax=ax, color="0.5", linewidth=basin_border_lw, zorder=basin_border_zorder)
    coast.plot(ax=ax, color="black", linewidth=0.5, zorder=2.5)
    for label, colour, m in SHORE_CLASSES:
        # Override: tiny unedged dots (s=shore_s) so the classes colour the
        # coastline rather than bury it; default-cycle colours by index.
        ax.scatter(shore_lon[m], shore_lat[m], s=shore_s, color=colour, linewidths=0,
                   zorder=2.6, label=label if legend else None)
    for j, case in picked.iterrows():
        t, W = tracks[j], rows[j][2]
        seg = np.stack([t[:-1], t[1:]], axis=1)
        ok = np.isfinite(seg).all(axis=(1, 2))
        f = np.select([W[1:] >= w_hi, W[1:] >= w_lo], TINT[:2], TINT[2])[:, None]
        # Clip: float rounding can push the blend a hair above 1.
        rgb = np.clip(f * np.array(to_rgb(case.colour)) + (1 - f) * np.ones(3), 0.0, 1.0)
        # Override: the per-segment blend towards white encodes W; line_lw as
        # the time series; zorder by mean tint, so a pale track never
        # covers a saturated one.
        ax.add_collection(LineCollection(
            seg[ok], colors=rgb[ok], linewidths=line_lw, zorder=3 + f[ok, 0].mean(),
        ))
        # Override: a small release dot with a thin black edge, so it reads
        # on its own track.
        ax.plot(*t[0], marker="o", color=case.colour, markersize=2.5,
                markeredgecolor="black", markeredgewidth=0.3, zorder=5)
        if legend:
            ax.plot([], [], color=case.colour, label=(
                f"{case.label} ({case.date[:4]}-{case.date[4:6]}-{case.date[6:8]}), "
                f"W({max_age_days} d) = {W[-1]:.2f}"
            ))


clat = np.cos(np.radians(0.5 * (lat_min + lat_max)))
aspect = (lon_max - lon_min) * clat / (lat_max - lat_min)
fig, ax = plt.subplots(layout="constrained")
fig.set_size_inches(FIGURE_WIDTH_IN, FIGURE_WIDTH_IN / aspect)
draw_map(ax, shore_s=0.15, legend=True)
# Legend-only entries: the release dot and the three W classes, in grey so
# they read for every case (override: grey, not a case colour).
ax.plot([], [], linestyle="none", marker="o", color="0.6", markersize=2.5,
        markeredgecolor="black", markeredgewidth=0.3, label="release")
for f, label in zip(TINT, [f"W ≥ {w_hi:g}", f"{w_lo:g} ≤ W < {w_hi:g}", f"W < {w_lo:g}"]):
    ax.plot([], [], color=f * np.array(to_rgb("0.2")) + (1 - f), label=label)
ax.set_xlim(lon_min, lon_max)
ax.set_ylim(lat_min, lat_max)
ax.set_aspect(1 / clat)
# Override: legend font 6 pt; eleven entries over the map's emptiest corner.
legend = ax.legend(loc="upper left", fontsize=6)
for h in legend.legend_handles:
    if hasattr(h, "set_sizes"):
        h.set_sizes([12])  # Override: shore dots readable in the legend.
# Override: title font 8 pt, one line at the page width.
ax.set_title(
    f"line tint = surviving weight W(t) class, member {member}",
    fontsize=8,
)

# Inset over Norway / the Skagerrak at the left, below the legend (axes fraction).
axz = ax.inset_axes([0.03, 0.47, 0.25, 0.30])
# Override: larger shore dots in the inset (≈ 10× zoom).
draw_map(axz, shore_s=3, legend=False)
axz.set_xlim(zoom_lon_min, zoom_lon_max)
axz.set_ylim(zoom_lat_min, zoom_lat_max)
axz.set_aspect(1 / np.cos(np.radians(0.5 * (zoom_lat_min + zoom_lat_max))))
axz.tick_params(labelsize=5)  # Override: the 40 mm inset holds no larger ticks.
ax.indicate_inset_zoom(axz, edgecolor="0.3")  # Override: grey, under the tracks' weight.

# Shrink the figure height until the map fills its cell width (026).
for _ in range(5):
    fig.draw_without_rendering()
    w_in, h_in = fig.get_size_inches()
    cell, drawn = ax.get_position(original=True), ax.get_position()
    corr = cell.width * drawn.height / drawn.width * h_in - cell.height * h_in
    if abs(corr) < 0.5 / FIGURE_DPI:
        break
    fig.set_size_inches(w_in, h_in + corr)

fig_path = figure_dir / f"BeachingTracksMap_{member}.png"
fig.savefig(fig_path, dpi=FIGURE_DPI)
w_px, h_px = fig.get_size_inches() * FIGURE_DPI
print(f"wrote {fig_path} ({w_px:.0f}x{h_px:.0f} px, {fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
print(f"runtime {time.time() - t_start:.0f} s")
