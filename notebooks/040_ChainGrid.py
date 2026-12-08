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
# # Mean particle density along the friction / stranding chain
#
# 026's mean-particle-density maps (code `dilution`) at one horizon, laid out
# as chains of model choices, one figure per chain, one panel per step:
#
# - **friction**: bottom unweighted → bottom with bed friction (`bottom_ub49`)
#   unweighted → the same survival-weighted by the 024f rate-model member
#   `member`;
# - **stranding**: surface + Stokes drift unweighted → survival-weighted.
#
# Both figures share 026's density scale, so a colour means the same density
# on either and on 026's maps.
#
# Reads only 026's per-horizon exports — no parquet, no Dask:
# `Exports/026/026_<regime>_<season>_<tag>_T<h>d.geojson`, `tag` the member
# or `unweighted`. The scale, mask and backdrop are 026's, so a colour means
# the same density as on 026's maps. Runs after 026 at `member` and
# unweighted for surface_stokes, bottom and bottom_ub49.

# %%
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm
from matplotlib.ticker import FuncFormatter
from shapely.geometry import box
from shapely.ops import unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the data twin (BSH static grids, wet-cell coastline).
data_root = "../data"
# Read root of 026's exports; write root for the figure.
output_root = "../output"
# 024f rate-model member of the "+ stranding" panels: the 026 weighting tag
# of their exports. Every other panel reads `unweighted`.
member = "step_wc0p1_ts3_tcinf_tf1_tw0_b750"
# Release season: DJF, MAM, JJA, SON or ALL.
season = "ALL"
# Elapsed-time horizon (days): one of the horizons 026 exported.
horizon_days = 180
# Hex radius 026 ran at. Labels the figure file only: the export names carry
# no radius, so this must match the 026 run that wrote them.
hex_radius = 6000
# 026's density scale (km⁻²), whole decades: must match 026's
# `dilution_floor` / `dilution_top` for colours to mean the same.
dilution_floor = 1e-9
dilution_top = 1e-3

# Map extent (degrees), one for every map of the pipeline: the Baltic with
# the Belt Sea and Kattegat, North Sea cropped (docs/visualisations.md).
extent_lon_min = 9.0
extent_lon_max = 30.7
extent_lat_min = 53.0
extent_lat_max = 66.0

# %% [markdown]
# # Parse parameters
#
# The chains are fixed here, not parameters: they are the figures. Each chain
# is a list of panels `(regime, tag)`, left to right; the plain-language
# labels name regime and weighting in words, never by run key or member tag
# (docs/visualisations.md "Labels in the figure").

# %%
SEASONS = ("DJF", "MAM", "JJA", "SON", "ALL")
if season not in SEASONS:
    raise ValueError(f"season {season!r} not one of {SEASONS}")

REGIME_LABELS = {
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}
WEIGHTING_LABELS = {member: "with stranding", "unweighted": "without stranding"}
# One figure per chain, one row of panels, left to right.
CHAINS = {
    "friction": [
        ("bottom", "unweighted"),
        ("bottom_ub49", "unweighted"),
        ("bottom_ub49", member),
    ],
    "stranding": [
        ("surface_stokes", "unweighted"),
        ("surface_stokes", member),
    ],
}

output_root = Path(output_root)
data_root = Path(data_root)
borders_path = output_root / "SubbasinBorders" / "subbasin_borders.geojson"
export_dir = output_root / "Exports" / "026"

# Print-ready output: one full text-width (180 mm) figure at 300 dpi, so it
# lands in the manuscript at its final size (rationale in
# docs/visualisations.md).
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_DPI = 300
# Subbasin borders, the same stroke on every map of the pipeline
# (docs/visualisations.md): over every data layer, under the coastline
# (zorder 3.6) each border ends on.
basin_border_lw = 1.1
basin_border_zorder = 3.5

# 026's density scale: two classes per decade from the floor to the top,
# turbo resampled into one colour per class; below the floor in the under
# colour, above the top in the over colour (the extend="both" triangles).
DILUTION_CLASSES_PER_DECADE = 2
for bound in (dilution_floor, dilution_top):
    assert np.isclose(np.log10(bound), round(np.log10(bound))), f"{bound} is not a whole decade"
dilution_bounds = np.logspace(
    np.log10(dilution_floor), np.log10(dilution_top),
    round(DILUTION_CLASSES_PER_DECADE * np.log10(dilution_top / dilution_floor)) + 1,
)
# turbo, not the default colormap: 026's choice (docs/visualisations.md), so
# the colours match its maps.
dilution_cmap = plt.get_cmap("turbo").resampled(len(dilution_bounds) - 1)
dilution_norm = BoundaryNorm(dilution_bounds, dilution_cmap.N)
# Tick labels on the whole decades only; the half-decade edges stay unlabelled.
decade_format = FuncFormatter(
    lambda x, _: f"$10^{{{round(np.log10(x))}}}$"
    if np.isclose(np.log10(x), round(np.log10(x))) else ""
)

figure_dir = output_root / "Figures" / "040"
figure_dir.mkdir(parents=True, exist_ok=True)
print(f"season {season}, T = {horizon_days} d, member {member}")

# %% [markdown]
# # Read 026's per-horizon exports
#
# One GeoJSON per panel: hex geometry (EPSG:4326), `weight`, `percentage`
# and `dilution` (NaN on zero-water and sliver hexes, 026's
# `dilution_min_water_fraction` mask). A missing file raises: the figure
# would otherwise drop a panel silently.

# %%
gdfs = {}
for regime, tag in (panel for chain in CHAINS.values() for panel in chain):
    path = export_dir / f"026_{regime}_{season}_{tag}_T{horizon_days}d.geojson"
    gdfs[regime, tag] = gpd.read_file(path)
    print(f"read {path.name}: {len(gdfs[regime, tag]):,} hexes")

# %% [markdown]
# # Map backdrop: coastline and subbasin borders
#
# 026's backdrop. Coastline is the model's own: the outline of the BSH
# HBMnoku wet cells (`coastline.geojson`), merged fine-first as in 024a —
# fine polygons, plus the coarse ones outside the fine-grid bbox — drawn minus
# a 0.001° strip along that bbox, where the two grids' cells meet in open
# water. Subbasin borders: `006`'s `subbasin_borders.geojson` (output_root)
# (docs/visualisations.md "Subbasin borders").

# %%
domain_box = box(extent_lon_min, extent_lat_min, extent_lon_max, extent_lat_max)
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
    .clip(domain_box)
)

basin_borders = gpd.read_file(borders_path).geometry.clip(domain_box)
print(f"subbasin borders: {len(basin_borders)} subbasin pairs (006)")

# Width/height of the extent in visually equal degrees — 1° lon at the
# extent's mid-latitude against 1° lat.
domain_aspect = (
    (extent_lon_max - extent_lon_min)
    * np.cos(np.radians(0.5 * (extent_lat_min + extent_lat_max)))
) / (extent_lat_max - extent_lat_min)

# %% [markdown]
# # Layout helpers
#
# 026's: a constrained-layout grid at full page width, `fit_height`
# measuring the height at which every map fills its column width, and one
# horizontal colorbar under the grid. The page width
# is fixed, so the figure is not cropped with `bbox_inches="tight"`.

# %%
def map_grid(nrows, ncols):
    """A constrained-layout panel grid at full page width. The height is only
    a seed (the maps alone, no decorations); ``fit_height`` sets the final
    one once the figure is drawn."""
    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, squeeze=False, layout="constrained")
    fig.set_size_inches(FIGURE_WIDTH_IN, nrows * FIGURE_WIDTH_IN / ncols / domain_aspect)
    return fig, axes


def fit_height(fig, axes):
    """Set the figure height at which every map fills its column width, with
    no blank band between rows. Per row, the height the map takes at its
    cell's full width against the cell height constrained_layout gave it,
    summed over the rows and added to the figure height; repeated until the
    correction is below half a pixel."""
    for _ in range(5):
        fig.draw_without_rendering()
        width_in, height_in = fig.get_size_inches()
        deficit_in = {}
        for ax in axes.flat:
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


def hex_map(gdf, column, ax, norm, cmap, title):
    """Draw one panel: hex polygons through ``norm`` and ``cmap`` (NaN
    undrawn), subbasin borders and coastline, on a plain (non-cartopy)
    lon/lat axis — all EPSG:4326, so nothing is reprojected out of
    register."""
    # Only hexes touching the extent: off-extent patches still count in
    # constrained_layout's bounding box and push the title off the page.
    gdf = gdf.cx[extent_lon_min:extent_lon_max, extent_lat_min:extent_lat_max]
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
    ax.set_xlim(extent_lon_min, extent_lon_max)
    ax.set_ylim(extent_lat_min, extent_lat_max)
    # Top anchor: spare cell height falls under the map while fit_height
    # measures, so the title above it keeps its place.
    ax.set_aspect(
        1 / np.cos(np.radians(0.5 * (extent_lat_min + extent_lat_max))), anchor="N"
    )
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title)


# %% [markdown]
# # Validation numbers
#
# Per panel: hexes in the file and inside the map extent; the share of the
# panel's weight (`percentage`) below the floor (under colour), above the top
# (over colour) and on hexes without `dilution` (zero-water and slivers,
# undrawn); the largest density drawn.

# %%
summary = []
for (regime, tag), gdf in gdfs.items():
    point = gdf.geometry.representative_point()
    inside = point.x.between(extent_lon_min, extent_lon_max) & point.y.between(
        extent_lat_min, extent_lat_max
    )
    dilution = gdf["dilution"]
    summary.append({
        "regime": regime,
        "weighting": WEIGHTING_LABELS[tag],
        "hexes": len(gdf),
        "hexes_in_extent": int(inside.sum()),
        "below_floor_pct": gdf.loc[dilution < dilution_floor, "percentage"].sum(),
        "above_top_pct": gdf.loc[dilution > dilution_top, "percentage"].sum(),
        "undrawn_pct": gdf.loc[dilution.isna(), "percentage"].sum(),
        "max_dilution": dilution.max(),
    })
summary = pd.DataFrame(summary).set_index(["regime", "weighting"])
print(f"season {season}, T = {horizon_days} d")
print(summary.to_string(float_format=lambda x: f"{x:.3g}"))

# %% [markdown]
# # Figure
#
# One figure per chain: one row, one panel per step, one colorbar under the
# row, decades labelled. Each figure spans the 180 mm page, so a two-step
# chain gets wider panels than a three-step one; the colours, not the panel
# sizes, are what compare across figures.

# %%
for chain, panels in CHAINS.items():
    fig, axes = map_grid(1, len(panels))
    for ax, (regime, tag) in zip(axes.flat, panels):
        hex_map(
            gdfs[regime, tag], "dilution", ax, dilution_norm, dilution_cmap,
            f"{REGIME_LABELS[regime]},\n{WEIGHTING_LABELS[tag]}",
        )
    shared_colorbar(
        fig, axes, dilution_norm, dilution_cmap, "mean particle density (km⁻²)", "both",
        format=decade_format,
    )
    fit_height(fig, axes)
    fig_path = (
        figure_dir / f"ChainGrid_{season}_T{horizon_days}d_r{hex_radius}m_{member}_{chain}.png"
    )
    # Print-ready: full 180 mm page width at 300 dpi (see the parse cell).
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path} ({fig.get_size_inches()[1] * 25.4:.1f} mm tall)")
    plt.show()
