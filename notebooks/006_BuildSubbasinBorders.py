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
# # Subbasin borders on the model coastline
#
# The HELCOM level-2 subbasin borders every map of the pipeline draws, built
# once from static inputs and written as
# `output_root/SubbasinBorders/subbasin_borders.geojson` (one row per pair of
# adjacent subbasins). The model coastline is the reference: every border is
# continuous and ends exactly on the BSH HBMnoku coastline the maps draw.
#
# The borders are the edges of the **nearest-HELCOM-polygon partition of model
# water**. Inside the HELCOM polygons that partition is HELCOM's own; where
# the model coast and the HELCOM coast disagree (archipelagos, coarse-grid
# coasts) it is the line equidistant from the two polygons, the border's
# continuation to the model coast. Construction (docs/visualisations.md
# "Subbasin borders"):
#
# 1. Rasterise the HELCOM polygons on a `pixel_m` grid in EPSG:3035 (holes,
#    the islands, left unlabelled) and unlabel the components smaller than
#    `min_component_km2` — archipelago slivers that would otherwise draw
#    enclave loops.
# 2. Give every unlabelled pixel the label of the nearest labelled one, up to
#    `reach_m`; beyond it stays unlabelled, so no border is drawn across
#    Jutland into the North Sea, where no two subbasins meet.
# 3. Pixel edges between two labels, merged per pair and Douglas–Peucker
#    simplified at `simplify_pixels` (the raster staircase goes).
# 4. Intersect with the model water polygon in EPSG:4326, so each line stops
#    on the model coastline and none runs over model land.

# %%
from pathlib import Path

import geopandas as gpd
import numpy as np
import shapely
import xarray as xr
from PIL import Image, ImageDraw
from scipy import ndimage
from shapely.geometry import box
from shapely.ops import linemerge, unary_union

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the data twin (HELCOM polygons, BSH coastline + static H0).
data_root = "../data"
# Write root; the borders land under SubbasinBorders/.
output_root = "../output"
# Raster cell (m, EPSG:3035) of the partition; the border position is good to
# about this much, far below a line width at page scale.
pixel_m = 200.0
# Label components below this area (km²) are archipelago slivers and are
# refilled from their neighbours.
min_component_km2 = 25.0
# Nearest-polygon fill reach (m): covers every gap between the HELCOM and the
# model coast inside the Baltic, stops short of the North Sea.
reach_m = 25_000.0
# Douglas–Peucker tolerance, in pixels.
simplify_pixels = 1.5
# Origin regions: HELCOM polygons simplified this much (deg) for the piece
# assignment and the open edge; the raw polygons carry 1.1 M coast vertices.
helcom_simplify_deg = 0.002
# Open edge (Kattegat's Skagerrak side): HELCOM boundary farther than this
# (deg) from another subbasin and from the model coast. Bigger than the
# HELCOM-vs-model coast mismatch, smaller than the open edge itself.
open_edge_reach_deg = 0.1
# Open-edge parts shorter than this (deg) are coast mismatch, not an edge.
min_open_edge_deg = 0.2
# Region polygons smaller than this (deg²) are dropped (specks).
min_region_deg2 = 0.01

# %%
data_root = Path(data_root)
output_root = Path(output_root)
out_path = output_root / "SubbasinBorders" / "subbasin_borders.geojson"
regions_path = output_root / "SubbasinBorders" / "subbasin_regions.geojson"
out_path.parent.mkdir(parents=True, exist_ok=True)
print(f"borders: {out_path}")
print(f"regions: {regions_path}")

# %% [markdown]
# # Rasterised HELCOM polygons

# %%
subbasins = gpd.read_file(
    data_root / "helcom_subbasins_2022" / "HELCOM_subbasins_2022_level2.shp"
).to_crs(3035)
names = subbasins["level_2"].tolist()
# Grid over the polygons plus the fill reach, so the fill is never cut by the
# raster edge.
x_min, y_min, x_max, y_max = subbasins.total_bounds + np.array(
    [-reach_m, -reach_m, reach_m, reach_m]
)
nx = int(np.ceil((x_max - x_min) / pixel_m))
ny = int(np.ceil((y_max - y_min) / pixel_m))
print(f"grid {nx} x {ny} at {pixel_m:g} m")


def to_pixels(ring):
    """Ring coordinates (EPSG:3035) as PIL pixel coordinates, row 0 at y_max."""
    xy = np.asarray(ring.coords)[:, :2]
    return list(map(tuple, np.column_stack(
        [(xy[:, 0] - x_min) / pixel_m, (y_max - xy[:, 1]) / pixel_m]
    )))


# Label 0 = unlabelled, i + 1 = subbasin i. A pixel two polygons both cover
# keeps the first.
label = np.zeros((ny, nx), np.uint8)
for i, geom in enumerate(subbasins.geometry, start=1):
    mask = Image.new("1", (nx, ny), 0)
    draw = ImageDraw.Draw(mask)
    for part in shapely.get_parts(geom):
        draw.polygon(to_pixels(part.exterior), fill=1)
    for part in shapely.get_parts(geom):
        for ring in part.interiors:
            draw.polygon(to_pixels(ring), fill=0)
    label[np.array(mask, bool) & (label == 0)] = i

min_component_px = int(min_component_km2 * 1e6 / pixel_m**2)
for i, name in enumerate(names, start=1):
    components, _ = ndimage.label(label == i)
    sizes = np.bincount(components.ravel())
    small = np.flatnonzero(sizes < min_component_px)
    small = small[small > 0]
    label[np.isin(components, small)] = 0
    print(f"{name}: {len(small)} components < {min_component_km2:g} km² refilled")

# %% [markdown]
# # Nearest-polygon partition

# %%
distance, nearest = ndimage.distance_transform_edt(
    label == 0, return_distances=True, return_indices=True
)
partition = label[nearest[0], nearest[1]]
partition[distance * pixel_m > reach_m] = 0
del distance, nearest

# %% [markdown]
# # Partition edges per subbasin pair
#
# One unit segment per pixel edge between two labels; edges against
# unlabelled pixels (outside the reach) are not borders.

# %%
segments = {}
rows, cols = np.nonzero(partition[:, 1:] != partition[:, :-1])
for r, c in zip(rows, cols):
    pair = tuple(sorted((int(partition[r, c]), int(partition[r, c + 1]))))
    x = x_min + (c + 1) * pixel_m
    segments.setdefault(pair, []).append(
        ((x, y_max - r * pixel_m), (x, y_max - (r + 1) * pixel_m))
    )
rows, cols = np.nonzero(partition[1:, :] != partition[:-1, :])
for r, c in zip(rows, cols):
    pair = tuple(sorted((int(partition[r, c]), int(partition[r + 1, c]))))
    y = y_max - (r + 1) * pixel_m
    segments.setdefault(pair, []).append(
        ((x_min + c * pixel_m, y), (x_min + (c + 1) * pixel_m, y))
    )
partition_edges = gpd.GeoDataFrame(
    [
        {
            "subbasin_a": names[a - 1],
            "subbasin_b": names[b - 1],
            "geometry": linemerge(shapely.multilinestrings(s)).simplify(
                simplify_pixels * pixel_m
            ),
        }
        for (a, b), s in segments.items()
        if a > 0
    ],
    crs="EPSG:3035",
).to_crs(4326)
print(f"{len(partition_edges)} subbasin pairs meet in the partition")

# %% [markdown]
# # Clip to model water
#
# The model water polygon is the maps' own: the BSH wet cells
# (`bsh_hbmnoku_static/coastline.geojson`), fine nest first inside its
# bounding box (024a's merge). Its outline is the coastline every map draws,
# so a clipped border ends on it.

# %%
h0_fine = xr.open_dataset(
    data_root / "bsh_hbmnoku_static" / "static_file_fine" / "H0_file_fine.nc"
).H0
pad_lon = 0.5 * abs(float(h0_fine.lon.diff("lon").mean()))
pad_lat = 0.5 * abs(float(h0_fine.lat.diff("lat").mean()))
fine_bbox = box(
    float(h0_fine.lon.min()) - pad_lon, float(h0_fine.lat.min()) - pad_lat,
    float(h0_fine.lon.max()) + pad_lon, float(h0_fine.lat.max()) + pad_lat,
)
wet = gpd.read_file(data_root / "bsh_hbmnoku_static" / "coastline.geojson")
water = unary_union([
    unary_union(wet.loc[wet["grid"] == "fine", "geometry"].tolist()),
    unary_union(wet.loc[wet["grid"] == "coarse", "geometry"].tolist()).difference(fine_bbox),
])

borders = partition_edges.assign(
    geometry=partition_edges.geometry.intersection(water).line_merge()
)
borders = borders[~borders.geometry.is_empty].reset_index(drop=True)
print(f"{len(borders)} subbasin pairs share a border in model water")

# %% [markdown]
# # Checks
#
# Every line end lies on the model coastline or on another border (a
# junction), and no border length lies on model land.

# %%
parts = shapely.get_parts(borders.geometry.to_numpy())
coastline = water.boundary
dangling = 0
for i, part in enumerate(parts):
    others = unary_union(np.delete(parts, i))
    for end in shapely.get_point(part, [0, -1]):
        if end.distance(coastline) > 1e-9 and end.distance(others) > 1e-9:
            dangling += 1
on_land_m = (
    gpd.GeoSeries([unary_union(parts).difference(water)], crs="EPSG:4326")
    .to_crs(3035).length.sum()
)
print(f"{len(parts)} line parts, {dangling} dangling ends, {on_land_m:.0f} m on model land")
assert dangling == 0, f"{dangling} border ends neither on the coast nor at a junction"
assert on_land_m < 1, f"{on_land_m:.0f} m of border on model land"
print(borders[["subbasin_a", "subbasin_b"]].to_string())

# %%
borders.to_file(out_path, driver="GeoJSON")
print(f"wrote {out_path}")

# %% [markdown]
# # Origin regions
#
# Per HELCOM subbasin, the outline of its model water: the ring the
# per-origin maps (025, 026a, 026b) draw around the origin subbasin.
#
# 1. Cut model water along the borders above plus the **open edge** of the
#    subbasins that meet a non-HELCOM sea (`OPEN_SEA_SUBBASINS`: Kattegat's
#    Skagerrak side, where no subbasin pair has a border). The open edge is
#    the HELCOM boundary in model water away from every other subbasin and
#    from the model coast, grown back along the HELCOM boundary to the coast.
# 2. Give each piece to the HELCOM subbasin it overlaps most, if that holds at
#    least half its area; Skagerrak and the North Sea fall out.
# 3. Union each subbasin's pieces, drop polygons under `min_region_deg2`,
#    keep each polygon's exterior only (island coasts are not traced).

# %%
# Only subbasins that meet a non-HELCOM sea get an open edge: asked of every
# subbasin, the same geometry also picks up HELCOM coastline lying far inside
# coarse model water (Stockholm, Turku, Quark archipelagos).
OPEN_SEA_SUBBASINS = ["Kattegat"]
# Width (deg) of the cut along the lines; the region is grown back by 1.5x.
CUT_DEG = 1e-5

helcom = (
    subbasins.to_crs(4326).set_index("level_2").geometry.simplify(helcom_simplify_deg)
)
coast_reach = water.boundary.buffer(open_edge_reach_deg)


def open_edge(name):
    """The subbasin's HELCOM boundary in model water that borders no other
    subbasin, ending on the model coastline: parts farther than the reach
    from the model coast count (HELCOM coastline in model water does not),
    grown back along the HELCOM boundary until they meet the coast."""
    others_reach = unary_union(helcom.drop(name).tolist()).buffer(open_edge_reach_deg)
    in_water = helcom[name].boundary.intersection(water).difference(others_reach)
    core = in_water.difference(coast_reach)
    parts = [g for g in shapely.get_parts(core) if g.length >= min_open_edge_deg]
    grown = in_water.intersection(unary_union(parts).buffer(1.5 * open_edge_reach_deg))
    return unary_union([g for g in shapely.get_parts(grown) if g.length >= min_open_edge_deg])


open_edges = {name: open_edge(name) for name in OPEN_SEA_SUBBASINS}
for name, edge in open_edges.items():
    print(f"open edge {name}: {edge.length:.2f} deg, bounds {np.round(edge.bounds, 2)}")
    assert not edge.is_empty, f"no open edge found for {name}"

# %%
cut_lines = unary_union(list(borders.geometry) + list(open_edges.values()))
pieces = shapely.get_parts(water.difference(cut_lines.buffer(CUT_DEG)))
overlap = np.column_stack(
    [shapely.area(shapely.intersection(pieces, hp)) for hp in helcom.to_numpy()]
)
owner = np.where(
    overlap.max(axis=1) >= 0.5 * shapely.area(pieces),
    helcom.index.to_numpy()[overlap.argmax(axis=1)],
    None,
)
print(
    f"model water cut into {len(pieces)} pieces; unassigned area "
    f"{shapely.area(pieces[owner == None]).sum():.3f} of "  # noqa: E711
    f"{shapely.area(pieces).sum():.3f} deg²"
)

# %%
rows = []
for name, helcom_id in zip(subbasins["level_2"], subbasins["HELCOM_ID"]):
    region = unary_union(pieces[owner == name]).buffer(1.5 * CUT_DEG)
    exteriors = [
        p.exterior for p in shapely.get_parts(region) if p.area >= min_region_deg2
    ]
    rows.append({
        "subbasin": name,
        "subbasin_id": helcom_id,
        "geometry": shapely.multilinestrings(exteriors),
    })
regions = gpd.GeoDataFrame(rows, crs="EPSG:4326")
regions_summary = regions.assign(
    parts=shapely.get_num_geometries(regions.geometry.to_numpy()),
    length_deg=shapely.length(regions.geometry.to_numpy()),
)
print(regions_summary[["subbasin", "subbasin_id", "parts", "length_deg"]].to_string())
assert (regions_summary["parts"] > 0).all(), "a subbasin got no region"

# %%
regions.to_file(regions_path, driver="GeoJSON")
print(f"wrote {regions_path}")
