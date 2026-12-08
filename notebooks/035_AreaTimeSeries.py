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
# # Beaching and the area holding the cloud vs. elapsed time
#
# Two time series on one age axis, one line per regime. The cumulative
# percentage of released drifters **beached** by age `T` (029's beaching
# curve, one 024e rate-model member shared by all regimes), and the R1 area of
# plans/done/horizons_and_weighting.md D6: the smallest
# water area holding a share `q` of the particle-time accumulated by horizon
# `T` (cumulative, ages in `[0, T)`), drawn as its square root (a length
# scale) with the area itself on a secondary axis.
# Beaching is cumulative by age just as the area is by horizon, so "beached
# by T" and "area at horizon T" share the x axis.
#
# Reads only CSV exports — no parquet, no Dask: 026's
# `Exports/026/026_areas_<regime>_<season>_<tag>.csv`, each regime at its own
# weighting tag (a 024f rate-model member, or `unweighted` for the 024
# counts), and 029's `Exports/029/stranded_curve_<regime>_<season>_<member>.csv`
# per regime. Runs after 026 and 029 for every regime it draws. The
# `seasons` layout (one swarm per checkpoint, one point per regime × season ×
# release year) reads instead 029's per-release-year curves
# `Exports/029/stranded_curve_by_year_<regime>_<season>_<member>.csv` and 026's
# per-year area rows.
#
# `pooled` (every release year summed) is the line; the per-release-year
# min–max of the same reduction is the shaded band. A pooled value need not
# lie inside the band: the pooled ranking is over summed weights, not an
# average of yearly areas.

# %%
import itertools
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.markers import MarkerStyle

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of 026's and 029's exports; write root for the figure.
output_root = "../output"
# Hex radius 026 ran at. Labels the figure only: the 026 area CSV names
# carry no radius, so this must match the 026 run that wrote them.
hex_radius = 6000
# Regimes to draw, in drawing order, and each one's 026 weighting tag (a 024f
# rate-model member, or "unweighted"), position by position.
regimes_csv = "surface_stokes,bottom_ub49"
tags_csv = "step_wc0p1_ts3_tcinf_tf1_tw0_b750,step_wc0p1_ts3_tcinf_tf1_tw0_b750"
# 024e rate-model member of the beaching panel, shared by every regime of
# regimes_csv: the 029 runs whose beaching curves are drawn.
beaching_member = "step_wc0p1_ts3_tcinf_tf1_tw0_b750"
# Release season: DJF, MAM, JJA, SON or ALL.
season = "ALL"
# Figure layout: "regimes" draws `season`, one line per regime (beached %,
# √area with the area on a secondary axis); "seasons" draws one swarm per
# checkpoint with one point per regime × release season × release year
# (beached %, √area), and ignores `season`.
layout = "regimes"
# Checkpoints (d) of the "seasons" layout: age / horizon T, each one an
# age-bin edge both exports hold.
checkpoints_csv = "10,30,60,90,120,150,180"
# Share of the particle-time whose holding area is drawn; must be one of the
# q values 026 exported.
area_quantile = 0.9

# %% [markdown]
# # Parse parameters

# %%
SEASONS = ("DJF", "MAM", "JJA", "SON", "ALL")
if season not in SEASONS:
    raise ValueError(f"season {season!r} not one of {SEASONS}")
LAYOUTS = ("regimes", "seasons")
if layout not in LAYOUTS:
    raise ValueError(f"layout {layout!r} not one of {LAYOUTS}")
# The seasons the run reads: one, or the four release seasons.
read_seasons = [season] if layout == "regimes" else ["DJF", "MAM", "JJA", "SON"]
regimes = [r.strip() for r in regimes_csv.split(",") if r.strip()]
checkpoints = [int(c) for c in checkpoints_csv.split(",") if c.strip()]
tags = [t.strip() for t in tags_csv.split(",") if t.strip()]
if len(regimes) != len(tags):
    raise ValueError(f"{len(regimes)} regimes {regimes} but {len(tags)} tags {tags}")

output_root = Path(output_root)
export_dir = output_root / "Exports" / "026"
beached_dir = output_root / "Exports" / "029"

# Print-ready output: one full text-width (180 mm) figure at 300 dpi, so it
# lands in the manuscript at its final size (rationale in
# docs/visualisations.md).
FIGURE_WIDTH_IN = 180 / 25.4
FIGURE_DPI = 300

figure_dir = output_root / "Figures" / "035"
figure_dir.mkdir(parents=True, exist_ok=True)

print(f"layout {layout}, seasons {read_seasons}, q = {area_quantile:g}, regimes {list(zip(regimes, tags))}; "
      f"beaching member {beaching_member}")

# %% [markdown]
# # Read the 026 area exports
#
# One CSV per regime, columns `horizon_days, q, scope, area_km2, length_km`,
# `scope` = `pooled` or a release year. A missing CSV is reported and that
# regime left out, so a partial consumer run (one regime's 026 done) still
# draws; no CSV at all raises. A CSV without rows at `area_quantile` raises:
# that is a parameter mismatch with 026, not a missing run.

# %%
frames = []
missing = []
for (regime, tag), s in itertools.product(zip(regimes, tags), read_seasons):
    path = export_dir / f"026_areas_{regime}_{s}_{tag}.csv"
    if not path.exists():
        missing.append(path)
        print(f"MISSING: {path} — {regime} ({tag}, {s}) is NOT drawn; run 026 for it")
        continue
    df = pd.read_csv(path, dtype={"scope": str})
    df = df[np.isclose(df["q"], area_quantile)]
    if df.empty:
        raise ValueError(f"{path.name}: no rows at q = {area_quantile:g}")
    frames.append(df.assign(regime=regime, tag=tag, season=s))
    years = sorted(s for s in df["scope"].unique() if s != "pooled")
    print(
        f"{path.name}: horizons {df['horizon_days'].min()}–{df['horizon_days'].max()} d "
        f"({df['horizon_days'].nunique()}), release years {years}"
    )
if not frames:
    raise FileNotFoundError(f"none of the 026 area exports exist: {[str(p) for p in missing]}")
areas = pd.concat(frames, ignore_index=True)
drawn = [r for r in regimes if r in set(areas["regime"])]

# %% [markdown]
# # Read the 029 beaching curves
#
# One CSV per regime, columns `age_days, stranded_pct, stranded_pct_year_min,
# stranded_pct_year_max, n_years`, `age_days` the age-bin right edge `T`
# (beaching at ages < T), `#` header lines carrying the run's provenance. As
# for the area CSVs, a missing curve is reported and that regime left out of
# the beaching panel; no curve at all raises, since the figure's top panel
# would have nothing to show.

# %%
# Keyed (regime, season).
beached = {}
beached_missing = []
for regime, s in itertools.product(regimes, read_seasons):
    path = beached_dir / f"stranded_curve_{regime}_{s}_{beaching_member}.csv"
    if not path.exists():
        beached_missing.append(path)
        print(f"MISSING: {path} — {regime} ({s}) beaching is NOT drawn; run 029 for it")
        continue
    curve = pd.read_csv(path, comment="#").set_index("age_days")
    beached[(regime, s)] = curve
    print(f"{path.name}: ages {curve.index.min()}–{curve.index.max()} d ({len(curve)}), "
          f"{int(curve['n_years'].iloc[0])} release years")
if not beached:
    raise FileNotFoundError(
        f"none of the 029 beaching curves exist: {[str(p) for p in beached_missing]}"
    )

# %% [markdown]
# # Read the 029 per-release-year beaching curves (`seasons` layout)
#
# One CSV per regime and season, columns `age_days, release_year,
# stranded_pct`, one row per age and release year (`#` provenance lines) —
# the points of the season figure's panel (a). Missing CSVs are reported and
# left out as above.

# %%
if layout == "seasons":
    frames = []
    for regime, s in itertools.product(regimes, read_seasons):
        path = beached_dir / f"stranded_curve_by_year_{regime}_{s}_{beaching_member}.csv"
        if not path.exists():
            beached_missing.append(path)
            print(f"MISSING: {path} — {regime} ({s}) per-year beaching is NOT drawn; run 029 for it")
            continue
        frames.append(pd.read_csv(path, comment="#").assign(regime=regime, season=s))
    if not frames:
        raise FileNotFoundError("none of the 029 per-release-year beaching curves exist")
    beached_by_year = pd.concat(frames, ignore_index=True)
    print(f"per-year beaching: {len(frames)} curves, release years "
          f"{sorted(beached_by_year['release_year'].unique())}")

# %% [markdown]
# # Pooled value and interannual range
#
# Per regime and horizon: the pooled value and the min–max over the release
# years, for both the area and its square root (min/max commute with the
# square root, so the length band is the area band's root).

# %%
pooled = areas[areas["scope"] == "pooled"].set_index(["regime", "season", "horizon_days"])[
    ["area_km2", "length_km"]
]
year_range = (
    areas[areas["scope"] != "pooled"]
    .groupby(["regime", "season", "horizon_days"])[["area_km2", "length_km"]]
    .agg(["min", "max"])
)
year_range.columns = [f"{value}_year_{stat}" for value, stat in year_range.columns]
table = pooled.join(year_range).sort_index()
print(
    f"area holding {100 * area_quantile:g} % of particle-time, seasons {read_seasons}; "
    f"pooled with per-release-year min–max"
)
print(table.round(1).to_string())

# %% [markdown]
# # Figure
#
# Two panels stacked on a shared age axis, from the top: (a) beached % of
# released, (b) `√area` on the left axis — lines and bands drawn in √area —
# with the area on a right-hand secondary axis in 10³ km², read off the same
# curves. √area is the primary quantity: a length scale grows roughly
# linearly where the area grows quadratically. Area ticks sit at round
# multiples of 50 · 10³ km²; on the square scale they crowd towards the top,
# so a tick closer than a label height to the one below is dropped. One colour per regime, a fixed
# default-cycle index per regime (`REGIME_CYCLE_INDEX`), so a regime keeps
# its colour whichever regimes are drawn or missing; shared by the regime's
# line, its band and its legend entry in every panel. One default legend in
# panel (a), upper left, names the regimes for both panels: the
# lines start together at the first horizon, where inline labels collided,
# and (a)'s upper left stays empty (beaching rises from zero). The
# weighting of each regime goes into the caption. Panel letters sit inside
# the panels, top right. No title and no band key: the season and the band
# (per-release-year min–max) go in the caption.

# %%
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
# Plain-language line labels; the run keys stay in filenames and prints.
REGIME_LABELS = {
    "surface": "surface",
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}


# Fixed default-cycle index per regime, not the position in `regimes_csv`: a
# regime keeps its colour whichever subset is drawn (bottom_ub49 never takes
# bottom's). An unlisted regime raises.
REGIME_CYCLE_INDEX = {"surface_stokes": 0, "bottom": 1, "bottom_ub49": 2, "surface": 3}


def regime_color(regime):
    """The regime's fixed default-cycle colour."""
    return colors[REGIME_CYCLE_INDEX[regime]]


def series_panel(ax, lines, ylabel):
    """Pooled line + per-year band per series, y from zero; the line carries
    the series label for a legend. `lines` is a list of (label, color, frame,
    value column, min, max)."""
    for label, color, t, value, lo, hi in lines:
        # The band takes the line's colour so each regime reads as one
        # object; alpha keeps the other regime's line visible through it.
        ax.fill_between(t.index, t[lo], t[hi], color=color, alpha=0.3)
        # Markers mark the horizons the exported table actually holds.
        ax.plot(t.index, t[value], marker="o", color=color, label=label)
    ax.set_ylabel(ylabel)
    # From zero, so the regimes compare as ratios by eye; the top leaves a
    # text line of headroom over the highest band (at a third of the page
    # width per panel) for the panel letter.
    ax.set_ylim(0, 1.2 * max(f[hi].max() for _, _, f, _, _, hi in lines))


def area_lines(value, s):
    """The `series_panel` series of one area quantity in season `s`, one per
    drawn regime."""
    out = []
    for regime in drawn:
        tag = areas.loc[areas["regime"] == regime, "tag"].iloc[0]
        weighting = "unweighted" if tag == "unweighted" else "survival-weighted"
        out.append((
            f"{REGIME_LABELS.get(regime, regime)} ({weighting})", regime_color(regime),
            table.loc[(regime, s)], value, f"{value}_year_min", f"{value}_year_max",
        ))
    return out


if layout == "regimes":
    PANELS = [
        (
            [(REGIME_LABELS.get(regime, regime), regime_color(regime), curve,
              "stranded_pct", "stranded_pct_year_min", "stranded_pct_year_max")
             for (regime, _), curve in beached.items()],
            "beached (% of released)",
        ),
        (area_lines("length_km", season), f"√area holding {100 * area_quantile:g} % (km)"),
    ]

    fig, axes = plt.subplots(len(PANELS), 1, sharex=True, layout="constrained")
    # Print-ready width; two stacked line panels at a third of the page width
    # each, so 2/3 of the square page.
    fig.set_size_inches(FIGURE_WIDTH_IN, FIGURE_WIDTH_IN * 2 / 3)
    for ax, letter, (lines, ylabel) in zip(axes, "ab", PANELS):
        series_panel(ax, lines, ylabel)
        # Top right; the legend takes (a)'s top left.
        ax.text(0.99, 0.96, f"({letter})", transform=ax.transAxes, ha="right", va="top")
    axes[0].legend(loc="upper left")
    axes[-1].set_xlabel("age / horizon T (d)")

    # Area (10³ km²) off the √area curves: a right-hand secondary axis. The
    # inverse clips at zero so it never sees a negative area at the origin.
    ax_len = axes[-1]
    area_axis = ax_len.secondary_yaxis(
        "right",
        functions=(lambda km: np.square(km) / 1e3, lambda a: np.sqrt(1e3 * np.clip(a, 0, None))),
    )
    area_axis.set_ylabel(f"area holding {100 * area_quantile:g} % (10³ km²)")
    # Round area ticks, crowding towards the top on the square scale: walk them
    # up from 0 and keep one only if it sits at least 1.2 tick-label heights
    # (in km of √area, from the panel's laid-out height) above the last kept.
    fig.canvas.draw()
    len_top = ax_len.get_ylim()[1]
    panel_height_pt = ax_len.get_window_extent().height * 72 / fig.dpi
    label_pt = area_axis.yaxis.get_ticklabels()[0].get_fontsize()
    min_gap_km = 1.2 * label_pt / panel_height_pt * len_top
    area_ticks = [0]
    for a in range(50, int(np.square(len_top) / 1e3) + 1, 50):
        if np.sqrt(1e3 * a) - np.sqrt(1e3 * area_ticks[-1]) >= min_gap_km:
            area_ticks.append(a)
    area_axis.set_yticks(area_ticks)
    print(f"area ticks (10³ km²): {area_ticks}; min gap {min_gap_km:.0f} km of √area")
    fig_path = figure_dir / f"AreaTimeSeries_{season}_r{hex_radius}m.png"
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path}")
    plt.show()

# %% [markdown]
# # Season figure
#
# `layout = "seasons"`: two stacked panels, (a) beached % of released against
# age, (b) `√area` holding `q` against horizon, at the `checkpoints` on a
# categorical x axis. One swarm per checkpoint holds every point of that
# checkpoint (no dodge): one point per regime × release season × release year
# (029's per-year curves; 026's per-year rows), colour = regime (fixed
# default-cycle index, as in the "regimes" figure). seaborn lays the
# swarm out at draw time, so the figure is drawn once with its final size,
# y ranges and legends; every point is then mapped back to its row (the swarm
# moves x only: same regime, checkpoint and `y`) and redrawn at its swarm
# position with its season's line-drawn marker (DJF ×, MAM +, JJA open ○, SON
# open △, one stroke width), the seaborn collections removed. `warn_thresh=0`:
# seaborn warns for every swarm that has points it cannot place (put at the
# swarm's edge); the unplaced points are counted per swarm and printed. Two
# legend rows above the panels: regimes (colour), seasons (marker). y: (a)
# from zero, (b) from 250 km (the √area minimum is above it), each top at a
# round value above the highest point. Panel letters top right.

# %%
if layout == "seasons":
    # Override: season by line-drawn marker (swarmplot has no `style`); docs/visualisations.md.
    SEASON_MARKERS = {"DJF": "x", "MAM": "+", "JJA": "o", "SON": "^"}
    # Swarm marker size (pt): the smallest that reads in print at 180 mm.
    MARKER_PT = 4.5
    # Page height (mm): near the A4-float cap, to place more swarm points at
    # MARKER_PT; the 10 d beaching swarm stays crowded at any page height
    # (rationale in docs/visualisations.md).
    SEASONS_HEIGHT_MM = 240
    SWARM_HALF_WIDTH = 0.4  # seaborn's swarm width 0.8 of a category, halved
    regime_colors = {r: regime_color(r) for r in regimes}

    area_pts = areas[(areas["scope"] != "pooled") & areas["horizon_days"].isin(checkpoints)]
    beached_pts = beached_by_year[beached_by_year["age_days"].isin(checkpoints)]
    for name, pts, x in [("026 area", area_pts, "horizon_days"),
                         ("029 per-year beaching", beached_pts, "age_days")]:
        absent = sorted(set(checkpoints) - set(pts[x]))
        if absent:
            raise ValueError(f"{name} exports hold no rows at checkpoints {absent} d")
    beached_top = 10 * np.ceil(1.1 * beached_pts["stranded_pct"].max() / 10)
    length_top = 50 * (area_pts["length_km"].max() // 50 + 1)
    SWARM_PANELS = [
        (beached_pts, "age_days", "stranded_pct", (0, beached_top),
         "age (d)", "beached (% of released)"),
        # y from 250 km, not zero: the √area minimum lies above it (docs/visualisations.md).
        (area_pts, "horizon_days", "length_km", (250, length_top),
         "horizon T (d)", f"√area holding {100 * area_quantile:g} % (km)"),
    ]

    fig, axes = plt.subplots(2, 1, layout="constrained")
    # Print-ready width; page height per SEASONS_HEIGHT_MM above.
    fig.set_size_inches(FIGURE_WIDTH_IN, SEASONS_HEIGHT_MM / 25.4)
    for ax, letter, (pts, x, y, ylim, xlabel, ylabel) in zip(axes, "ab", SWARM_PANELS):
        # Final y range before the draw: the swarm is laid out in display units.
        ax.set_ylim(*ylim)
        # swarmplot draws the figure itself, before the final layout: its
        # placement warnings there are not the figure's, so they are dropped.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", ".*cannot be placed", UserWarning)
            sns.swarmplot(data=pts, x=x, y=y, order=checkpoints, hue="regime",
                          hue_order=regimes, palette=regime_colors, dodge=False,
                          size=MARKER_PT, warn_thresh=0, legend=False, ax=ax)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.text(0.99, 0.96, f"({letter})", transform=ax.transAxes, ha="right", va="top")
    fig.legend(
        handles=[plt.Line2D([], [], ls="", marker="o", color=regime_colors[r],
                            label=REGIME_LABELS.get(r, r)) for r in regimes],
        loc="outside upper center", ncols=len(regimes),
    )
    # A neutral grey for the season key: any cycle colour would read as a regime.
    axes[0].legend(
        handles=[plt.Line2D([], [], ls="", marker=m, fillstyle="none", color="0.2", label=s)
                 for s, m in SEASON_MARKERS.items()],
        loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=len(SEASON_MARKERS),
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fig.canvas.draw()  # final layout; seaborn places the swarms here
    n_warned = sum("cannot be placed" in str(w.message) for w in caught)

    color_regime = {tuple(np.round(plt.matplotlib.colors.to_rgba(c), 4)): r
                    for r, c in regime_colors.items()}
    unplaced = []
    for ax, (pts, x, y, *_) in zip(axes, SWARM_PANELS):
        placed = []
        for coll in list(ax.collections):
            offsets = coll.get_offsets()
            if len(offsets) == 0:
                continue
            coll.remove()  # removed, not hidden: a hidden swarm still re-lays out (and warns) per draw
            for (ox, oy), fc in zip(offsets, coll.get_facecolors()):
                checkpoint = checkpoints[int(round(ox))]
                regime = color_regime[tuple(np.round(fc, 4))]
                sub = pts[(pts[x] == checkpoint) & (pts["regime"] == regime)]
                dist = (sub[y] - oy).abs()
                if dist.min() > 1e-9:
                    raise ValueError(f"{regime} {checkpoint} d: swarm point {oy} matches no row")
                placed.append((dist.idxmin(), ox))
                unplaced.append((y, checkpoint, abs(ox - round(ox)) >= SWARM_HALF_WIDTH - 1e-9))
        index, xpos = zip(*placed)
        if len(set(index)) != len(pts):
            raise ValueError(f"{y}: {len(set(index))} rows matched of {len(pts)}")
        drawn_pts = pts.loc[list(index)].assign(xpos=xpos)
        for (regime, s), g in drawn_pts.groupby(["regime", "season"]):
            # Open markers so overlapping swarm points stay legible (docs/visualisations.md).
            ax.scatter(g["xpos"], g[y], marker=MarkerStyle(SEASON_MARKERS[s], fillstyle="none"),
                       color=regime_colors[regime], s=MARKER_PT ** 2)

    unplaced = pd.DataFrame(unplaced, columns=["panel", "checkpoint", "unplaced"])
    per_swarm = unplaced.groupby(["panel", "checkpoint"])["unplaced"].agg(["sum", "size"])
    per_swarm["pct"] = 100 * per_swarm["sum"] / per_swarm["size"]
    print(f"page 180 × {SEASONS_HEIGHT_MM} mm, markers {MARKER_PT} pt; seaborn warned for "
          f"{n_warned} swarm(s); swarms with unplaced points:")
    print(per_swarm[per_swarm["sum"] > 0].round(1).to_string() if per_swarm["sum"].any() else "  none")
    # Min–max over release season × release year per regime and checkpoint:
    # the spread each swarm shows, per regime.
    for name, pts, x, y in [("beached %", beached_pts, "age_days", "stranded_pct"),
                            ("√area (km)", area_pts, "horizon_days", "length_km")]:
        spread = pts.groupby(["regime", x])[y].agg(["min", "max", "size"]).unstack("regime")
        print(f"{name}, min–max (n points) over season × year:")
        print(spread.swaplevel(axis=1).sort_index(axis=1).round(1).to_string())
    fig_path = figure_dir / f"AreaTimeSeries_seasons_r{hex_radius}m.png"
    fig.savefig(fig_path, dpi=FIGURE_DPI)
    print(f"wrote {fig_path}")
    plt.show()

# %% [markdown]
# # Validation prints

# %%
print(f"area drawn: {drawn}; beaching drawn: {sorted(set(r for r, _ in beached))} "
      f"({beaching_member}), seasons {read_seasons}")
if missing or beached_missing:
    print(f"NOT drawn ({len(missing) + len(beached_missing)} missing export(s)):")
    for p in missing + beached_missing:
        print(f"  {p}")
area_pairs = set(table.index.droplevel("horizon_days"))
for regime, s in itertools.product(drawn, read_seasons):
    if (regime, s) not in area_pairs:
        continue
    t = table.loc[(regime, s)]
    outside = int(
        ((t["area_km2"] < t["area_km2_year_min"]) | (t["area_km2"] > t["area_km2_year_max"])).sum()
    )
    print(f"{regime} {s}: {len(t)} horizons, pooled outside the per-year range at {outside}; "
          f"√area {t['length_km'].iloc[0]:.0f} km at {t.index[0]} d, "
          f"{t['length_km'].iloc[-1]:.0f} km at {t.index[-1]} d")
for (regime, s), curve in beached.items():
    area_ages = set(table.loc[(regime, s)].index) if (regime, s) in area_pairs else set()
    print(f"{regime} {s} beached by {curve.index.max()} d: "
          f"{curve['stranded_pct'].iloc[-1]:.1f} % "
          f"[{curve['stranded_pct_year_min'].iloc[-1]:.1f}–"
          f"{curve['stranded_pct_year_max'].iloc[-1]:.1f}]; "
          f"area and beaching ages agree: {set(curve.index) == area_ages}")
