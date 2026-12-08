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
# counts), and 029's `Exports/029/beached_curve_<regime>_<season>_<member>.csv`
# per regime. Runs after 026 and 029 for every regime it draws. The
# `seasons` layout (one jittered strip per checkpoint and regime, one point per
# season × release year) reads instead 029's per-release-year curves
# `Exports/029/beached_curve_by_year_<regime>_<season>_<member>.csv` and 026's
# per-year area rows.
#
# `pooled` (every release year summed) is the line; the per-release-year
# min–max of the same reduction is the shaded band. A pooled value need not
# lie inside the band: the pooled ranking is over summed weights, not an
# average of yearly areas.

# %%
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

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
# √area with the area on a secondary axis); "seasons" draws one jittered strip
# per checkpoint and regime with one point per release season × release year
# (beached %, √area), and ignores `season`.
layout = "regimes"
# Checkpoints (d) of the "seasons" layout: age / horizon T, each one an
# age-bin edge both exports hold.
checkpoints_csv = "10,30,60,90,120,150,180"
# Share of the particle-time whose holding area is drawn; must be one of the
# q values 026 exported.
area_quantile = 0.9
# RNG seed of the "seasons" layout's x jitter.
seed = 35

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
# One CSV per regime, columns `age_days, beached_pct, beached_pct_year_min,
# beached_pct_year_max, n_years`, `age_days` the age-bin right edge `T`
# (beaching at ages < T), `#` header lines carrying the run's provenance. As
# for the area CSVs, a missing curve is reported and that regime left out of
# the beaching panel; no curve at all raises, since the figure's top panel
# would have nothing to show.

# %%
# Keyed (regime, season).
beached = {}
beached_missing = []
for regime, s in itertools.product(regimes, read_seasons):
    path = beached_dir / f"beached_curve_{regime}_{s}_{beaching_member}.csv"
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
# beached_pct`, one row per age and release year (`#` provenance lines) —
# the points of the season figure's panel (a). Missing CSVs are reported and
# left out as above.

# %%
if layout == "seasons":
    frames = []
    for regime, s in itertools.product(regimes, read_seasons):
        path = beached_dir / f"beached_curve_by_year_{regime}_{s}_{beaching_member}.csv"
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
# so a tick closer than a label height to the one below is dropped. One colour per regime, the
# default cycle in `regimes_csv` order (S C0, F C1, as in 039); shared by the regime's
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


def regime_color(regime):
    """The regime's default-cycle colour, by its position in `regimes_csv`."""
    return colors[regimes.index(regime)]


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
              "beached_pct", "beached_pct_year_min", "beached_pct_year_max")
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
# `layout = "seasons"`: a grid of panels, rows (a, b) beached % of released
# against age, (c, d) `√area` holding `q` against horizon, columns one regime
# each (titled), every panel on its own matplotlib-autoscaled y range (beached
# % from zero, headroom for the panel letter), at the `checkpoints` on a
# categorical x axis. One jittered strip per checkpoint and panel: one dot per
# release season × release year of that regime (029's per-year curves; 026's
# per-year rows), x jittered uniformly within ±0.3 of the category (RNG
# `seed`, printed), so every point is drawn. Season by colour from Paul Tol's
# muted set (DJF indigo, MAM green, JJA sand, SON rose): distinguishable under
# protanopia, deuteranopia and tritanopia and in greyscale, and clear of the
# regime colours C0/C1. One legend row above the panels: seasons. Panel
# letters top right.

# %%
if layout == "seasons":
    # Override: Tol muted, not the default cycle: C0/C1 mean S/F elsewhere in the
    # paper and C2/C3 (green/red) merge under deutan/protan CVD; docs/visualisations.md.
    SEASON_COLORS = {"DJF": "#332288", "MAM": "#117733", "JJA": "#DDCC77", "SON": "#CC6677"}
    # Strip marker size (pt): the smallest that reads in print at 180 mm.
    MARKER_PT = 4.5
    # Page height (mm): near the A4-float cap (rationale in docs/visualisations.md).
    SEASONS_HEIGHT_MM = 240
    JITTER_HALF_WIDTH = 0.3  # uniform x jitter, in categories
    rng = np.random.default_rng(seed)
    print(f"jitter RNG seed {seed}")

    area_pts = areas[(areas["scope"] != "pooled") & areas["horizon_days"].isin(checkpoints)]
    beached_pts = beached_by_year[beached_by_year["age_days"].isin(checkpoints)]
    for name, pts, x in [("026 area", area_pts, "horizon_days"),
                         ("029 per-year beaching", beached_pts, "age_days")]:
        absent = sorted(set(checkpoints) - set(pts[x]))
        if absent:
            raise ValueError(f"{name} exports hold no rows at checkpoints {absent} d")
    # Rows: quantity; columns: regime, each panel on its own y range.
    QUANTITIES = [
        (beached_pts, "age_days", "beached_pct", "age (d)", "beached (% of released)"),
        (area_pts, "horizon_days", "length_km", "horizon T (d)",
         f"√area holding {100 * area_quantile:g} % (km)"),
    ]

    fig, axes = plt.subplots(len(QUANTITIES), len(drawn), squeeze=False, layout="constrained")
    # Print-ready width; page height per SEASONS_HEIGHT_MM above.
    fig.set_size_inches(FIGURE_WIDTH_IN, SEASONS_HEIGHT_MM / 25.4)
    letters = iter("abcdefghijklmnopqrstuvwxyz")
    for row, (pts, x, y, xlabel, ylabel) in enumerate(QUANTITIES):
        for col, regime in enumerate(drawn):
            ax = axes[row, col]
            sub = pts[pts["regime"] == regime]
            # Checkpoints as categories 0..n-1, each point jittered within its category.
            xpos = (sub[x].map({c: i for i, c in enumerate(checkpoints)})
                    + rng.uniform(-JITTER_HALF_WIDTH, JITTER_HALF_WIDTH, len(sub)))
            for s, c in SEASON_COLORS.items():
                is_s = sub["season"] == s
                ax.scatter(xpos[is_s], sub.loc[is_s, y], color=c, s=MARKER_PT ** 2)
            ax.set_xticks(range(len(checkpoints)), checkpoints)
            if y == "beached_pct":
                ax.set_ylim(bottom=0)  # from zero: beaching rises from none
            # A text line of headroom over the highest point for the panel letter.
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, hi + 0.06 * (hi - lo))
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel if col == 0 else "")
            if row == 0:
                ax.set_title(REGIME_LABELS.get(regime, regime))
            ax.text(0.98, 0.97, f"({next(letters)})", transform=ax.transAxes, ha="right", va="top")
    fig.legend(
        handles=[plt.Line2D([], [], ls="", marker="o", color=c, label=s)
                 for s, c in SEASON_COLORS.items()],
        loc="outside upper center", ncols=len(SEASON_COLORS),
    )
    print(f"page 180 × {SEASONS_HEIGHT_MM} mm, markers {MARKER_PT} pt, "
          f"jitter ±{JITTER_HALF_WIDTH} category")
    # Min–max over release season × release year per regime and checkpoint:
    # the spread each strip shows, per regime.
    for name, pts, x, y in [("beached %", beached_pts, "age_days", "beached_pct"),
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
          f"{curve['beached_pct'].iloc[-1]:.1f} % "
          f"[{curve['beached_pct_year_min'].iloc[-1]:.1f}–"
          f"{curve['beached_pct_year_max'].iloc[-1]:.1f}]; "
          f"area and beaching ages agree: {set(curve.index) == area_ages}")
