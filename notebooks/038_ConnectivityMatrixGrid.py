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
# # Connectivity-matrix grid: regimes × beaching weighting, two horizons
#
# One figure of 028's row-normalised subbasin **connectivity matrix** (the
# share of an origin's cumulative particle-time, ages `< T` days, spent in
# each target subbasin; rows sum to 1). Columns: every regime of
# `regimes_csv` × the weightings `weighting` selects, **with beaching** (a
# 024g rate-model member; the row carries the extra *beached* target, the
# share of the origin's unweighted particle-time lost to beaching) and / or
# **without beaching** (the unweighted 024c connectivity). Rows: the age
# horizons of `horizons_csv`. The default is the paper's figure, surface +
# Stokes drift | bottom with bed friction, with beaching; one regime with
# `weighting = "both"` gives the per-regime with | without 2×2.
#
# Reads only 028's CSV exports — no parquet, no Dask:
# `Exports/028/connectivity_<regime>_<season>_<tag>_T<h>d_share.csv` for
# every regime drawn and `tag` = `member` and / or `unweighted`. Runs after
# 028 for each of them and every horizon drawn. The matrix rendering (west →
# east axis order, three-letter codes, batlow on 1–2–5 classes over 10⁻⁵–1,
# the beached column set off by a gap with whole-percent labels) is 028's, so
# a cell reads the same here as in 028's single-matrix figures.

# %%
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from cmcrameri import cm as cmc
from matplotlib.colors import BoundaryNorm

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of 028's exports; write root for the figure.
output_root = "../output"
# Regimes to draw, one column group each, left to right.
regimes_csv = "surface_stokes,bottom_ub49"
# Weightings per regime: "with_beaching" (the 024g `member`),
# "without_beaching" (unweighted) or "both" (with | without).
weighting = "with_beaching"
# Release season 028 ran at: one of DJF, MAM, JJA, SON, ALL.
season = "ALL"
# Age horizons (d), one figure row each, top to bottom. 028 must have
# exported each of them.
horizons_csv = "30,180"
# Rate-model member of the "with beaching" columns (028's 024g tag). The
# "without beaching" columns are 028's unweighted run. Opaque — never parsed.
member = "step_wc0p1_ts3_tcinf_tf1_tw0_b750"

# %% [markdown]
# # Parse parameters / layout

# %%
output_root = Path(output_root)
export_dir = output_root / "Exports" / "028"
figure_dir = output_root / "Figures" / "038"
figure_dir.mkdir(parents=True, exist_ok=True)

horizons = [int(x) for x in horizons_csv.split(",") if x]
assert horizons, f"horizons_csv {horizons_csv!r} names no horizon"
regimes = [r.strip() for r in regimes_csv.split(",") if r.strip()]
assert regimes, f"regimes_csv {regimes_csv!r} names no regime"
# (plain-language label, 028 tag) per weighting.
WEIGHTINGS = {
    "with_beaching": [("with beaching", member)],
    "without_beaching": [("without beaching", "unweighted")],
    "both": [("with beaching", member), ("without beaching", "unweighted")],
}
if weighting not in WEIGHTINGS:
    raise ValueError(f"weighting {weighting!r} not one of {list(WEIGHTINGS)}")
weightings = WEIGHTINGS[weighting]
# Columns of the grid, left to right: (regime, weighting label, 028 tag).
COLUMNS = [(regime, label, tag) for regime in regimes for label, tag in weightings]

# Plain-language titles; the run keys stay in the filename and prints.
REGIME_LABELS = {
    "surface": "surface",
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}


def column_title(regime, label):
    """What varies across columns: the regime, the weighting, or both."""
    parts = [REGIME_LABELS.get(regime, regime)] if len(regimes) > 1 else []
    return ", ".join(parts + ([label] if len(weightings) > 1 else []))


# The suptitle names the quantity and what every column shares.
title_parts = ["connectivity matrix"]
title_parts += [REGIME_LABELS.get(regimes[0], regimes[0])] if len(regimes) == 1 else []
title_parts += [weightings[0][0]] if len(weightings) == 1 else []
if season != "ALL":
    title_parts.append(f"{season} releases")
title = ", ".join(title_parts)
print(f"regimes {regimes}, weighting {weighting}, season={season}, horizons {horizons} d, "
      f"columns {[(r, tag) for r, _, tag in COLUMNS]}")

# %% [markdown]
# # Read 028's connectivity (share) exports
#
# Long form (origin, target, share), subbasins by full name; the beached
# target only in the member's file. Pivoted to origin × target here.

# %%
# 028's name for the beached target in its exports (an input key, not a label).
BEACHED = "stranded"

# Keyed (regime, tag, horizon).
share = {}
for regime, _, tag in COLUMNS:
    for h in horizons:
        f = export_dir / f"connectivity_{regime}_{season}_{tag}_T{h}d_share.csv"
        if not f.exists():
            raise FileNotFoundError(f"{f} missing — run 028 for {regime}, {season}, {tag}")
        df = pd.read_csv(f)
        share[(regime, tag, h)] = df.pivot(
            index="origin_subbasin", columns="target_subbasin", values="share"
        )
        print(f"read {f.name}: {df['origin_subbasin'].nunique()} origins × "
              f"{df['target_subbasin'].nunique()} targets")

# %% [markdown]
# # Axis order
#
# West → east along the basin's transport path, as 028 (and 026a); a
# subbasin in the exports without a code here is an error, not a silently
# unordered row.

# %%
# Three-letter subbasin codes, west → east: the axis order and tick labels.
SUBBASIN_CODE = {
    "Kattegat": "KAT", "The Sound": "SOU", "Great Belt": "GRB", "Kiel Bay": "KIE",
    "Bay of Mecklenburg": "MEC", "Arkona Basin": "ARK", "Bornholm Basin": "BOR",
    "Gdansk Basin": "GDA", "Eastern Gotland Basin": "EGB",
    "Western Gotland Basin": "WGB", "Gulf of Riga": "GRI",
    "Northern Baltic Proper": "NBP", "Gulf of Finland": "GFI", "Åland Sea": "ALA",
    "Bothnian Sea": "BOS", "The Quark": "QUA", "Bothnian Bay": "BOB",
}

present = set()
for m in share.values():
    present |= set(m.index) | (set(m.columns) - {BEACHED})
uncoded = sorted(present - set(SUBBASIN_CODE))
assert not uncoded, f"subbasins without a code / west-east position: {uncoded}"
names = [n for n in SUBBASIN_CODE if n in present]
print(f"{len(names)} subbasins per axis, west → east: "
      f"{[SUBBASIN_CODE[n] for n in names]}")

# Targets per column: the member's file must carry the beached target, the
# unweighted one must not (028 writes it only in a survival-weighted run).
targets = {
    tag: names + ([BEACHED] if tag != "unweighted" else []) for _, tag in weightings
}
for (regime, tag, h), m in share.items():
    assert (BEACHED in m.columns) == (tag != "unweighted"), (
        f"{regime} {tag} T{h}d: beached target "
        f"{'missing' if tag != 'unweighted' else 'unexpected'}"
    )
    share[(regime, tag, h)] = m.reindex(index=names, columns=targets[tag])

# %% [markdown]
# # Matrix rendering (028's)
#
# Colour classes, colormap and the per-panel draw as in 028: 1–2–5 classes
# per decade over 10⁻⁵–1, shares under 10⁻⁵ in the `extend="min"` colour,
# zero cells blank; the beached column after one blank gap column, each cell
# labelled with its whole percentage, the column labelled under the bottom row.

# %%
# Colormap override (docs/visualisations.md, 028): batlow, multi-hue with
# monotonic lightness, so neighbouring log classes differ in hue as well as
# lightness and the connectivity matrix reads apart from the density maps' turbo.
MATRIX_CMAP = cmc.batlow

SHARE_DECADES = 5
SHARE_BOUNDS = [
    m * 10.0**e for e in range(-SHARE_DECADES, 0) for m in (1, 2, 5)
] + [1.0]
norm = BoundaryNorm(SHARE_BOUNDS, ncolors=MATRIX_CMAP.N, extend="min")
# Every edge labelled, log-axis style: decades as powers of ten, the 2 and 5
# edges by their mantissa.
share_labels = [
    f"$10^{{{e}}}$" if m == 1 else f"{m}"
    for e in range(-SHARE_DECADES, 0) for m in (1, 2, 5)
] + ["1"]


def code(c):
    """Tick label of an axis entry: the subbasin code, or the column name."""
    return SUBBASIN_CODE.get(c, c)


def draw(ax, values, columns, label_beached):
    """imshow one origin × target matrix with subbasin codes as tick labels.

    A trailing beached column is set off from the subbasins by one blank
    (NaN) column, labelled under the matrix with the target codes when
    `label_beached` (the bottom row only: a label above the matrix would
    lift that panel's column title out of line with its neighbour's), and
    each of its cells carries
    the share as a whole percentage: the beached shares crowd the top class
    or two, where the colour alone cannot rank them. The target codes are
    set vertical: at half page width a cell is narrower than a horizontal
    three-letter code.
    """
    values = np.asarray(values, dtype=float)
    xpos = list(range(len(columns)))
    if columns[-1] == BEACHED:
        values = np.insert(values, len(columns) - 1, np.nan, axis=1)
        xpos[-1] += 1
        for i, v in enumerate(values[:, -1]):
            if np.isfinite(v):
                ax.text(xpos[-1], i, f"{100 * v:.0f}", ha="center", va="center")
    im = ax.imshow(values, norm=norm, cmap=MATRIX_CMAP)
    # Tick labels set at plot time only (AGENTS.md: don't mutate the frame
    # index for presentation).
    labels = [code(c) for c in columns]
    if columns[-1] == BEACHED and label_beached:
        labels[-1] = "beached %"
    ax.set_xticks(xpos, labels, rotation="vertical")
    ax.set_yticks(range(len(names)), [code(n) for n in names])
    return im


# %% [markdown]
# # The grid
#
# Columns share the origin axis, so only the left column carries origin
# codes; rows share the target axis per column, so only the bottom row
# carries target codes. Width ratios follow the column counts (17 subbasins,
# plus gap and beached column with beaching), so every cell is the same square and
# the rows line up across columns. Row labels sit left of the origin axis
# label, column titles above the top row, one colorbar for all panels.

# %%
# Print-ready: full text width (180 mm) at 300 dpi. This overrides the
# project's "no figsize/dpi" default because the figure goes into the
# manuscript at a fixed column width (rationale in docs/visualisations.md).
PAGE_WIDTH_IN = 180 / 25.4
# Margins (in) around the cell grid: origin codes, axis and row labels at the
# left, the gap between columns; title and column titles above; target codes,
# the beached label, axis label and colorbar below. The height follows from
# square cells.
MARGIN_LEFT_IN, MARGIN_RIGHT_IN, COLUMN_GAP_IN = 0.95, 0.05, 0.15
MARGIN_TOP_IN, ROW_GAP_IN, MARGIN_BOTTOM_IN = 0.9, 0.1, 0.7

n_cols = [len(targets[tag]) + (tag != "unweighted") for _, _, tag in COLUMNS]
cell = (
    PAGE_WIDTH_IN - MARGIN_LEFT_IN - MARGIN_RIGHT_IN - (len(COLUMNS) - 1) * COLUMN_GAP_IN
) / sum(n_cols)
fig, axes = plt.subplots(
    len(horizons), len(COLUMNS), layout="constrained", squeeze=False,
    gridspec_kw={"width_ratios": n_cols},
)
fig.set_size_inches(
    PAGE_WIDTH_IN,
    len(horizons) * len(names) * cell + MARGIN_TOP_IN + MARGIN_BOTTOM_IN
    + (len(horizons) - 1) * ROW_GAP_IN,
)
print(f"cell {cell * 25.4:.1f} mm; figure {fig.get_size_inches() * 25.4} mm")

for r, h in enumerate(horizons):
    for c, (regime, label, tag) in enumerate(COLUMNS):
        ax = axes[r, c]
        values = share[(regime, tag, h)].to_numpy()
        im = draw(ax, np.where(values > 0, values, np.nan), targets[tag],
                  label_beached=r == len(horizons) - 1)
        if r == 0:
            ax.set_title(column_title(regime, label))
        if r < len(horizons) - 1:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("target subbasin")
        if c == 0:
            ax.set_ylabel("origin subbasin")
            # Row label left of the origin axis label, placed against it so
            # it follows the tick-label width.
            ax.annotate(
                f"age < {h} d", xy=(0, 0.5), xycoords=ax.yaxis.label,
                xytext=(-6, 0), textcoords="offset points",
                rotation="vertical", ha="right", va="center",
            )
        else:
            ax.tick_params(labelleft=False)

# The "beached %" label lengthens the with-beaching columns' tick labels; level the
# target-axis labels of the bottom row.
fig.align_xlabels()
# pad 0.01 (default 0.05 is a fraction of the grid height): the default left a
# ~8 mm blank band between the target-axis labels and the bar (as 034).
cb = fig.colorbar(im, ax=axes, location="bottom", label="share of particle-time", pad=0.01)
cb.set_ticks(SHARE_BOUNDS, labels=share_labels)
fig.suptitle(title)

name = f"ConnectivityMatrixGrid_{'_'.join(regimes)}_{weighting}_{season}.png"
fig.savefig(figure_dir / name, dpi=300)  # print-ready, see above
print(f"wrote {figure_dir / name}")
plt.show()

# %% [markdown]
# # Summary

# %%
for regime, h in itertools.product(regimes, horizons):
    print(f"{regime}, age < {h} d:")
    for _, tag in weightings:
        m = share[(regime, tag, h)]
        if tag != "unweighted":
            s = m[BEACHED].dropna()
            print(f"    beached share {s.min():.3f} … {s.max():.3f} "
                  f"(min {s.idxmin()}, max {s.idxmax()})")
        # Closure: every origin's row (beached included) sums to 1.
        rows = m.dropna(how="all").sum(axis=1)
        assert np.allclose(rows, 1.0), (regime, tag, h, rows)
        diag = np.diag(m[names].to_numpy())
        print(f"    {tag}: {len(rows)} origins with particle-time, rows sum to 1 within "
              f"{np.abs(rows - 1).max():.1e}, self-retention "
              f"{np.nanmin(diag):.3f} … {np.nanmax(diag):.3f}")
