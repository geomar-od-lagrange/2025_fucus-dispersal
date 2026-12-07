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
# # Subbasin connectivity matrices
#
# HELCOM subbasin→subbasin **residence** connectivity, pooled over release
# years, for one release `season` and one age horizon at a time.
#
# Two stores feed this, selected by the `member` parameter:
#
# | `member` | store | value column | population |
# |---|---|---|---|
# | `""` | `024c` connectivity | `n_obs` | all particles (land seeds as `-1` rows) |
# | rate-model tag | `024g` survconn | `w_obs` | real drifters only, weighted by `exp(−A)` |
#
# The `024g` store also carries `n_obs` over *its* population, so the
# weighted/unweighted comparison in the survival-weighted run is made on an
# identical row set (see
# [hexbinning_and_connectivity.md](../docs/hexbinning_and_connectivity.md)).
#
# Three views:
#
# 1. **Raw matrix**, half-decade log classes, pooled over the whole reduction
#    window `age < max_age_days` — the magnitude picture. Rows differ by
#    orders of magnitude.
# 2. **Emission fraction** `x / x.sum(axis=1)` — the fraction of an origin's
#    particle-time that sits in each target, one figure per age horizon
#    `T` (cumulative, half-open `age < T` days, the same convention as 026's
#    horizons). Rows sum to 1, so origins are comparable. Fixed classes at
#    1–2–5 per decade over 10⁻⁵–1.
# 3. **Interannual range** — the emission fraction recomputed per release
#    year; mean / min / max per (origin, target, horizon).
#
# In a survival-weighted run views 2 and 3 carry one extra target column,
# **stranded**: the particle-time the `exp(−A)` weighting removed from the
# origin's row, rebuilt from the `024e` beaching store of the same member.
# With it each row adds up to the origin's *unweighted* particle-time, so the
# row shows where the released material sits *and* how much of it beached,
# instead of normalising the beaching loss away.
#
# Both stores are cut to the same window, `age < max_age_days`: 024g records
# its own window in each partition's `df.attrs` (asserted to cover this one),
# while the 024c store is uncapped, so without the cut the weighted and the
# unweighted raw matrix would cover different ages.
#
# Connectivity here is **residence** (particle-timesteps in the target
# subbasin), not particle flux. Subbasin id `-1` = unnamed/outside and is
# excluded from every matrix (reported as a dropped fraction). Both axes run
# west → east and carry three-letter subbasin codes (the key is 029's
# where-stranded map). No Dask cluster; parquet-only.

# %%
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from cmcrameri import cm as cmc
from matplotlib.colors import BoundaryNorm

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the hex-aggregate store; also the figure/export root.
output_root = "../output"
# Which regime's connectivity partitions to read; one regime per run.
regime = "surface_stokes"
# Hex radius of the store (built by 024a/024c/024g). Must match files on disk.
hex_radius = 6000
# Age-bin granularity of the store being read (must match 024c/024g; a 024g
# read asserts it against the partitions' attrs).
age_bin_days = 10
# Reduction window (d): both stores are cut to ages < max_age_days, so the
# weighted and unweighted matrices cover the same ages. A 024g read asserts
# its partitions' own window covers it.
max_age_days = 180
# Cumulative age horizons to draw, in days. Each must be a multiple of
# age_bin_days and ≤ max_age_days.
time_horizons_days_csv = "30,60,90,180"
# Release season: one of DJF, MAM, JJA, SON, ALL.
season = "ALL"
# Release years pooled: "first-last" (inclusive) or one year ("2019").
# Partitions of other years stay on disk unopened (2025 is partial).
release_years = "2016-2024"
# Rate-model member tag. "" reads the unweighted 024c connectivity store;
# any other string reads the 024g survconn store for that member and uses its
# survival-weighted `w_obs`. Opaque — never parsed.
member = ""

# %% [markdown]
# # Season months
#
# Derived here, not in the parameters cell (primitives only there). Release
# month is taken from `release_doy` against the partition's year, so the
# conversion is leap-correct.

# %%
SEASON_MONTHS = {
    "DJF": [12, 1, 2],
    "MAM": [3, 4, 5],
    "JJA": [6, 7, 8],
    "SON": [9, 10, 11],
    "ALL": list(range(1, 13)),
}

# %% [markdown]
# # Parse parameters / layout

# %%
output_root = Path(output_root)
store_root = output_root / "HexAggregates"

if season not in SEASON_MONTHS:
    raise ValueError(f"season {season!r} not one of {sorted(SEASON_MONTHS)}")
season_months = SEASON_MONTHS[season]
# `release_years` is "first-last" (inclusive) or a single year.
first_year, _, last_year = release_years.partition("-")
analysis_years = range(int(first_year), int(last_year or first_year) + 1)
assert len(analysis_years), f"release_years {release_years!r} is an empty range"
print(f"release years in the analysis: {analysis_years[0]}–{analysis_years[-1]}")

time_horizons_days = [int(x) for x in time_horizons_days_csv.split(",") if x]
for h in time_horizons_days:
    assert h % age_bin_days == 0, (
        f"horizon {h} d is not a multiple of age_bin_days {age_bin_days} d"
    )
    assert h <= max_age_days, f"horizon {h} d is past max_age_days {max_age_days} d"
assert max_age_days % age_bin_days == 0, (
    f"max_age_days {max_age_days} is not a multiple of age_bin_days {age_bin_days}"
)

member_tag = member or "unweighted"
value_col = "w_obs" if member else "n_obs"
# Plain-language figure titles; the run keys stay in filenames and prints.
REGIME_LABELS = {
    "surface": "surface",
    "surface_stokes": "surface + Stokes drift",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}
SEASON_LABELS = {"ALL": "all seasons"}
title_context = ", ".join([
    REGIME_LABELS.get(regime, regime),
    SEASON_LABELS.get(season, season),
    "survival-weighted" if member else "unweighted",
])
print(f"regime={regime}, season={season} (months {season_months}), "
      f"member={member_tag}, value column {value_col!r}")

figure_dir = output_root / "Figures" / "028"
figure_dir.mkdir(parents=True, exist_ok=True)
export_dir = output_root / "Exports" / "028"
export_dir.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# # Read the store
#
# `024c` writes one partition per `(regime, year)`; `024g` one per
# `(regime, year, month, member)`, or one per `(regime, year, member)` when it
# ran with `release_month = 0`. Both carry `n_obs`; only `024g` carries
# `w_obs`. The release year comes from the filename so the
# `release_doy → month` conversion is leap-correct (same pattern as 026a).
#
# A 024g partition carries its build parameters as `df.attrs`. They are taken
# per file **before** the concat — pandas drops attrs that differ between the
# frames it concatenates, and `release_year`/`release_month`/`git_sha` always
# differ — and every pooled partition must agree on the window, the binning
# and the rate-model point.

# %%
subbasin_id_to_name = {
    int(k): v
    for k, v in json.loads(
        (store_root / f"HexAgg_key_r{hex_radius}m.json").read_text()
    )["subbasin_id_to_name"].items()
}

if member:
    # The `_mMM` group is optional: 024g run with `release_month = 0` writes
    # one whole-year partition per year instead of twelve monthly ones (as
    # 029/030 handle for their stores). The glob is deliberately loose and the
    # regex is what selects, so each file is matched exactly once.
    pattern = f"HexAgg_survconn_r{hex_radius}m_{regime}_*_{member}.parquet"
    year_re = re.compile(
        rf"HexAgg_survconn_r{hex_radius}m_{regime}_(\d{{4}})(?:_m(\d{{2}}))?"
        rf"_{re.escape(member)}\.parquet$"
    )
else:
    pattern = f"HexAgg_connectivity_r{hex_radius}m_{regime}_[0-9][0-9][0-9][0-9].parquet"
    year_re = re.compile(
        rf"HexAgg_connectivity_r{hex_radius}m_{regime}_(\d{{4}})\.parquet$"
    )


def find_partitions(pattern, year_re, builder):
    """Partitions in `release_years` and their release years.

    A year must not carry both a whole-year and monthly partitions (the
    optional `_mMM` group, `year_re` group 2) — they cover the same releases,
    and reading both double-counts every row.
    """
    files = []
    years_not_read = set()
    for f in sorted(store_root.glob(pattern)):
        m = year_re.search(f.name)
        if m is None:
            continue
        if int(m.group(1)) in analysis_years:
            files.append(f)
        else:
            years_not_read.add(int(m.group(1)))
    if years_not_read:
        print(f"on disk but outside release_years, not read: {sorted(years_not_read)}")
    if not files:
        raise FileNotFoundError(
            f"no partitions matching {pattern!r} for release years {release_years} "
            f"at {store_root} — run {builder}."
        )
    groups = [year_re.search(f.name).groups() for f in files]
    years = [int(g[0]) for g in groups]
    whole_year = {int(g[0]) for g in groups if year_re.groups > 1 and g[1] is None}
    mixed = sorted(y for y in whole_year if years.count(y) > 1)
    if mixed:
        raise ValueError(
            f"years {mixed} carry both a whole-year and monthly {builder} "
            f"partitions at {store_root}; remove one form before reading"
        )
    return files, years


files, partition_years = find_partitions(
    pattern, year_re, "024g" if member else "024c"
)

# Keys every pooled 024g partition must share: the reduction window, the
# binning and the rate-model point. Provenance (builder, git_sha,
# slurm_job_id) and the partition's identity (release_year, release_month)
# legitimately differ and are not compared.
POOLED_KEYS = (
    "max_age_days", "age_bin_days", "output_dt_hours", "w_c", "tau_strong_hours",
    "tau_calm_days", "delta", "trap_flat", "trap_wall", "band_m",
)


def pooled_attrs(attrs, store):
    """The build attrs every pooled partition shares, from one `df.attrs`
    per partition."""
    old = sum("max_age_days" not in a for a in attrs)
    if old:
        raise ValueError(
            f"{old} of {len(attrs)} {store} partition(s) carry no build attrs "
            f"(old schema, written before max_age_days was recorded) — rebuild "
            f"them with the current 024e/024f/024g reducers"
        )
    distinct = {tuple(a[k] for k in POOLED_KEYS) for a in attrs}
    if len(distinct) > 1:
        raise ValueError(
            f"pooled {store} partitions disagree on {POOLED_KEYS}: "
            f"{sorted(distinct)} — rebuild them at one setting"
        )
    return dict(zip(POOLED_KEYS, distinct.pop()))


def release_month(year, doy):
    """Calendar month of `release_doy` in `year` (leap-correct)."""
    return pd.to_datetime(
        (year * 1000 + doy.astype("int32")).astype(str), format="%Y%j"
    ).dt.month


parts = []
store_attrs = []
for f, year in zip(files, partition_years):
    df = pd.read_parquet(f).reset_index(drop=True)
    store_attrs.append(df.attrs)
    df = df[df["age_bin"] * age_bin_days < max_age_days].copy()
    df["release_year"] = year
    df["release_month"] = release_month(year, df["release_doy"])
    parts.append(df)
conn = pd.concat(parts, ignore_index=True)
print(f"read {len(files)} partition(s), years {sorted(set(partition_years))}; "
      f"{len(conn):,} rows at ages < {max_age_days} d")

if member:
    window = pooled_attrs(store_attrs, "024g survconn")
    assert window["age_bin_days"] == age_bin_days, (
        f"store age_bin_days {window['age_bin_days']} != {age_bin_days}"
    )
    assert window["max_age_days"] >= max_age_days, (
        f"024g window {window['max_age_days']} d < max_age_days {max_age_days} d "
        f"— rebuild 024g or lower max_age_days"
    )
    print(f"024g partitions agree on {window}")

# Release-doy coverage per year, taken before the season filter: it is what
# tells a partial release year from a hole in the build.
doy_span = conn.groupby("release_year")["release_doy"].agg(["min", "max"])

conn = conn[conn["release_month"].isin(season_months)]
if conn.empty:
    raise ValueError(f"no rows left after the {season} season filter")
# Years are taken after the season filter — a year whose partitions hold no
# release in this season must not appear on the interannual axis. A year can
# legitimately miss a season: the last release year is partial (releases stop
# in May, so it has no JJA and no SON). Report every absent year with the
# release-doy range its partitions do hold, so an unexpected gap is visible in
# the log rather than silent, and 032 reads the same coverage off the stores.
years = sorted(int(y) for y in conn["release_year"].unique())
for y in sorted(set(partition_years) - set(years)):
    print(f"no {season} releases in {y} (partitions cover release_doy "
          f"{doy_span.loc[y, 'min']}–{doy_span.loc[y, 'max']}); dropped from "
          f"the interannual axis")
print(f"season {season}: {len(conn):,} rows, years {years}, "
      f"months {sorted(conn['release_month'].unique())}")

# %% [markdown]
# # Stranded deposits (survival-weighted runs only)
#
# `w_obs` counts each hour at the surviving weight `exp(−A)`, so an origin's
# weighted row is short of its unweighted one by `Σ_hours (1 − exp(−A))`.
# `1 − exp(−A(t))` is the weight stranded by age `t`, i.e. the sum of the
# deposits made before `t`, so the shortfall over ages `[0, T)` is
# `Σ_deposits weight · (T − deposit_age)`. The `024e` beaching store of the
# same member holds those deposits per `(release_hex, release_doy,
# beach_age_bin)`; the deposit age is taken at its bin's midpoint, so the
# reconstruction holds to the 10-d bin resolution. Origin is the key's
# `helcom_subbasin` of `release_hex` — the assignment 024g makes — and both
# stores derive from the same 024d sidecars, so the populations match. Same
# release years and season filter as the connectivity rows; the partitions
# must agree with the 024g ones on the window, binning and rate-model point.

# %%
STRANDED = "stranded"

if member:
    beach_files, beach_years = find_partitions(
        f"HexAgg_beaching_r{hex_radius}m_{regime}_*_{member}.parquet",
        re.compile(
            rf"HexAgg_beaching_r{hex_radius}m_{regime}_(\d{{4}})(?:_m(\d{{2}}))?"
            rf"_{re.escape(member)}\.parquet$"
        ),
        "024e",
    )
    key = pd.read_parquet(
        store_root / f"HexAgg_key_r{hex_radius}m.parquet",
        columns=["hex_id", "helcom_subbasin"],
    )
    hex_subbasin = pd.Series(
        key["helcom_subbasin"].fillna(-1).astype(int).to_numpy(),
        index=key["hex_id"].astype(int),
    )

    deposit_parts = []
    beach_attrs = []
    for f, year in zip(beach_files, beach_years):
        df = pd.read_parquet(
            f, columns=["release_hex", "release_doy", "beach_age_bin", "weight"]
        )
        beach_attrs.append(df.attrs)
        # Deposits only (the never-beached residual has beach_age_bin -1).
        df = df[df["beach_age_bin"] >= 0].copy()
        df["release_year"] = year
        df["release_month"] = release_month(year, df["release_doy"])
        deposit_parts.append(df)
    beach_window = pooled_attrs(beach_attrs, "024e beaching")
    if beach_window != window:
        raise ValueError(
            f"024e partitions {beach_window} disagree with 024g {window}"
        )
    deposits = pd.concat(deposit_parts, ignore_index=True)
    deposits = deposits[deposits["release_month"].isin(season_months)]
    deposits["origin_subbasin"] = (
        hex_subbasin.reindex(deposits["release_hex"].to_numpy())
        .fillna(-1).astype(int).to_numpy()
    )
    samples_per_day = 24 / window["output_dt_hours"]
    print(f"read {len(beach_files)} 024e partition(s): {len(deposits):,} "
          f"deposit rows, Σweight {deposits['weight'].sum():,.0f} stranded")

# %% [markdown]
# # Named-subbasin axis and the matrix reduction
#
# The row/column order is fixed once, from the whole season-filtered frame, so
# every per-horizon and per-year matrix is the same shape and directly
# stackable. The order is geographic, west → east along the basin's transport
# path (Kattegat through the Belts and the Baltic Proper to the Gulfs and the
# Bothnian Bay), as 026a's overview; a subbasin present in the store but
# missing from the list is an error, not a silently unordered row.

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

present = set(conn.loc[conn["origin_subbasin"] >= 0, "origin_subbasin"]) | set(
    conn.loc[conn["target_subbasin"] >= 0, "target_subbasin"]
)
uncoded = sorted(subbasin_id_to_name[i] for i in present
                 if subbasin_id_to_name[i] not in SUBBASIN_CODE)
assert not uncoded, f"subbasins without a code / west-east position: {uncoded}"
name_to_id = {v: k for k, v in subbasin_id_to_name.items()}
named_ids = [name_to_id[n] for n in SUBBASIN_CODE if name_to_id[n] in present]
id_names = [subbasin_id_to_name[i] for i in named_ids]
print(f"{len(named_ids)} named subbasins on each axis, west → east: "
      f"{[SUBBASIN_CODE[n] for n in id_names]}")


def matrix(df, horizon, column):
    """Named-subbasin matrix of `column`, cumulative over ages `< horizon` d.

    `horizon=None` pools the whole window read (ages `< max_age_days`).
    """
    sel = df if horizon is None else df[df["age_bin"] * age_bin_days < horizon]
    sel = sel[(sel["origin_subbasin"] >= 0) & (sel["target_subbasin"] >= 0)]
    return (
        sel.pivot_table(
            index="origin_subbasin",
            columns="target_subbasin",
            values=column,
            aggfunc="sum",
        )
        .reindex(index=named_ids, columns=named_ids)
        .fillna(0.0)
    )


def emission_fraction(m):
    """Row-normalise: each origin's share of particle-time per target."""
    return m.div(m.sum(axis=1).replace(0.0, np.nan), axis=0)


def stranded(dep, horizon):
    """Particle-time stranding removed from ages `< horizon` d, per named
    origin, in the store's timestep units: Σ weight · (T − bin midpoint)."""
    sel = dep[dep["beach_age_bin"] * age_bin_days < horizon]
    age_mid = (sel["beach_age_bin"] + 0.5) * age_bin_days
    removed = sel["weight"] * (horizon - age_mid) * samples_per_day
    return (
        removed.groupby(sel["origin_subbasin"]).sum()
        .reindex(named_ids)
        .fillna(0.0)
    )


def emission_matrix(horizon, year=None):
    """Emission fraction at `horizon`, pooled or for one release year.

    A survival-weighted run appends the stranded column before normalising,
    so each row's denominator is the origin's unweighted particle-time.
    """
    rows = conn if year is None else conn[conn["release_year"] == year]
    m = matrix(rows, horizon, value_col)
    if member:
        dep = deposits if year is None else deposits[deposits["release_year"] == year]
        m[STRANDED] = stranded(dep, horizon)
    return emission_fraction(m)


def code(c):
    """Tick label of an axis entry: the subbasin code, or the column name."""
    return SUBBASIN_CODE[subbasin_id_to_name[c]] if c in subbasin_id_to_name else c


# Colormap override (docs/visualisations.md, 028): batlow, multi-hue with
# monotonic lightness, so neighbouring log classes differ in hue as well as
# lightness and connectivity reads apart from the occupancy maps' turbo.
MATRIX_CMAP = cmc.batlow


def draw(ax, values, columns, norm):
    """imshow one origin × target matrix with subbasin codes as tick labels.

    A trailing stranded column is set off from the subbasins by one blank
    (NaN) column, labelled above the matrix (a label under it would push the
    axis label down by its own length), and each of its cells carries the
    share as a whole percentage: the stranded shares crowd the top class or
    two, where the colour alone cannot rank them.
    """
    values = np.asarray(values, dtype=float)
    xpos = list(range(len(columns)))
    if columns[-1] == STRANDED:
        values = np.insert(values, len(columns) - 1, np.nan, axis=1)
        xpos[-1] += 1
        for i, v in enumerate(values[:, -1]):
            if np.isfinite(v):
                ax.text(xpos[-1], i, f"{100 * v:.0f}", ha="center", va="center")
    im = ax.imshow(values, norm=norm, cmap=MATRIX_CMAP)
    # Tick labels set at plot time only (AGENTS.md: don't mutate the frame
    # index for presentation).
    if columns[-1] == STRANDED:
        ax.set_xticks(xpos[:-1], [code(c) for c in columns[:-1]])
        top = ax.secondary_xaxis("top")
        top.set_xticks([xpos[-1]], ["stranded (%)"])
        # Right-aligned on the column: centred, it would run off the page.
        top.get_xticklabels()[0].set_horizontalalignment("right")
    else:
        ax.set_xticks(xpos, [code(c) for c in columns])
    ax.set_yticks(range(len(id_names)), [code(i) for i in named_ids])
    ax.set_xlabel("target subbasin")
    ax.set_ylabel("origin subbasin")
    return im


def half_decade(x, up):
    """Exponent k of the half-decade edge 10**(k/2) at or above (`up`) or at
    or below `x`; the 1e-9 slack keeps an exact edge on itself."""
    k = 2 * np.log10(x)
    return int(np.ceil(k - 1e-9)) if up else int(np.floor(k + 1e-9))


def colorbar(fig, ax, im, label, ticks, tick_labels):
    """Shared-width colorbar under the matrix, labelled at `ticks`."""
    cb = fig.colorbar(im, ax=ax, location="bottom", label=label)
    cb.set_ticks(ticks, labels=tick_labels)
    return cb


# Print-ready: full text width (180 mm) at 300 dpi. This overrides the
# project's "no figsize/dpi" default because these panels go into the
# manuscript at a fixed column width (rationale in docs/visualisations.md).
PAGE_WIDTH_IN = 180 / 25.4
# Margins (in) around the cell grid at that width: the code tick labels and
# axis label at the left; the titles above; tick labels, axis label and the
# colorbar below, plus the stranded column's label above where there is one.
# The figure height follows from square cells filling the remaining width, so
# the matrix spans the page with minimal white space.
MARGIN_LEFT_IN, MARGIN_RIGHT_IN = 0.65, 0.05
MARGIN_TOP_IN, MARGIN_BOTTOM_IN = 0.8, 1.1
STRANDED_LABEL_IN = 0.25


def matrix_figure(columns):
    """Figure + axes sized so the origin × target matrix over `columns`, in
    square cells, fills the page width; a stranded column brings a blank gap
    column and the room for its label above the matrix."""
    has_stranded = columns[-1] == STRANDED
    cell = (PAGE_WIDTH_IN - MARGIN_LEFT_IN - MARGIN_RIGHT_IN) / (
        len(columns) + has_stranded
    )
    fig, ax = plt.subplots(layout="constrained")
    fig.set_size_inches(
        PAGE_WIDTH_IN,
        len(named_ids) * cell + MARGIN_TOP_IN + MARGIN_BOTTOM_IN
        + has_stranded * STRANDED_LABEL_IN,
    )
    return fig, ax


def save(fig, name):
    fig.savefig(figure_dir / name, dpi=300)  # print-ready, see above
    print(f"  wrote {figure_dir / name}")
    plt.show()


# %% [markdown]
# # View 1 — raw residence matrix, log scale
#
# Pooled over the whole window, ages `< max_age_days`. The log scale is not
# cosmetic: the within-subbasin diagonal dominates by orders of magnitude, so a
# linear scale washes out every cross-subbasin entry. One discrete class per
# half decade over up to ten decades below the peak: this is the magnitude
# picture, unbounded and ~10 decades wide, where the emission views' 1–2–5
# classes would run to ~30 colours. Zeros are masked to NaN so empty
# cells render blank rather than as the bottom of the colour scale.

# %%
raw = matrix(conn, None, value_col)
total = conn[value_col].sum()
dropped = 1.0 - raw.to_numpy().sum() / total
print(f"raw matrix {raw.shape}, {dropped:.1%} of {value_col} dropped as -1 "
      f"origin/target")

raw_values = raw.to_numpy()
# One class per half decade, edges 10**(k/2), from the smallest non-zero cell
# to the largest. Counts have no fixed range the way a fraction does, and the
# span runs to ~10 decades, so 1–2–5 classes would give ~30 colours. Floored
# RAW_FLOOR_DECADES below the peak: the unweighted counts start at one sample
# and stay above it, but the survival-weighted `exp(−A)` tail runs to 1e-25
# and would otherwise spread the scale over ~70 classes.
RAW_FLOOR_DECADES = 10
k_peak = half_decade(raw_values.max(), up=True)
k_min = half_decade(raw_values[raw_values > 0].min(), up=False)
k_floor = max(k_min, k_peak - 2 * RAW_FLOOR_DECADES)
raw_edges = 10.0 ** (np.arange(k_floor, k_peak + 1) / 2)
raw_norm = BoundaryNorm(
    raw_edges, ncolors=MATRIX_CMAP.N, extend="min" if k_min < k_floor else "neither"
)
print(f"raw classes: {len(raw_edges) - 1} half decades from {raw_edges[0]:.3g} "
      f"to {raw_edges[-1]:.3g}; smallest non-zero cell {raw_values[raw_values > 0].min():.3g}")
# Decades labelled — every decade up to eight of them, then every n-th, so
# the labels never touch.
raw_exps = [round(np.log10(e)) for e in raw_edges if np.isclose(np.log10(e), round(np.log10(e)))]
raw_step = int(np.ceil(len(raw_exps) / 8))
raw_exps = [x for x in raw_exps if (x - raw_exps[-1]) % raw_step == 0]
fig, ax = matrix_figure(named_ids)
im = draw(ax, np.where(raw_values > 0, raw_values, np.nan), named_ids, norm=raw_norm)
colorbar(fig, ax, im, f"residence ({value_col})", [10.0 ** x for x in raw_exps],
         [f"$10^{{{x}}}$" for x in raw_exps])
# Run context and horizon as one two-line figure title: the combined string
# overruns the 180 mm page on one line, and a separate axes title can be
# pushed into the figure title once the fixed-aspect matrix fills the page.
fig.suptitle(f"{title_context}\nage < {max_age_days} d")
save(fig, f"SubbasinConnectivity_raw_{regime}_{season}_{member_tag}_T{max_age_days}d.png")

# %% [markdown]
# # View 2 — emission fraction per age horizon
#
# `x / x.sum(axis=1)`: the share of an origin's cumulative particle-time
# (ages `< T` days) that sits in each target. Rows sum to 1, so origins with
# very different release counts are directly comparable. In a
# survival-weighted run the row includes the **stranded** column (last,
# after a blank gap): the denominator is then the origin's unweighted
# particle-time and the stranded cell the share of it lost to beaching.
# One figure per horizon, on one discrete log scale shared across horizons —
# the off-diagonal shares span several decades, and a common scale makes the
# horizons comparable figure to figure. Discrete classes rather than a
# continuous ramp: a cell's class is read off the colorbar, where a
# continuous gradient blurs neighbouring shares into one hue.

# %%
emission = {h: emission_matrix(h) for h in time_horizons_days}
targets = emission[time_horizons_days[0]].columns.tolist()

# One fixed scale for every emission figure (horizons, regimes, members): a
# fraction is bounded by 1, and five decades below it the shares stop
# mattering. The non-zero cells sit mostly in 1e-5–1 (medians 1e-3–3e-2);
# below it runs a sparse tail, to ~1e-8 unweighted and ~1e-17 survival-
# weighted (exp(−A)), that would stretch the scale until every
# meaningful cell reads the same colour (docs/visualisations.md).
# Classes at 1–2–5 per decade, 15 of them over 1e-5–1: a class is a readable
# value range on the colorbar. Shares under 1e-5 take the `extend="min"`
# colour.
EMISSION_DECADES = 5
EMISSION_BOUNDS = [
    m * 10.0**e for e in range(-EMISSION_DECADES, 0) for m in (1, 2, 5)
] + [1.0]
norm = BoundaryNorm(EMISSION_BOUNDS, ncolors=MATRIX_CMAP.N, extend="min")
# Every edge labelled, log-axis style: the decades as powers of ten, the 2 and
# 5 edges by their mantissa ("%g" decimals collide at the low end).
emission_labels = [
    f"$10^{{{e}}}$" if m == 1 else f"{m}"
    for e in range(-EMISSION_DECADES, 0) for m in (1, 2, 5)
] + ["1"]
stacked = np.concatenate([e.to_numpy().ravel() for e in emission.values()])
print(f"emission classes: edges {EMISSION_BOUNDS}; peak {np.nanmax(stacked):.3g}, "
      f"{(stacked[stacked > 0] < EMISSION_BOUNDS[0]).mean():.1%} of the non-zero "
      f"cells under the floor")

# One figure per horizon rather than a panel grid: 17 codes per axis need
# cells of a few mm, which a four-panel grid on a 180 mm page cannot give.
for h in time_horizons_days:
    values = emission[h].to_numpy()
    fig, ax = matrix_figure(targets)
    im = draw(ax, np.where(values > 0, values, np.nan), targets, norm=norm)
    colorbar(fig, ax, im, "emission fraction", EMISSION_BOUNDS, emission_labels)
    fig.suptitle(f"{title_context}\nage < {h} d")
    save(fig, f"SubbasinConnectivity_emission_{regime}_{season}_{member_tag}_T{h}d.png")

# %% [markdown]
# # View 3 — interannual range of the emission fraction
#
# The emission fraction recomputed per release year, reduced to mean / min /
# max per (origin, target, horizon), one figure per horizon. Cells are
# annotated with the mean and the min–max range only when the matrix is small
# enough for the text to fit (≲ 12×12); the HELCOM level-2 axis is larger than
# that, so the annotation is normally off and the range lives in the CSV.

# %%
ANNOTATE_MAX_N = 12

per_year = {
    (h, y): emission_matrix(h, year=y) for h in time_horizons_days for y in years
}

# An origin that releases in no year at all has an all-NaN row in every
# year's matrix; reducing it with nanmin/nanmax is an all-NaN slice (a
# RuntimeWarning for a NaN that carries no information). Mask those rows out
# of the reduction and keep the mask — the CSV below drops them rather than
# writing bare NaN. Normalisation is per row, so a row is either all finite
# or all NaN; the mask is per origin.
spread = {}
for h in time_horizons_days:
    cube = np.stack([per_year[(h, y)].to_numpy() for y in years])
    emitting = np.isfinite(cube).any(axis=(0, 2))
    reduced = {}
    for name, reduce_ in (("mean", np.nanmean), ("min", np.nanmin), ("max", np.nanmax)):
        full = np.full(cube.shape[1:], np.nan)
        full[emitting] = reduce_(cube[:, emitting, :], axis=0)
        reduced[name] = full
    reduced["emitting"] = emitting
    spread[h] = reduced
    if not emitting.all():
        print(f"age < {h} d: {(~emitting).sum()} origin(s) with no release in "
              f"any year, dropped from the interannual export")

for h in time_horizons_days:
    mean = spread[h]["mean"]
    fig, ax = matrix_figure(targets)
    im = draw(ax, np.where(mean > 0, mean, np.nan), targets, norm=norm)
    if len(named_ids) <= ANNOTATE_MAX_N:
        for i in range(len(named_ids)):
            for j in range(len(named_ids)):
                if mean[i, j] > 0:
                    ax.text(
                        j, i,
                        f"{mean[i, j]:.2g}\n{spread[h]['min'][i, j]:.1g}–"
                        f"{spread[h]['max'][i, j]:.1g}",
                        ha="center", va="center",
                    )
    colorbar(fig, ax, im, "emission fraction (mean over years)", EMISSION_BOUNDS,
             emission_labels)
    fig.suptitle(f"{title_context}\n"
                 f"age < {h} d, {len(years)}-year mean")
    save(fig, f"SubbasinConnectivity_interannual_{regime}_{season}_{member_tag}_T{h}d.png")

# %% [markdown]
# # CSV exports
#
# Long-form (origin, target, value) rather than wide matrices: the recipients
# join them against their own tables, and the by-year file needs a mean/min/max
# triple per cell that a wide layout cannot hold. In a survival-weighted run
# the two emission-fraction files carry `target_subbasin == "stranded"` rows
# alongside the subbasin targets; the `n_obs` file has none (it is the
# unweighted residence).

# %%
def long_form(values, columns, column):
    names = [subbasin_id_to_name.get(c, c) for c in columns]
    return pd.DataFrame(
        {
            "origin_subbasin": np.repeat(id_names, len(names)),
            "target_subbasin": np.tile(names, len(id_names)),
            column: np.asarray(values).ravel(),
        }
    )


for h in time_horizons_days:
    stem = f"connectivity_{regime}_{season}_{member_tag}_T{h}d"

    n_obs_m = matrix(conn, h, "n_obs")
    long_form(n_obs_m.to_numpy(), named_ids, "n_obs").to_csv(
        export_dir / f"{stem}_n_obs.csv", index=False
    )

    long_form(emission[h].to_numpy(), targets, "emission_fraction").to_csv(
        export_dir / f"{stem}_emission_fraction.csv", index=False
    )

    by_year = long_form(spread[h]["mean"], targets, "emission_fraction_mean")
    by_year["emission_fraction_min"] = spread[h]["min"].ravel()
    by_year["emission_fraction_max"] = spread[h]["max"].ravel()
    by_year["n_years"] = len(years)
    by_year = by_year[np.repeat(spread[h]["emitting"], len(targets))]
    by_year.to_csv(export_dir / f"{stem}_emission_fraction_by_year.csv", index=False)

    print(f"  wrote {stem}_{{n_obs,emission_fraction,emission_fraction_by_year}}.csv")

# %% [markdown]
# # Validation / summary

# %%
print(f"regime={regime}, hex_radius={hex_radius} m, age_bin_days={age_bin_days}, "
      f"max_age_days={max_age_days}, season={season}, member={member_tag}, "
      f"value={value_col}")
print(f"years pooled: {years}")
print(f"matrix: {len(named_ids)}×{len(named_ids)} named subbasins; "
      f"{dropped:.1%} of {value_col} outside them")

for h in time_horizons_days:
    m = matrix(conn, h, value_col)
    e = emission[h]
    # Origins that never release (present on the target axis only) have an
    # all-NaN row; every row that carries residence must normalise to 1.
    emitting = m.sum(axis=1) > 0
    rows = e[emitting].sum(axis=1)
    assert np.allclose(rows.to_numpy(), 1.0), rows
    diag = np.diag(e[named_ids].to_numpy())
    print(
        f"\nage < {h:>4} d: total {value_col} {m.to_numpy().sum():,.0f}, "
        f"mean self-retention {np.nanmean(diag):.3f} "
        f"(min {np.nanmin(diag):.3f}, max {np.nanmax(diag):.3f})"
    )
    top = e[named_ids].stack().sort_values(ascending=False)
    off = top[[i != j for i, j in top.index]].head(3)
    for (o, t), v in off.items():
        print(f"    top off-diagonal: {subbasin_id_to_name[o]} → "
              f"{subbasin_id_to_name[t]}  {v:.3f}")

if member:
    w = conn["w_obs"].sum()
    n = conn["n_obs"].sum()
    print(f"\nsurvival weighting: Σw_obs / Σn_obs = {w / n:.3f} over the "
          f"{season} season, ages < {max_age_days} d")

    # Closure of the stranded column: per named origin, the weighted
    # particle-time over every target (-1 included) plus the stranded
    # particle-time against the unweighted particle-time. Off zero only by
    # the 10-d deposit-age binning.
    print("\nstranded column: closure (Σw_obs + stranded) / Σn_obs − 1 per "
          "origin, all targets; stranded share of the row")
    for h in time_horizons_days:
        sel = conn[(conn["age_bin"] * age_bin_days < h) & (conn["origin_subbasin"] >= 0)]
        per_origin = sel.groupby("origin_subbasin")[["w_obs", "n_obs"]].sum()
        closure = (
            per_origin["w_obs"] + stranded(deposits, h).reindex(per_origin.index)
        ) / per_origin["n_obs"] - 1
        share = emission[h][STRANDED].dropna()
        print(f"  age < {h:>4} d: closure {closure.min():+.4f} … {closure.max():+.4f}; "
              f"stranded share {share.min():.3f} … {share.max():.3f} "
              f"(min {subbasin_id_to_name[share.idxmin()]}, "
              f"max {subbasin_id_to_name[share.idxmax()]})")
