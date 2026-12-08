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
# How the production beaching model plays out along a few real drifters.
# Per drifter, five panels share the age axis (hourly, `[0, max_age_days)`):
#
# 1. distance to land (the sidecar's `dist`, 25 m steps; beyond the sampled
#    `band_max_m` it is not resolved and left blank), the `band_m` band marked;
# 2. onshore Stokes `w_on`, the threshold `w_c` marked;
# 3. the shore trap factor `trap = trap_wall + (trap_flat − trap_wall)·ff/100`,
#    shown in band only (outside it the rate is zero whatever the shore);
# 4. the beaching rate `1/τ` (h⁻¹) on a linear axis: `τ = ∞` outside the band
#    or below `w_c` maps to 0, where a log-`τ` axis would be blank most of
#    the time;
# 5. the surviving weight `W = exp(−A)`, `A` the running sum of the per-hour
#    exponent `a = Δt/τ`.
#
# Everything comes from the `024d` beaching-forcing sidecar with `024e`'s
# per-step exponent, copied (notebooks own their utilities), at the rate-model
# `member`; the residual is validated against `024e` as `039` does.
#
# **Selection.** One release date (`release_date`, or drawn with the seeded
# RNG from the dates that have both regimes' sidecars). Its two sidecars are
# reduced whole and every real drifter (the sidecar's `trajectory` coord:
# `land_seed == 0`, finite release position) is classified by explicit
# criteria, thresholds in the parameters cell; the same RNG draws one
# drifter per case:
#
# | case | regime | criterion |
# |---|---|---|
# | fast | `regime_surface` | `W` first drops below `fast_w_hi` at age ≥ `fast_onset_min_days`, then below `fast_w_lo` within ≤ `fast_window_hours`; its matched twin (below) is a real drifter with ≥ `twin_band_min_hours` in band |
# | steps | `regime_surface` | `steps_n_min`–`steps_n_max` beaching events each removing ≥ `steps_drop_min` of the weight at its onset, none more than `steps_drop_max`, and `W(max_age_days)` ≤ `steps_w_end_max` |
# | offshore | `regime_surface` | `W(max_age_days)` ≥ `offshore_w_end_min`, at most `offshore_band_share_max` of the hours in band and at least `offshore_far_share_min` beyond the sampled `band_max_m` |
# | twin | `regime_contrast` | the matched twin of the fast case: same release date and trajectory index, i.e. the same release cell and slot (`010` seeds cells in a fixed order; see `039`); the within-cell position is jittered per run, so the twins start in the same cell, not at the same point |
#
# A beaching event is a run of hours with `a > 0`, runs separated by fewer
# than `steps_merge_gap_hours` merged; its weight loss is
# `1 − exp(−Σ a)` over the run, the share of the weight at its onset it
# removes.
#
# **Layout.** Cases as columns, quantities as rows, each row on one y scale:
# one figure, every quantity compared across cases at a glance.
#
# Reads `w_on`, `dist`, `ff` of two sidecars and the `024e` month partition
# per regime; no Dask cluster.

# %%
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

# %% [markdown]
# # Parameters

# %% tags=["parameters"]
# Read root of the 024d sidecars and the 024e store; write root for the figure.
output_root = "../output"
# Regime of the fast, steps and offshore cases, and of the matched twin.
regime_surface = "surface_stokes"
regime_contrast = "bottom_ub49"
# Release date "YYYYMMDD"; empty = drawn from release_years with the RNG.
release_date = ""
# Release years the date is drawn from: "first-last" (inclusive) or one year.
release_years = "2016-2024"
# RNG seed of the date and case draws.
seed = 20261208
# Window from release (days); obs are hourly.
max_age_days = 180

# --- selection criteria ---
# fast: W < fast_w_hi first at age >= fast_onset_min_days, then W < fast_w_lo
# within fast_window_hours.
fast_w_hi = 0.9
fast_w_lo = 0.1
fast_window_hours = 24
fast_onset_min_days = 5.0
# steps: events = runs of a > 0, merged across gaps < steps_merge_gap_hours.
steps_merge_gap_hours = 120
steps_drop_min = 0.1
steps_drop_max = 0.8
steps_n_min = 3
steps_n_max = 6
steps_w_end_max = 0.2
# offshore: W at the window end, the largest share of hours in band and the
# smallest share beyond band_max_m (a drifter with almost no in-band hours is
# typically one held still a few cells off the coast, not one offshore).
offshore_w_end_min = 0.99
offshore_band_share_max = 0.2
offshore_far_share_min = 0.25
# twin: the fast case's bed twin spends at least this many hours in band, so
# the contrast is a coastal bed drifter, not one that never meets the band.
twin_band_min_hours = 240
# Line width (pt) of the time series; see the figure cell for the rationale.
line_lw = 0.8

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
regimes = [regime_surface, regime_contrast]
first_year, _, last_year = release_years.partition("-")
years_read = range(int(first_year), int(last_year or first_year) + 1)
max_age_h = max_age_days * 24

REGIME_LABELS = {
    "surface_stokes": "surface + Stokes",
    "surface": "surface",
    "bottom": "bottom",
    "bottom_ub49": "bottom, bed friction",
}
CASE_LABELS = {
    "fast": "one event",
    "steps": "partial steps",
    "offshore": "offshore",
    "twin": "bed twin",
}

# Print-ready: 180 mm page width, 300 dpi (docs/visualisations.md); the
# height gives each of the five rows ~25 mm.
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
# # Release date
#
# A date counts when both regimes have a sidecar for it.

# %%
sidecars = {}
for r in regimes:
    sidecars[r] = {}
    for year in years_read:
        for sc in sorted((output_root / "BeachingForcing" / r / str(year)).glob("*.zarr")):
            sidecars[r][sc.name.split("_")[2]] = sc
dates = sorted(set(sidecars[regime_surface]) & set(sidecars[regime_contrast]))
print(f"release dates with both sidecars: {len(dates)}")

rng = np.random.default_rng(seed)
print(f"RNG seed: {seed}")
if release_date:
    date = next((d for d in dates if d.startswith(release_date)), None)
    assert date is not None, f"no release date {release_date!r} with both sidecars"
else:
    date = dates[rng.integers(len(dates))]
print(f"release date: {date}")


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


# %%
sc = {}
n_traj_source = {}
a = {}
W = {}
for r in regimes:
    ds = xr.open_zarr(sidecars[r][date])
    assert ds.attrs["band_max_m"] >= band_m, (ds.attrs["band_max_m"], band_m)
    assert ds.attrs["window_days"] >= max_age_days, (ds.attrs["window_days"], max_age_days)
    assert ds.attrs["hex_radius"] == hex_radius, (ds.attrs["hex_radius"], hex_radius)
    n_traj_source[r] = ds.attrs["n_traj_source"]
    sc[r] = ds[["w_on", "dist", "ff", "hex"]].isel(obs=slice(0, max_age_h)).load()
    _, _, a[r] = beaching_exponent(sc[r].w_on.values, sc[r].dist.values, sc[r].ff.values)
    W[r] = np.exp(-np.cumsum(a[r], axis=1))
    print(
        f"{r}: {sc[r].sizes['trajectory']:,} real drifters; beached by {max_age_days} d "
        f"{100 * (1 - W[r][:, -1].mean()):.1f} %"
    )
print(f"sidecars read and reduced: {time.time() - t_start:.0f} s")

# %% [markdown]
# # Validation against 024e
#
# 024e stores weights per `(release_hex, release_doy)`, not per trajectory.
# Per regime the residual `Σ W(max_age_days)` per `release_hex` of the whole
# sidecar is compared with that date's `beach_hex == -1` rows of the 024e
# month partition, whose attrs must also carry this rate-model point.

# %%
for r in regimes:
    ours = pd.Series(W[r][:, -1]).groupby(sc[r].release_hex.values).sum()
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
        store.loc[(store.release_doy == sc[r].attrs["release_doy"]) & (store.beach_hex == -1)]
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
# # Candidates
#
# Each criterion of the table above, on the `regime_surface` sidecar.


# %%
def first_below(W, x):
    """First hour with `W < x` per row; -1 where `W` never drops below `x`."""
    below = W < x
    return np.where(below.any(axis=1), below.argmax(axis=1), -1)


def event_losses(a_row):
    """Weight loss `1 − exp(−Σa)` of each beaching event of one drifter."""
    hours = np.flatnonzero(a_row > 0)
    runs = np.split(hours, np.flatnonzero(np.diff(hours) > steps_merge_gap_hours) + 1)
    return np.array([1 - np.exp(-a_row[run].sum()) for run in runs if run.size])


traj_s = sc[regime_surface].trajectory.values
traj_c = sc[regime_contrast].trajectory.values
# Twins pair by index, so both regimes must have seeded the same trajectories.
assert len(set(n_traj_source.values())) == 1, (date, n_traj_source)
W_s = W[regime_surface]
W_end = W_s[:, -1]

t_hi = first_below(W_s, fast_w_hi)
t_lo = first_below(W_s, fast_w_lo)
dist_c = sc[regime_contrast].dist.values
twin_band_h = pd.Series(
    ((dist_c.astype("int16") * 25 < band_m) & (dist_c != 255)).sum(axis=1), index=traj_c
)
has_twin = np.isin(traj_s, traj_c)
coastal_twin = has_twin.copy()
coastal_twin[has_twin] = twin_band_h.loc[traj_s[has_twin]].to_numpy() >= twin_band_min_hours
fast = (t_lo >= 0) & (t_hi >= fast_onset_min_days * 24) & (t_lo - t_hi <= fast_window_hours)
print(
    f"fast: {fast.sum():,} drifters, {(fast & has_twin).sum():,} with a "
    f"{regime_contrast} twin, {(fast & coastal_twin).sum():,} of those with "
    f">= {twin_band_min_hours} h in band; real in both: {has_twin.sum():,} of {traj_s.size:,}"
)
fast &= coastal_twin

steps = np.zeros(traj_s.size, dtype=bool)
for i in np.flatnonzero(W_end <= steps_w_end_max):
    loss = event_losses(a[regime_surface][i])
    n = (loss >= steps_drop_min).sum()
    steps[i] = (steps_n_min <= n <= steps_n_max) and loss.max() <= steps_drop_max
print(f"steps: {steps.sum():,} drifters (of {(W_end <= steps_w_end_max).sum():,} with W_end <= {steps_w_end_max})")

dist_s = sc[regime_surface].dist.values
# Hours beyond the band with a position (024d writes dist 255 for both
# "beyond band_max_m" and "no position"; hex is -1 only without one).
far_share = ((dist_s == 255) & (sc[regime_surface].hex.values >= 0)).mean(axis=1)
band_share = ((dist_s.astype("int16") * 25 < band_m) & (dist_s != 255)).mean(axis=1)
intact = W_end >= offshore_w_end_min
offshore = intact & (band_share <= offshore_band_share_max) & (far_share >= offshore_far_share_min)
print(
    f"offshore: {offshore.sum():,} drifters of {intact.sum():,} with W_end >= "
    f"{offshore_w_end_min}; those {intact.sum():,} spend a median "
    f"{100 * np.median(band_share[intact]):.0f} % of hours in band and "
    f"{100 * np.median(far_share[intact]):.0f} % beyond {sc[regime_surface].attrs['band_max_m']:g} m"
)

# %% [markdown]
# # Draw one drifter per case

# %%
picked = {}  # case: (regime, sidecar row)
for case, cand in {"fast": fast, "steps": steps, "offshore": offshore}.items():
    assert cand.any(), f"no {case} candidate on {date}"
    picked[case] = (regime_surface, rng.choice(np.flatnonzero(cand)))
twin_row = np.searchsorted(traj_c, traj_s[picked["fast"][1]])
assert traj_c[twin_row] == traj_s[picked["fast"][1]]
picked["twin"] = (regime_contrast, twin_row)

rows = []
for case, (r, i) in picked.items():
    loss = event_losses(a[r][i])
    d = sc[r].dist.values[i]
    rows.append({
        "case": case,
        "regime": r,
        "trajectory": int(sc[r].trajectory.values[i]),
        "release_hex": int(sc[r].release_hex.values[i]),
        "band_h": int(((d.astype("int16") * 25 < band_m) & (d != 255)).sum()),
        "beyond_band_max_h": int((d == 255).sum()),
        "rate_on_h": int((a[r][i] > 0).sum()),
        "events_ge_min": int((loss >= steps_drop_min).sum()),
        "largest_event_loss": float(loss.max()) if loss.size else 0.0,
        **{f"W_{t}d": float(W[r][i, t * 24 - 1]) for t in (30, 90, max_age_days)},
    })
print(pd.DataFrame(rows).set_index("case").round(3).to_string())

# %% [markdown]
# # Figure

# %%
age = xr.DataArray(
    np.arange(max_age_h) / 24, dims="obs", attrs={"long_name": "age", "units": "d"}
)
panels = {}
for case, (r, i) in picked.items():
    dist = sc[r].dist.values[i]
    in_band = (dist.astype("int16") * 25 < band_m) & (dist != 255)
    trap = trap_wall + (trap_flat - trap_wall) * sc[r].ff.values[i] / 100
    # Short labels: a 25 mm row holds no more; the markdown above spells them out.
    panels[case] = xr.Dataset(
        {
            "dist": ("obs", np.where(dist != 255, dist * 0.025, np.nan),
                     {"long_name": "distance", "units": "km"}),
            "w_on": ("obs", sc[r].w_on.values[i].astype("float32"),
                     {"long_name": "$w_\\mathrm{on}$", "units": "m s⁻¹"}),
            "trap": ("obs", np.where(in_band, trap, np.nan), {"long_name": "trap"}),
            "inv_tau": ("obs", a[r][i] / output_dt_hours, {"long_name": "1/τ", "units": "h⁻¹"}),
            "W": ("obs", W[r][i], {"long_name": "W"}),
        },
        coords={"age": age},
    ).swap_dims(obs="age")

fig, axes = plt.subplots(5, len(panels), sharex=True, sharey="row", layout="constrained")
fig.set_size_inches(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN)
for j, (case, ds) in enumerate(panels.items()):
    r, i = picked[case]
    for k, v in enumerate(ds.data_vars):
        # Override: thinner lines; 4320 hourly samples share a ~40 mm panel
        # and the default 1.5 pt merges neighbouring spikes into a block.
        ds[v].plot(ax=axes[k, j], linewidth=line_lw)
    axes[0, j].set_title(
        f"{CASE_LABELS[case]}\n{REGIME_LABELS[r]}\n#{int(sc[r].trajectory.values[i])}"
    )
    # Thresholds in C1, the data in C0 (default cycle).
    axes[0, j].axhline(band_m / 1000, color="C1")
    axes[1, j].axhline(w_c, color="C1")
for k in range(1, 5):
    for ax in axes[k]:
        ax.set_title("")
for ax in axes.flat:
    ax.label_outer()
axes[-1, 0].set_xlim(0, max_age_days)
axes[-1, 0].set_xticks(np.arange(0, max_age_days + 1, 60))
fig.suptitle(
    f"release {date[:4]}-{date[4:6]}-{date[6:8]}, member {member}\n"
    f"orange: band {band_m:g} m (distance), $w_c$ = {w_c:g} m s⁻¹ ($w_\\mathrm{{on}}$)"
)

fig_path = figure_dir / f"BeachingTimeSeries_{regime_surface}_{regime_contrast}_{date[:8]}.png"
fig.savefig(fig_path, dpi=FIGURE_DPI)
print(f"wrote {fig_path}")
print(f"runtime {time.time() - t_start:.0f} s")
