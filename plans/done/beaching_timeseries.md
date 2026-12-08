# 041: per-trajectory beaching time series

Implemented: see [visualisations.md, "Notebook 041"](../../docs/visualisations.md#notebook-041--beaching-time-series-special-case).

Draft figure for the authors (not a paper figure yet): how the production
beaching model (docs/beaching.md, Eq. 6 of the methods, `W(t)`) plays out
along single drifters. No map.

## What is plotted

Per selected trajectory, five panels sharing the age axis (0–180 d, hourly),
all from the 024d sidecar with 024e's per-step exponent (copied as in 039,
production member `step_wc0p1_ts3_tcinf_tf1_tw0_b750`, tag rebuilt and
asserted):

1. distance to land `dist·25` (m; 255 = beyond the sampled 5 km → gap), the
   750 m band marked;
2. onshore Stokes `w_on`, `w_c = 0.10` m/s marked;
3. shore trap factor `trap = trap_wall + (trap_flat − trap_wall)·ff/100`
   (= `ff/100` at production), in band only (gap outside);
4. the instantaneous rate `1/τ` (h⁻¹), linear: 0 outside the band or below
   `w_c` (τ = ∞) maps to zero cleanly, whereas a log τ axis would be blank
   most of the time;
5. `W(t) = exp(−A(t))`, `A` the running sum of `a = Δt/τ`.

## Selection

One release date, drawn with the seeded RNG from the dates with both
regimes' sidecars in `release_years` (or fixed via `release_date`). Its two
sidecars (`surface_stokes`, `bottom_ub49`) are reduced whole; candidates by
explicit criteria (all thresholds in the parameters cell), one drawn per
case with the same RNG:

| case | regime | criterion |
|---|---|---|
| fast | surface_stokes | `W` first < 0.9 at ≥ 5 d, then < 0.1 within ≤ 24 h; its matched index is a real drifter in `bottom_ub49` with ≥ 240 h in band |
| steps | surface_stokes | 3–6 beaching events (runs of `a > 0` merged across gaps < 120 h) each removing 10–80 % of the weight at its onset, none > 80 %, `W(180 d)` ≤ 0.2 |
| offshore | surface_stokes | `W(180 d)` ≥ 0.99, ≤ 20 % of hours in band and ≥ 25 % beyond the sampled 5 km (`dist == 255`) |
| contrast | bottom_ub49 | the matched twin (same date and trajectory index = same release cell and slot, 039) of the fast case |

Exploration (three dates): no surface drifter with `W ≈ 1` is ≥ 90 % of
hours beyond 5 km; those with ≤ 2 % in band are held still a few cells off
the coast (max displacement < 20 km, `dist` never changes), hence the
combined band/far criterion. Most `W ≈ 1` surface drifters sit in band
20–45 % of the time, on wall shore or without a strong-wave hour; the
notebook prints the median shares. The twin's in-band criterion was added
after the first draw gave a bed twin that never entered the band.

## Layout

Cases as columns, the five quantities as rows, `sharex` per figure and
`sharey` per row: one figure, and each quantity is compared across cases
on one scale. 180 mm / 300 dpi like the 025–040 figures.

## Validation

As 039: residual `Σ W(max_age_days)` per `release_hex` of each whole
sidecar against the `beach_hex == -1` rows of that date in the 024e month
partition, plus its attrs; max rel. diff < 1e-5.

## Files

`notebooks/041_BeachingTimeSeries.{py,md,ipynb}`,
`scripts/041_BeachingTimeSeries_job.sh` (seed as optional argument),
output `Figures/041/BeachingTimeSeries_<regimes>_<date>.png`; docs:
visualisations.md "Notebook 041" + overview row, job_scripts.md row,
AGENTS.md stage line.
