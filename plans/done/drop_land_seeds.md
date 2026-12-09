Implemented: see [hexbinning_and_connectivity.md](../../docs/hexbinning_and_connectivity.md) (real drifters only), [beaching.md](../../docs/beaching.md) (024d `hex_labelling = "position"`) and [job_scripts.md](../../docs/job_scripts.md) (the rerun chain).

# Drop land seeds from every store; label sidecar hexes at the exact position

Author ruling: land seeds (010's per-trajectory `land_seed`) must never enter a
product. This plan also fixes a bug found while checking for land seeds. 024d
labels hexes by raster cell, so its hexes differ from 024's.

**Author decisions (2026-12-08).**
(a) 024: full rerun, land seeds dropped at the source (`isel` on
`land_seed == 0` before labelling; assert no `release_hex = -1`).
(b) 024d: full rerun, `hex` = `hp.label` at the exact position (as 024), with
a `hex_labelling = "position"` sidecar attr that `sidecar_is_current` and the
024e/f/g reducers check.
(c) 024b: code gets the same selection, no rerun (output unchanged).
024c: no logic change, rerun after 024. 036 stays. "Beaching" terminology
stays. Same day, scope addition: the hex-union origin ring (key hexes,
+0.25 hex radius) is the only origin ring in 025/026a/026b; 006 no longer
writes `subbasin_regions.geojson`.

**Status.** Code, docs and the chain script
(`scripts/submit_land_seed_rerun.sh`) are implemented; validated on a
subset (see "Verification"). Not yet submitted: the authors submit after the
cost estimate.

## Findings

**Hex-set mismatch, 026 T=180 d ALL r6000.** The unweighted export
(024 counts) and the weighted export (024f) disagree. surface_stokes: 14 hexes
only weighted, 8 only unweighted. bottom_ub49: 11 / 3. bottom: 10 / 1.
Land seeds do not cause it: 026 drops `release_hex < 0`, and the populations
match exactly. For surface_stokes 2019, `release_hex = -1` rows have only
`target_hex = -1`. The count at doy 341, bin 0 is 7 200 960, which is
30 004 land seeds × 240. The real-drifter totals of 024 and 024f `occ` are
both 17 985 672 000, and both hold 999 204 000 samples in bin 0. So
age-window edges, NaN tails and the population are all ruled out.

**The cause is the hex assignment.** 024d's sidecar `hex` is the hex id of the
nearest 500 m EPSG:3035 raster cell centre (`build_beaching_raster`, "Hex id
of every cell centre"). It is not `hp.label` at the particle position, which
024 uses. Snapping moves a position by up to 354 m. That flips 2.0–2.5 % of
finite samples per zarr into a neighbouring hex, which matches the
perimeter × displacement / area estimate for 6 km hexes. Traced cases
(surface_stokes):

| release | sidecar hex | exact hex (024) | samples | drifters |
|---|---|---|---|---|
| 2019-12-07 | 8804 (only weighted; water 0.03 km²) | 8541 | 138 749 / 138 749 | 1 180 |
| 2024-02-05 | 1258 (only weighted) | 1361 / 1466 | 133 983 / 3 471 | 2 311 |
| 2017-12-27 | 2504 | 2502 (only unweighted; water 0.02 km²) | 17 239 | 593 |

Example: traj 101, obs 871, (21.82816 E, 60.59854 N). `hp.label` gives 8541;
the sidecar gives 8804.

The effect on pooled products is small, but it is a systematic error. For
surface_stokes 2019, Σ|occ − counts| per hex is 2.2 % of the total. The
per-hex relative difference has median 0.9 %, p90 3.7 % and p99 24 %. Sliver
and zero-water hexes are hit hardest (up to 39×). The area holding 90 % moves
by 0.05 %. 024g target subbasins move by 0.06 % of samples, with at most
24 % in one cell. The same label feeds 024e `beach_hex`, so the "where
beached" maps shift too.

## Store audit

| store | land seeds | code | paper consumers |
|---|---|---|---|
| 024 counts | **held**, as `release_hex = target_hex = -1` rows (34.6 % of n_obs < 180 d) | `024_BuildHexAggregates.py:150` `where(ds.land_seed == 0)` NaN-masks them and `hex_connectivity_dask` labels them -1; validation `:183` allows -1 | 026, 026a, 026b, 025, 034 filter `release_hex >= 0` (026 `:335/:338`, 026a `:368/:374`, 026b `:305`, 025 `:302`, 034 `:327/:329`), so no figure value includes them. Figs: 026 unweighted maps, 026a unweighted T180, 034 map and length, 035 (via 026 area CSVs), 037, 040 |
| 024b distance | excluded | `024b_BuildHexDistance.py:176` NaN-mask, then `ddf[ddf["release_hex"] >= 0]` (`:195`) | 027 (no paper figure) |
| 024c connectivity | **held**, as `origin_subbasin = -1` (mixed with real drifters released outside named subbasins) | `024c_BuildHexConnectivity.py:112-114` `.fillna(-1)` on the counts' `release_hex = -1` | 028 unweighted drops origin −1 from every matrix (`:437`, `:826`), but its "dropped" share includes them. That is paper FACTS `main.tex:677-678` (surface_stokes 38.6 %, bottom 34.9 %, bottom_ub49 34.8 %). 038 and 032 Table C read 028 CSVs |
| 024d sidecar | excluded | `024d_BuildBeachingForcing.py:656` `real = isfinite(lon[:,0]) & (land_seed == 0)` | via 024e/f/g |
| 024e/f/g | excluded (they read the sidecar only) | none needed | 029, 030, 031, 033, 034 (beached %), 035, 026/026a weighted, 028/038 weighted, 032 |
| 036 | reads `land_seed` from the trajectory zarrs | `036_SeedingMap.py:176` | seeding map and FACTS `main.tex:96` |
| 039 | excluded | `land_seed == 0` | trajectory overview |

With land seeds removed, the 028 −s dropped share recomputed from the current
stores is 6.05 % (surface_stokes), 0.48 % (bottom) and 0.28 % (bottom_ub49).
The +s figures are 3.8 / 0.3 / 0.3 %.

## Changes

1. **024: drop land seeds before labelling.** Select `land_seed == 0`
   trajectories (`isel` on the 1-D flag) instead of NaN-masking them. This
   also cuts about 35 % of the work. Assert that the release positions are
   finite, and that no `release_hex = -1` row exists after the groupby.
   `target_hex = -1` stays: these are domain exits.
2. **024b:** the same selection, replacing the NaN-mask and the `>= 0` filter.
   The output does not change, so it is not rerun.
3. **024c:** no logic change. Origin −1 now means only real drifters released
   in hexes outside the named subbasins.
4. **024d: label `hex` with `hp.label` at the exact position**, inside the
   existing trajectory-block loop. 3·10⁸ labels per zarr take about 85 s on
   one core, measured. Delete the raster `hex_id` and the `-1` for positions
   off the raster. Record a sidecar attr (e.g. `hex_labelling = "position"`)
   and check it in `sidecar_is_current`, so stale sidecars rebuild. Use the
   same real-drifter mask as 024: `land_seed == 0`, and assert finite
   release positions.
5. **Consumers:** delete the now-dead `release_hex < 0` sentinel branches
   (025, 026, 026a, 026b, 034). Delete 024g's "population caveat" and
   028's "all particles (land seeds as −1 rows)" row. The −s and +s runs
   then share one population.

## Reruns, in order

Costs are taken from sacct of the last production jobs.

| # | stage | units | measured cost | note |
|---|---|---|---|---|
| 1 | 024 | 3 regimes × 2016–2025 = 30 | 26 min each on 3 × 8 cores (job 24918853), ~35 % less without land seeds | parallel, ~30 min wall |
| 2 | 024c | 30 | < 1 min each, 4 cores | afterok its 024 |
| 3 | 024b | 30 | 11 min each, 3 × 8 cores | optional; output unchanged |
| 4 | 024d | 3 regimes × 686 zarrs | 50–52 min on 584 cores per regime (24921777, 24930591/2), about +25 % for labelling | independent of 1–3 |
| 5 | 024efg | 3 regimes, every member | 19–32 min on 584 cores per regime (24930594/5, 24930311) | afterok 4 |
| 6 | 025–031 ConsumersAll | 1 job | ~55 min on 12 × 8 cores (24930596) | afterok 1, 2, 5 |
| 7 | 032, 033, 034, 035, 037, 038, 040 | 1 job each | ≤ 1 h each (time limits 15 min to 1 h) | 035 and 040 after 026 and 029; 037 after 026; 038 after 028 |

036 does not change. 039 and 041 read the 024d sidecars and the 024e store
(039 rebuilds 024e's per-hour exponent from the sidecar), so they are rerun
after step 5; their values move only through the sidecar rebuild. 033 does
change: it groups 024e by `beach_hex`. 024b (row 3) is skipped (decision c).

`scripts/submit_land_seed_rerun.sh` queues the whole graph: 024 → 024c per
(regime, year); 024d → 024e/f/g per regime (full member table, incl. the 031
sweep); the 025–035 consumer matrix after both; then 033 ×5 seasons, 037,
038, 040 (one work-list job), the paper's 026a overviews at 90,180 for
surface_stokes and bottom_ub49, 039 and 041 (after 024e/f/g), and the 032
headline.

Considered and rejected, unless the authors prefer the shortcut:
- Filtering the existing 024 partitions to `release_hex >= 0`. It gives the
  same output, since the -1 rows are exactly the land seeds as verified
  above, but the store would not come from the notebook code.
- A hex-only rewrite of the existing sidecars. Saves the Stokes pass but adds
  a second code path.

## Docs and FACTS

- `docs/hexbinning_and_connectivity.md:33,47-50,90,103,141`: remove the
  land-seed sentinel and the "024/024c keep land seeds" contrast.
- `docs/visualisations.md:225-233`: replace the "~34.9 % of raw `n_obs` …
  land-seeded releases dominate" paragraph. Only `target_hex = -1` exits
  remain.
- `docs/visualisations.md:627`, `:1262` and `:535`: the counts store no longer
  holds land seeds.
- `docs/beaching.md:48`: `hex` is labelled at the exact position with the
  key's `HexProj`, as in 024. Note the cost.
- `AGENTS.md:147`: drop "unlike 024c, which keeps land seeds".
- `paper/main.tex:677-678`: replace "-s includes land seeds: 38.6 / 34.9 /
  34.8 %" with the rerun 028 values. Expected about 6.0 / 0.5 / 0.3 %. The −s
  value (6.0 %) then exceeds the +s value (3.8 %, which is weighted). The
  FACTS should say which population and weighting each value covers.
- `paper/main.tex:115-116` (≈ 35 % released over land, not counted or
  normalised) becomes literally true for every store. Check the value
  against 036: 34.4–34.6 % of trajectories in the sampled zarrs, 34.61 % of
  n_obs.
- Refresh every hex-resolved value from a 024e/f/g product after step 5.
  This covers the 029 peak-hexagon % in the captions at `:737-757`, the
  035 weighted areas, 037 median ages, the 038 +s cells and closure, 030,
  and 032 Table C. Released and beached counts (e.g. 37 460 957) do not
  change.

## 036 (seeding map)

036 stays. The land-seeded share per release cell describes the seeding
(release cells against the BSH wet mask), not dispersal. It is the evidence
behind the "≈ 35 % over land" sentence. It reads `land_seed` from the
trajectory zarrs, not from any store, so this plan does not touch it. Only its
docstring reference to "024's `release_hex = -1`" (`036_SeedingMap.py:166`,
`docs/visualisations.md:1262`) needs to go.

## Verification (tmp_drop_land_seeds/)

- 024 counts contain no `release_hex = -1` row. Σ n_obs equals the old store
  minus the old -1 rows.
- For one (regime, year), 024f `occ` per (age_bin, target_hex) equals the
  024 counts summed over `release_hex` exactly, row for row.
- The 026 T180 ALL weighted hex set is a subset of the unweighted one, for
  all three regimes.
- 024g `n_obs` equals 024c `n_obs` for origin ≥ 0.

### Results (2026-12-08, tmp_land_seed_check/)

- **024**, surface_stokes 2019, the six December releases (doy 336–361),
  rebuilt into a tmp output root: no `release_hex = -1` row; Σ n_obs
  1 808 621 760 = old store 2 762 496 000 − old −1 rows 953 874 240 (all of
  which had `target_hex = -1`); 4 574 713 rows, outer join against the old
  store's `release_hex ≥ 0` rows matches every row and every `n_obs`.
- **024d**, surface_stokes 2019-12-07 (the traced case), one sidecar:
  `hex` equals `hp.label` on the float64 trajectory positions for 100 % of
  301 994 880 finite samples (no non-finite samples; `-1` only where NaN);
  the old raster `hex` differs on 2.55 %; traj 101 obs 871 now 8541 (old
  8804). `trajectory`, `release_hex`, `w_on`, `dist`, `ff`, `disp` are
  identical to the old sidecar. Build 297.5 s against 283.6 s (+5 %), peak
  RSS 11.4 GiB (job books 18 GB/task).
- Consumers 025, 026, 026a, 026b ran on bottom_ub49 2019 ALL (counts branch);
  the hex-union origin ring renders in 025/026a/026b.

