# Visualisations: per-plot rationale

Why each notebook in `020`–`038` shows what it shows, and where
styling overrides earn their deviation from
[../AGENTS.md](../AGENTS.md)'s plotting rules. AGENTS.md states the
**rules** (no `cmap=`, no `figsize=`, no `color=` literals); this doc
states the **rationale** for each surviving rule-break. Anything not
listed here should be dropped.

## Plot types and scopes at a glance

| Notebook | Plot type | Per-regime? | Default scopes |
|----------|-----------|-------------|----------------|
| 020 | Raw trajectory lines | Overlaid | Per HELCOM release subbasin · German waters · Per release quarter |
| 021 | Time-series stats | Overlaid | Global only |
| 022 | Distance vs. time | Overlaid (`hue="regime"`) | Global · Per subbasin · German waters · Per quarter |
| 023 | Density + mean-age maps | Per-run (papermill regime) | Whole Baltic · Per subbasin · German waters · Per quarter |
| 025 | Hex relative-density maps | Per-run (regime + season + radius + member) | Baltic percentage+dilution · German-waters zoom · per origin subbasin |
| 026 | Hex time-horizon relative-density maps | Per-run (regime + season + radius + member) | Cumulative elapsed-time horizons (30/60/90/180 d), `release_years` pooled · median particle age per hex over the window · area holding 90 % of the cloud at every age-bin edge (CSV) |
| 026a | 026 per origin subbasin | Per-run (regime + season + radius + member) | One percentage and one mean-particle-density figure per origin (HELCOM) subbasin · overview grid of every origin's density map on one shared scale per overview horizon (30/180 d) |
| 026b | 026a per origin subbasin and year | Per-run (regime + season + radius + member) | One percentage and one dilution figure per (origin subbasin, release year) |
| 027 | Hex distance-quantile maps | Per-run (regime + radius + season) | One 1xN panel row, one panel per quantile (0.1/0.5/0.9), the season's releases pooled across `release_years` |
| 028 | Subbasin connectivity matrices | Per-run (regime + radius + season + member) | Raw residence over the 180 d window · row-normalised connectivity (share of the origin's particle-time in each target) per cumulative horizon (30/60/90/180 d) · interannual range |
| 029 | Beaching maps | Per-run (regime + radius + member + season) | Fig 2 pair: where beached + beached % by release hex at 180 d · source/sink substrate contrast · cumulative horizons (30/60/90/180 d) · afloat by origin subbasin (table + CSV) · beached-share curve with interannual band · displacement at beaching |
| 030 | Survival heatmaps | Per-run (regime + radius + member + season) | 2 × 4 grid, a column per snapshot bin ending at 30/60/90/180 d: present (% of released) row · surviving fraction row, both on discrete bins, one colorbar per row; drifting-fraction curve with interannual band |
| 031 | Beaching sweep | Per-run (regime + radius + season) | Five statistics across members with interannual bars · where-beached maps across members |
| 032 | None — selects, numbers and downscales other notebooks' PNGs | Selection (primary + comparison regime) | Tables A–G · one curated reading order over 025–031 |
| 033 | Hex shoreline-type map + beaching-vs-substrate panels | Per-run (regime + radius + season + member pair) | Flat fraction per hex (reference map: subbasin codes, key, release sites) · coastline length per hex · beached weight vs. flat fraction for the production and the substrate-inert member |
| 034 | Bed-friction comparison | Two regimes (`bottom` vs `bottom_ub49`) + season + radius | Area / √area holding 90 % of particle-time at 30/60/90/180 d, `release_years` pooled and per year · √area ratio friction / no friction vs. horizon with interannual band · side-by-side map pair at 90 d · beached % table (production 024e member) |
| 035 | Beaching + area time series | Overlaid (one line per regime, each at its 026 weighting tag) + season | Two stacked panels vs. age / horizon, every age-bin edge: beached % (029's CSV per regime) · √area holding 90 % of particle-time with the area on a secondary axis (026's CSVs); pooled line + per-year min–max band; `seasons` layout: the same two quantities as jittered strips at 10–180 d, 2 × 2 panels (rows quantity, columns regime, own y axes), one dot per season × release year, colour = season |
| 036 | Seeding map | Regime-free (one radius) | The 872 release cells by HELCOM subbasin · land-seeded share per cell |
| 037 | Median-age grid | Regimes as rows (or panels) + season | Median particle age per hex, with \| without beaching (`both`) or with beaching only (`weighted`), from 026's GeoJSONs |
| 038 | Connectivity-matrix grid | Per-run (regimes + weighting + season) | regimes (default S \| F) × with \| without beaching, rows age < 30 \| < 180 d, from 028's CSVs |
| 039 | Trajectory overview | Overlaid (one colour per regime) | 3 000 matched release pairs, hourly tracks cut at a sampled beaching time (else full 180 d), `release_years` pooled, from the trajectory zarrs |
| 040 | Chain grid | Fixed regime chains + season + horizon | Mean particle density at T = 180 d, two figures: bottom → bed friction → bed friction with beaching; surface + Stokes drift without → with beaching, from 026's GeoJSONs |
| 041 | Beaching time series and tracks | Cases as columns (three `surface_stokes`, one `bottom_ub49`); one map | Four author-picked drifters (`cases`), five hourly panels over 0–180 d: distance, `w_on`, trap, `τ` (log), `W`, from the 024d sidecars; their tracks tinted by `W` class on shore-class coastline |

## Cross-cutting choices

**Per-regime: overlay vs per-run.** Overlay regimes when the comparison
*is* the point (lines, distance-vs-time). Render per-regime when mixing
would muddle the spatial signal — density and mean-age maps fall here,
because cross-panel reading invites artefacts from regime physics rather
than from the spatial field.

**Release season is the primary temporal axis (025–031).** Every store
consumer takes one `season` parameter and pools the release years of its
`release_years` parameter. The month set is a dict literal in a code cell
(papermill injects only primitives), and the season tag goes in every figure
and export filename.

**Release years 2016–2024.** Every consumer that finds partitions by
filename (025–034) takes `release_years = "2016-2024"`, an inclusive
`"first-last"` range or a single year (`"2019"`), parsed in a code cell and
applied to the filenames before any partition is opened; it prints the range
and the years on disk it left out. Pooled values and per-year bands therefore
cover exactly those years. The partial 2025 (January–May releases only) stays
in the stores and is not read: its missing seasons would pull every
per-year band down, and a full 2025 needs 2026 forcing. The driver and job
scripts pass no year argument, so the notebook default is the study's year
set. 026b keeps a separate `mapped_years_csv` for which years get panels,
since each origin is normalised over all of `release_years`; 035 reads 026's and 029's CSVs, whose per-year rows already end at the
range. 032 lists every year on disk in its coverage table and pools only
`release_years` in tables A–C (D–G read the consumers' exports).

| season | DJF | MAM | JJA | SON | ALL |
|---|---|---|---|---|---|
| months | 12, 1, 2 | 3, 4, 5 | 6, 7, 8 | 9, 10, 11 | 1–12 |

The month comes from `release_doy` through
`pd.to_datetime(f"{year}{doy}", format="%Y%j").dt.month` with the
partition's own year, so it is leap-correct; DJF pairs a year's December
with its own January and February, not the next year's. `020`–`023` still
scope by **quarter**, derived the same way via `.dt.quarter` (the
integer-floor `(doy-1)//90+1` is wrong by ≥1 quarter near boundaries
because Q1–Q4 month lengths differ). Quarter pools across years and year
pools across quarters; crossing them everywhere multiplies panel counts
beyond useful inspection density.

**Interannual spread is the error bar, not a product.** Where a figure
shows one scalar per horizon or per member, the per-release-year min–max of the
same reduction — grouped by the release year parsed from the partition
filename — is drawn as a shaded band (029, 030, 035), a lo–hi bar (031), a
CSV column (028) or per-year CSV rows (026 areas). Drawn as an explicit
range rather than a symmetric
`yerr`, because a pooled value need not lie inside it: `beach_hexes` pools
as a union of hexes and exceeds every single year's count. Maps stay
pooled.

**Weighted or unweighted (025/026 family).** One `member` parameter picks
the store, and the notebook calls the value it reads `weight` from then on:
`""` reads the 024 counts store (`n_obs`, every hourly sample counts 1), a
rate-model tag reads that member's 024f survocc store (`surv`, each sample
weighted by its un-beached fraction `exp(−A)`, see
[survival_occupancy.md](survival_occupancy.md)). Both are cut to the same
age window `[0, max_age_days)` (180 d): the counts store is uncapped (220 d),
so without the cut a weighted and an unweighted map would cover different
ages. A survocc read asserts that every pooled partition's
`df.attrs["max_age_days"]` agrees and covers the consumer's window. Origin
subbasin is the key's `helcom_subbasin` of `release_hex` for counts and the
store's own `origin_subbasin` for survocc — the same assignment, `-1` for
a release hex outside every named polygon. Every figure and export stem
carries the member tag or the literal `unweighted`. Considered a separate
weighted notebook family; rejected, the maps, norms and exports are
identical code over a different value column.

**One window, recorded in the store.** The 024e/024f/024g partitions carry
their build parameters as `df.attrs` (window `max_age_days`, `age_bin_days`,
the rate-model point; [beaching.md](beaching.md) § Store schema). Every
consumer of them reads the attrs per file *before* concatenating — pandas
drops attrs that differ between the frames it concatenates, and
`release_year`/`release_month`/`git_sha` always do — and asserts that every
pooled partition agrees on `max_age_days`, `age_bin_days` (`disp_bin_km` for
024e) and the rate-model keys, that the store's binning equals the
notebook's parameters, and that `max_age_days` covers the largest horizon.
Provenance keys are never compared. A partition with empty attrs (written
before the window was recorded) raises with a rebuild request. Where members
are compared (029's contrast member, 031, 032, 033) the rate model differs by
design and only the window and binning must agree. Considered trusting the
filenames; rejected, a partial rerun at another window would mix silently.

**Units: % of released drifters (029, 030, 031).** The beaching and survival
maps and curves are percentages of the released water-seeded drifters of the
pooled partitions, so a map, its curve and the 029 afloat table share one
denominator and read without knowing the release-set size. In 029 and 031 the
denominator is the pooled `Σweight` of the 024e store (deposits + residual per
release hex = its released drifters). In 030 it is the exact 024f denominator:
with the `target_hex = -1` sentinel rows kept, a snapshot bin's `Σocc` over all
origins is `N · age_bin_days · 24`, so `100 · occ / Σocc` is the mean share of
released drifters present in that hex during the bin
([survival_occupancy.md](survival_occupancy.md)). 029's GeoJSON keeps the
absolute `beached_weight` beside `pct_released`.

**Log-scale floors.** Every continuous log map of a share — 029/031's
beached share — is floored a fixed **four decades below
its peak** (030's discrete bins are fixed outright, see 030): the `exp(−A)` tail of a weighted quantity runs arbitrarily
far down, and how far depends on the rate-model member, so a percentile floor
would give every member its own dynamic range. 025's and 026b's
**dilution** maps, weighted or not, keep the 1st-percentile floor (below;
the mean-particle-density maps have a fixed scale).
Considered the four-decade floor there too; rejected, dilution divides by
water area, so its peak sits in near-land hexes with a sliver of water: on
a survival-weighted surface_stokes JJA test pool (2019–2020) at 180 d the
median hex sits 5.3 decades below the peak (the unweighted maps span ~8), and
a four-decade floor painted more than half the basin the floor colour.

**Relative density, not counts (025/026 family).** `percentage` =
100 · weight(hex) / Σ weight over the selected release set (regime, season,
years, and the age horizon or facet the panel covers) — the share of
particle-time (survival-weighted particle-time for a member). In 025 and
026b, `dilution` (colourbar "dilution (% per km² water)") = that share per
km² of hex water area (`water_area_m2` from the 024a key), so a hex that is
mostly land is not credited with a whole hex of volume. 026, 026a and 034
normalise the same column by the *released* particle-time instead and call
it **mean particle density** (below). Percentage is
linear. Absolute counts are dropped from the headline maps — a count
is only readable against a release-set size the reader does not have.
**Sliver mask.** A hex with less than a tenth of its area in water
(`water_area_m2 < dilution_min_water_fraction · area_m2`, parameter
default 0.1, in 025/026/026a/026b/034) has NaN `dilution` and is left blank on
every dilution and mean-particle-density map; zero-water hexes are the limiting case. It keeps its
percentage, and no other product (percentage maps, median age, the 90 %-area
metric, exports other than the `dilution` column) masks it. Share / area is
unstable as the area goes to zero: a coastal hex with ~1 km² of water and a few
samples drew decades above its neighbours, the top of a log scale held by
geometry rather than by drift. Considered flooring the area at ¼ hex;
rejected (authors, 2026-11-15), a floor invents water the hex does not have
and still paints the hex, whereas blank says "not resolved at this hex size".
Considered a mask at ¼ water; rejected, it blanks 16 % of the
survival-weighted surface particle-time at 180 d (572 coastal hexes), the
0.1 mask about 4 % (bottom 0.8 %). Zero-water hexes hold < 1e-7 of the
particle-time, so they need no remap.
The percentage scale saturates at the 99th percentile with an over-range
colorbar arrow: particle-time is concentrated enough that a few hexes sit two
decades above the bulk, and scaling to the maximum paints every other hex
the same dark colour.

**Mean particle density (026, 026a, 034, 040): released-normalised transfer function.**
The code calls it `dilution` (column, `dilution_*` parameters, CSV columns,
filenames; code comments also say occupancy); figures, docs and paper call it
mean particle density. (030's top row,
"present", is a different quantity: % of released drifters in a 10 d
snapshot bin.)
Mean particle density = Σ weight in the hex over ages `[0, T)` / (`N_released` · `T`) /
water area (km²) — the fraction of the released particle-time per km² of
water. The colourbar calls it **mean particle density (km⁻²)**; its value is
the probability that a released particle, observed at a random moment of its
first `T` days, is adrift (not beached) in that km²; multiplied by a site's released
biomass it gives the mean biomass per km² over `[0, T)` (authors,
2026-10-27; considered "residence time", rejected, it
hides the released denominator). Weight is survival-weighted (`exp(−A)`) for a
024f member and plain for the counts store. `N_released · T` is the
age-bin-0 samples of the pooled releases (sentinel targets included; per
origin in 026a) times `T / age_bin_days`: 024f's exact denominator
([survival_occupancy.md](survival_occupancy.md)), held identically by the
counts store. Beaching loss and domain exits therefore lower the
maps instead of being normalised away, and Σ density · area ≤ 1; the runs
print `remaining / released` per horizon (and per origin). The 90 %-area
metric (026 → 035) and the median age keep their normalisation over the
weight present — they describe the shape and age of the cloud that is there.
One fixed scale for every mean-particle-density figure: `BoundaryNorm` from the
parameters `dilution_floor` = 10⁻⁹ to `dilution_top` = 10⁻³ per km² (whole
decades; 1 per km² would be all released particle-time in one km²), two
classes per decade, `extend="both"`, tick labels on whole decades, one shared
colourbar per figure. Every hex with weight is drawn: below the floor in the
under colour, above the top in the over colour (the lowest and highest class
colours); white means no particles, or a zero-water or sliver hex (above). Considered
masking sub-floor hexes; rejected, the 180 d panel then looked as if material
vanished. The range follows the data: the largest basin-wide density is
~5e-4 per km² (no hex above 10⁻³), while 10⁻⁷
put 17 % (surface, 180 d) to 32 % (bottom) of
the in-extent hexes in the under colour and drew the basin interiors as one
block; at 10⁻⁹ that is 0.15–0.32 % surface, 6.1–11.1 % bottom. Considered 10⁻⁷–10⁻¹
and 10⁻⁷–10⁻³; rejected, empty top classes and a crowded under colour.
The 026a overviews normalise each origin by its own releases (~1/16 of the
basin-wide denominator), so their few hexes at the release site exceed 10⁻³:
≤ 0.6 % of an origin's hexes, but up to 18 % of its weight on
`surface_stokes` and 61–74 % on `bottom` (resting drifters, Gdansk Basin).
Override: `turbo` sampled discretely (one colour per class) instead
of the default colormap — six decades must stay distinguishable and read as
absolute classes. The runs print each panel's share of its weight below the
floor and above the top. Considered a per-figure
`LogNorm`; rejected, the same colour meant different occupancies between
figures.

**Sentinel rows.** `target_hex = -1` (obs of a real drifter that left the
BSH domain) carries no geometry and is dropped from numerator and
denominator; each notebook prints the excluded share. No store holds land
seeds: 024 and 024d both select 010's `land_seed == 0` drifters
([wall_velocity.md](wall_velocity.md)), so the counts and 024f stores are
one population. Origin `-1` releases stay in the basin-wide maps and are
left out of the per-origin panels.

**No depth contour.** The 025/026 family and 034 maps carry no isobath; hexes, subbasin borders
and the model coastline are the only layers. Considered the BSH H0 3 m
contour as a viable-band marker; dropped by the authors.

**Labels in the figure.** Every map and matrix figure names its regime, and
where it varies its weighting, inside the figure as a suptitle in plain
words — `REGIME_LABELS` ("surface + Stokes drift", "bottom", "bottom, bed
friction") plus "with beaching" (a 024f/024g member) or "without
beaching" (unweighted): 026 mean particle density and median age, 026a overviews (before
the horizon text), 029 where-beached and 030 survival maps (regime only:
both always carry the beaching model), 034 map pair (suptitle: horizon,
weighting; panel titles: regime), 028 / 038 / 037 as their titles
and column labels. Run keys and member tags stay in filenames and prints.

**Print-ready figures (025–031, 033–041).** Every saved figure is one full
text-width (180 mm) figure at 300 dpi: `fig.set_size_inches(180/25.4, h)`
+ `savefig(dpi=300)` ⇒ 2125 px wide. Deliberate break from the AGENTS.md
"no figsize/dpi" rule: these panels are the manuscript figures.
`bbox_inches="tight"` is deliberately not used — it would crop the width
away from 180 mm. The page geometry is module constants
(`FIGURE_WIDTH_IN` / `FIGURE_DPI`) in every consumer, not papermill
parameters: the manuscript's text width is not a per-run knob, and the
inline display size in an executed notebook is irrelevant to the PNG.
Nothing mutates `mpl.rcParams`.

**Map extent (025–040).** Every hex map shares one extent, 9–30.7 °E,
53–66 °N (the Baltic with the Belt Sea and Kattegat, North Sea and
Skagerrak cropped), as the four `extent_lon_min/max`, `extent_lat_min/max`
parameters (all 0 ⇒ the 024a key's full bounds): the authors want one zoom
across all maps, so panels compare place for place. The key tiles the whole
BSH domain, so each map notebook prints the share of its mapped weight on
hexes (representative point) outside the extent, per figure or horizon, for
the captions. Exceptions: 025's German-waters zoom, the bottom regimes' 026a
overview panels (each zoomed to the area its particles reach, see "Notebook
026a"), and the per-trajectory 020/023 maps (5–32 °E, not on the manuscript
path).

**Panel layout and colorbar placement.** Grids are `layout="constrained"`,
each map's aspect fixed by its extent. The figure height is never estimated
by hand; each family fits it to what is drawn, so maps fill the 180 mm width
with no blank band between rows or at the sides:

| notebooks | height rule |
|---|---|
| 026, 026a | `fit_height(fig, axes)`: seed height from the map aspect, then up to five passes of *measure and correct*. Per row, the height the map would take at its cell's full width minus the cell height constrained_layout gave it; the sum is added to the figure height, until it is below half a pixel. The decorations are fixed inches (except the colourbar `pad`, a fraction of the grid height), so it converges in two or three passes. No height cap, so a tall grid (026a's 4 × 4 overview) simply gets tall. |
| 029 (pair), 033 | seed height, one draw, then cut to `fig.get_tightbbox()` plus constrained_layout's pad |
| 034 | tall seed, one draw, the vertical slack of the maps' cells cut once (asserts the maps are width-limited) |
| 025, 026b | fixed height capped at one page (230 mm); a taller grid's maps turn height-limited and the spare width becomes side margin |
| 027, 029 (horizon row), 030, 031, 036 | fixed seed arithmetic (page width ÷ columns ÷ extent aspect plus a decoration allowance) |

Maps in a fitted grid are **top-anchored** (`set_aspect(..., anchor="N")`,
026/026a) so any spare cell height falls below the map and the title above it
keeps its place while the height is corrected; the shared colourbar then
passes `panchor=False` (the default re-anchors the maps to the bottom) and
`pad=0.01` (the default 0.05 is a fraction of the grid height, a blank band).
Single maps (029, 033) are bottom-anchored (`set_anchor("S")`) instead:
centred in the cell, the map drifts below constrained_layout's room for the
inset colourbar and clips its label. Per-panel colourbars are inset axes whose
axes-fraction extent equals the map's, so they track the map at any size or
DPI. Placement by family:

- **Shared colourbar (026, 026a, 034, 029 horizon row)** — one horizontal colourbar per figure
  under the whole grid, row or pair, every panel on the figure's one norm. 034's
  uses `aspect=40` (default 20): at full width the default bar is ~9 mm thick.
- **One colourbar per row (030)** — `fig.colorbar(..., ax=axes[i, :],
  location="bottom", aspect=40)` under each row, the row being one quantity
  on one norm; `aspect=40` keeps a full-width bar ~4.5 mm thick. The column
  titles repeat on both rows so a row can be cut out and read alone.
- **025 family** — `ax.inset_axes([0, -0.09, 1, 0.035])`, a horizontal bar
  *under* each map. These grids are up to four columns wide, and a side
  colourbar plus its tick labels would take a quarter of the page width per
  column.
- **027/031/036 land share** — `ax.inset_axes([1.02, 0, 0.035, 1.0])`, a vertical bar *right*
  of the map. These rows are short and the extent is taller than wide, so a bar
  under the map would be far wider than the values need and would eat the row
  height the tall maps want.
- **Full-width maps and half-width pairs (029, 033, 036 single copy)** —
  `ax.inset_axes([0, -0.045, 1, 0.022])` (029's pair: `[0, -0.06, 1, 0.035]`,
  thicker for a half-width map), a horizontal bar under each map at the map's
  width.

**Subbasin borders on every map; codes on 033 only.** Every hex map draws
`output_root/SubbasinBorders/subbasin_borders.geojson`, built once by
[`006_BuildSubbasinBorders`](../notebooks/006_BuildSubbasinBorders.py); see
"Subbasin borders" below. Override, the same two constants in every map
notebook (025–040): `color="0.5"`, `linewidth=basin_border_lw` = 1.1 pt,
`zorder=basin_border_zorder` = 3.5, so a border reads neither as coastline
(black) nor as part of the data, and guides the eye across the field.

| layer | zorder |
|---|---|
| hexes / release cells | 1 |
| 033 release rings | 3 |
| subbasin borders | 3.5 |
| coastline (0.5 pt black) | 3.6 |
| origin ring (025/026a/026b per-origin panels) | 3.7 |
| 033 codes and key | 4 |

Over every data layer: under the hexes or the release rings a border
vanishes in a busy field. Under the coastline: each border ends on it, and a
wider grey stroke on top would nick the black coast at every landfall.
1.1 pt (≈ 0.26 mm at the article's ~0.67× print scale) won a side-by-side of
0.8 / 1.1 / 1.5 pt on 026's surface member map: 0.8 still drowns in the
mid-tone hexes, 1.5 outweighs the coastline. Inset colorbars are their own
axes and unaffected. The subbasin
codes, their code → name key and the release sites are on the 033 reference
map only, so every other map stays readable and the paper's reference figure
stands alone.

**Subbasin borders.** The model coastline is the reference (authors,
2026-11-17): each border is continuous and ends exactly on the BSH coastline
the maps draw. 006 builds them as the edges of the nearest-HELCOM-polygon
partition of model water:

| step | what | why |
|---|---|---|
| 1 | rasterise the 17 level-2 polygons, 200 m EPSG:3035 grid; label components < 25 km² refilled | archipelago slivers would draw enclave loops |
| 2 | each unlabelled pixel takes the nearest polygon's label (`distance_transform_edt`), up to 25 km | carries a border across the strip where HELCOM and model coasts disagree; the cap keeps a Kattegat–Kiel Bay line out of the North Sea |
| 3 | pixel edges between two labels, `linemerge` per pair, Douglas–Peucker 1.5 px | removes the raster staircase |
| 4 | intersect with the model water polygon (fine-first merge), EPSG:4326 | every end on the model coast, nothing over model land |

This drawn partition and 024a's hex assignment (largest overlap + 1-hex
shoreward snap) are different rules; they agree on all but 7 of 5 257 water
hexes (5 straddle a border; Flensburg Fjord 9.38 °E 54.88 °N is KIE in the
key, drawn GRB; the Quark's east end 22.38 °E 63.43 °N is BOB). 006 clips to
the exact wet-cell union, while 025/026b/027/031 draw a coastline unioned at
`grid_size=1e-3`: the ends differ by under a pixel. Inside the polygons the
partition is HELCOM's own; past the HELCOM coast it is
the line equidistant from the two polygons. The notebook asserts no dangling
end (each end on the coast or a junction) and no length on model land; the
same 24 subbasin pairs as HELCOM's shared edges. Polygon outlines are not
drawn: they retrace every island of the coast HELCOM digitised against, and
the Kattegat's open edge to the Skagerrak borders no other subbasin.
Considered: intersecting the HELCOM outlines pairwise (ends on the HELCOM
coast, so borders stop in model water or run over model land, and pairs
without shared vertices leave gaps); snapping the polygons to a common
topology (closes the gaps, not the coast mismatch); extending open ends
along their last direction (ambiguous among islands); 024a hex edges
(hex-stepped at 6 km). Built once rather than per notebook: ~60 lines of
raster + vector work fail AGENTS.md's idiom test for 11 copies.

**Origin ring.** Every panel that maps one origin subbasin (025's
per-origin grid, 026a's per-origin grids and overviews, 026b) outlines that
origin, so the eye finds the source. Each notebook builds the ring from the
024a key (`hex_origin_rings`, a notebook-local copy in 025/026a/026b): the
exterior of the union of the key hexes 024a assigns to the subbasin
(`helcom_subbasin`, the assignment that defines a release's origin) that a
mean particle density map can colour (water fraction ≥
`dilution_min_water_fraction`), grown by `origin_ring_buffer_hex_radii`
(default 0.25) in EPSG:3035, exterior only (no ring round unassigned island hexes). It follows the hex edges the map
draws, so coastal hexes do not poke out of the ring (authors, 2026-12-08).
Considered: the subbasin's model-water outline cut along the 006 borders
(coastal hexes poke out of it, and the drawn partition differs from the
key's assignment on 7 hexes); all assigned hexes (the land and sliver hexes
stay white, so the ring floats a hex off the coloured edge); buffer 0 (the
ring covers the edge hexes' rim); 0.5 (a white gap, the ring reads detached).

Override, constants `origin_ring_lw` = 0.6 pt and `origin_ring_zorder` =
3.7 beside `basin_border_lw` in each consumer: `color="magenta"` over the
hexes, the grey borders and the coastline. Magenta because turbo has no magenta or purple (and
viridis, 025/026b's percentage view, only a dark blue-violet at its low end),
so the ring separates from every density class, the grey borders and the
black coast; 0.6 pt keeps the coast readable underneath. Considered: a black
2.5× stroke (plain or white-haloed) along the origin's 006 borders only —
open on the coast side and dark against dark hexes; the closed magenta ring
was the authors' pick (2026-12-08).
Outputs on disk: only the six 026a `ALL` configurations behind the paper's
overview figures carry the ring (2026-12-08); the other 025, 026a and 026b
figures predate it until their next run.

Facet grids split across figures past ~12 panels rather than shrinking the
maps; 027/029/030/031/033 set `hex_seam_lw = 1.1 * 72 / FIGURE_DPI`, and 031's
sweep panels put member tags on the y axis so the long tags read
horizontally.

**Histogram dim layout: keep `obs` as a dim** in 023's `xhist` outputs.
Every scoped plot is then a `.sel`/`.sum`/`.groupby` on the lazy array,
computed once in a shared dask pass. Mean-age reuses the same lazy object
via an obs-weighted variant.

**Coastline overlay** in the hex-map notebooks is the model's own: the
outline of the BSH HBMnoku wet cells (`data/bsh_hbmnoku_static/coastline.geojson`,
the polygons 024a takes the hex water area from), merged fine-first as in
024a (fine polygons plus the coarse ones outside the fine bbox) and drawn
minus a 0.001° strip along the fine bbox, where the two grids meet in open
water (026/026a/034; 029/033/036 drop one fine cell either side of it), or
unioned on a 1e-3° precision grid
(025/026b/027/030/031). Each closes the hairline seam these notebooks'
own fine bbox leaves: it is built from the 1e-4°-rounded H0 centres and sits
up to 1e-5° off the fine polygons' fitted outer edge (024a uses the fitted
edge, because it intersects in EPSG:3035); black at `linewidth=0.5`. The model coastline rather than Natural
Earth because the maps show where the model's water is — hexes and coast
then register on one grid (authors, 2026-10-27). The cartopy notebooks
(020/022/023) use `add_feature(cfeature.COASTLINE)` per the AGENTS.md
default.

## Notebook 025 — Hex relative-density maps (special case)

Plots on a plain (non-cartopy) lon/lat axis: hex polygons, the model
coastline and HELCOM subbasin overlay are all already in
EPSG:4326; cartopy reprojection would introduce sub-pixel mismatches that
double-paint hex edges. Three products over one (regime, season) with the
`release_years` pooled: Baltic percentage + dilution, the same clipped
to the German Bight viewport (normalisation stays basin-wide, so the
percentages still read as shares of the whole basin's particle-time), and
a per-origin-subbasin percentage grid where each panel is normalised over
its own releases (colour not comparable between panels). Surviving styling
overrides: hex `edgecolor="face"` / `linewidth=0.4` (the default black
hairline stroke dominates at Baltic zoom, and matching edge to fill makes
the grid read as a continuous field) and black coastline `linewidth=0.5`. The `cmap` parameter is gone — the default colormap
carries the linear percentage and log dilution scales.

## Notebook 026 — Time-horizon relative-density maps (special case)

025's hex rendering re-keyed by the counts store's `age_bin` axis, on the
shared extent. A horizon `T` is
**cumulative**: every `age_bin` whose window starts before `T`, i.e.
elapsed time in `[0, T)`, so panels nest and `T` reads as "by 100 days".
Each horizon is normalised to its own 100 %, so the panels show how the
cloud's shape fills in; the concentration trend is read off the colorbars
and the closing quantile-function plot (each hex's share, log y).
Percentage and mean particle density go to separate figures so each map stays readable
at 180 mm. Horizons must be whole multiples of the store's `age_bin_days`
and ≤ `max_age_days` — a tighter snapshot means rebuilding 024, not a
different plot.

**Area holding a share of the cloud.** Per horizon `T` in
`area_horizons_days_csv` — default `""`, every age-bin edge up to
`max_age_days` (10, 20, …, 180 d), so 035 can draw it as a time series;
the maps keep `time_horizons_days_csv` — and share
`q` (`area_quantiles_csv`, default 0.9 only): hexes ranked by density
`weight / water_area_m2` descending, weight accumulated until it reaches
`q`, and their water area summed — the smallest water area holding a share
`q` of the cumulative weight. The hex that crosses `q` counts only the
fraction of its area needed (a 6 km hex is 93.5 km² of water, so whole
hexes would quantise small-T areas); hexes with weight but no water area
rank first at zero area. Sliver hexes are **not** masked here: they rank by
their true density and enter at their own (small) water area. The metric is
a sum of water area, so a sliver costs exactly the water it has; masking would
either drop its particle-time from the share or charge it for land. The
sliver mask fixes a display artefact (one tiny denominator on a log colour
scale), not a bias in a sum, and 034 ranks the same way. `length_km = sqrt(area_km2)` is the side of the
equal-area square, a length scale rather than a distance travelled.
`pooled` ranks the summed weights of every year in `release_years`; each year is the
same reduction on its own releases, so the per-year rows give the
interannual range (a pooled value need not lie inside it). A year whose
partitions hold no release in the season (the partial last release year
has no JJA or SON) is dropped and reported. The ranking is over cumulative
particle-time, so the area measures concentration, not spread: where
drifters accumulate in few hexes (coastal trapping), later horizons add
weight there and the area can shrink as `T` grows. Only `q = 0.9` is
reported: under advection-only physics the 0.5 area is dominated by particles
stalling in a few coastal hexes and is hard to interpret. Each scope's
per-`(target_hex, age_bin)` weights are accumulated over `age_bin` once, so a
dense horizon set costs one ranking per horizon, not one regrouping. No
figure here: the CSV feeds 035 (the time series) and 032 (table F, which
filters the CSV to its own `area_quantile`).

**Median particle age.** One map per run over the whole window: per hex,
the age at which its weight, accumulated over `age_bin` for ages in
`[0, max_age_days)`, reaches half its total, interpolated linearly inside
the crossing 10-d bin (ages uniform within a bin). Same per-`(age_bin,
target_hex)` reduction as the horizon maps, so a member run is
survival-weighted and an unweighted run is plain residence. Considered the
weight-weighted mean of the bin centres; rejected, a skewed per-hex age
distribution pulls it away from what most of the particle-time looks like,
and the median reads as "half the particle-time here is younger". Fixed
classes, identical for every regime and season (and for every "days"
colourbar of the pipeline): `BoundaryNorm` at 0, 5, 10, 15, 20, 30, 40, 60,
80, 100, 140, 180 d, the default colormap resampled into
11 colours, no over class: the median of ages < max_age_days cannot exceed it.
Finer below 100 d, where the class edges are closest; colourbar label `days` (the title names the quantity), ticks at
the bounds. **Mask:** a hex is drawn only if its share of the
window's weight (`percentage`) is at or above the 5th percentile of the
per-hex shares, zero-water hexes excluded (slivers kept: the sliver mask is
for dilution and mean-particle-density maps only). At
production (ALL, 2016–2024; surface_stokes at the production member) that
keeps 10,048 of 10,581 surface and 5,212 of 5,487 bottom hexes, 100.000 % of
the weight to three decimals. Considered a 1st-percentile floor on share per
water area (025's dilution floor); rejected, share / water area lets near-empty hexes with a sliver
of water through (Elbe and Ems estuary hexes holding 1–213 of 9.2e10
weight drew as bright isolated dots). The 1st percentile of share still
keeps two of those three; the 5th drops all of them. Considered an absolute
sample-count cut; rejected, a survival weight has no sample count. The run
prints the weight-weighted and unweighted median of the hex median ages,
their range and the basin-wide median age. Unweighted, the basin-wide
median is the window midpoint (90 d at 180 d) up to the share that leaves
the domain — a check on the reduction, not a result. Figure
`MedianAge_<regime>_<season>_r<radius>m_<member|unweighted>.png`, export
`026_medianage_<regime>_<season>_<member|unweighted>.geojson` (mapped hexes
only, the window's `weight, percentage, dilution` plus `median_age_days`).

## Notebook 026a — per origin subbasin (special case)

026 emitted once per origin (HELCOM) subbasin, filtered on the **release**
side via the key's `helcom_subbasin`, while target hexes still range over
the whole domain — it answers "where do propagules *from this subbasin*
go?". `_outside` (-1) releases are reported, not mapped.
Each origin is normalised over its own releases (cross-origin totals differ
by orders of magnitude, so a basin-wide normalisation would wash out the
smaller sources): a density colour is the same mean particle
density (km⁻²) of *that origin's* released particles in every panel, on the shared scale; the
percentage figures are linear to the 99th percentile pooled over a figure's
panels.

**Overview.** Per horizon in `overview_horizons_days_csv` (default
`"30,180"`), one figure with every mapped origin's log-density map in a
4-column grid (4 × 4 for the 16 seeding origins) filling the 180 mm width
(026's `fit_height`, no height cap), panel title = origin
name, panels in a hard-coded geographic order (Kattegat → The Quark),
figure
`OriginSubbasinOverview_<regime>_<season>_r<radius>m_<member|unweighted>_T<h>d_dilution.png`.
Each panel is still normalised over its own origin and drawn on the shared
density scale, hexes below the floor in the colorbar's under colour. Panels use the
shared extent unless `overview_zoom_margin_km` > 0 (Overview zoom below); the
run prints each origin's share of drawn weight outside the shared extent, and
the maximum. One figure-wide horizontal colorbar
(`panchor=False`, `pad=0.01`). The per-origin
`OriginSubbasinTimeHorizonMaps_*` figures (percentage and mean particle density, one
figure each, a 2 × 2 horizon grid titled `origin: <name>`) use the same
layout. Overrides: panel titles at
`fontsize="medium"` (the longest HELCOM names overrun a 45 mm panel at the
default `large`); colorbar `pad=0.01` (the default 0.05 is a fraction of
the whole grid's height, a blank band above the bar). The run also
prints each origin's share on zero-water and sliver hexes (NaN density, not drawn),
apart from the below-floor share.

**Overview zoom** (`overview_zoom_margin_km`, default 0: every panel on the
shared extent). Bottom particles stay near their origin, so on the shared
extent a bottom panel is mostly blank; the bottom overviews (stage O of
`scripts/submit_land_seed_rerun.sh`, 6th argument of the 026a job script)
pass 25, the surface ones 0. Per panel, `zoom_extent`:

| step | rule |
|---|---|
| box | bounding box of the hexes with density ≥ `dilution_floor` and the origin ring, in the plot frame (lon scaled by cos of the panel's mid-latitude) |
| margin | `overview_zoom_margin_km` on every side |
| aspect | padded symmetrically to the shared extent's aspect, so the 4 × 4 grid stays regular and matches the surface overview's panel shape |
| shift | moved inside the shared extent; a box too large for it is the shared extent (printed) |

The run prints each panel's extent. The printed weight outside the map is measured against the shared extent; a zoomed panel can only crop below-floor hexes, so its crop is at most the printed below-floor share. Each panel then has its own scale, so
`scale_bar` adds an `AnchoredSizeBar`, 100 km (50 km on panels under 400 km
wide; its length true at the bar's latitude), once the layout is final, on the clearest spot: of the four corners then the four edge midpoints, the first whose drawn bar + label box (padded 2 pt) covers the least hex area plus coast, border and origin-ring strokes (2 pt wide), the label above the bar on the top edge; a panel with no clear spot is printed. Overrides: `frameon=False` (the default
white box hides hexes), label `size="small"` (a 45 mm panel).
Considered whole touched subbasins (the union of every key subbasin holding a
hex ≥ the floor); rejected, stray hexes (1–3 hexes, < 0.01 % of particle-time)
pull in big subbasins and panels reach 85 % of the Baltic. Considered a Baltic
locator inset instead of the scale bar; rejected, at 45 mm it competes with
the ring and the data.

## Notebook 026b — per origin subbasin and year (special case)

026a split by release year (parsed from each counts-partition filename),
exposing the interannual variability 026a hides by pooling. Every panel of
an origin divides by that origin's all-year particle-time at the same
horizon, and one norm spans the origin's years and horizons, so a faint
year is a genuinely weaker year and the release years sum to 100 % at a given
horizon. Unweighted, each year carries an equal share (release counts are
equal by construction, so the interannual signal is spatial); weighted, a
year's share also carries its survival. GeoJSON exported at
the longest horizon only, where the release year rather than the horizon
is the product's axis.

## Exports (025 / 026 / 026a / 026b)

GeoJSON (EPSG:4326, hex geometry) under `output_root/Exports/<nb>/`, named
`<nb>_<regime>_<season>_<member|unweighted>[_T<horizon>d][_<origin>][_<year>].geojson`,
columns `hex_id, weight, percentage, dilution` (025/026b: share per km²
of water; 026/026a: mean particle density, km⁻²) plus `origin_subbasin` /
`release_year` where faceted. GeoJSON over GeoTIFF because the hex
tessellation is vector. 026's median-age export
`026_medianage_<regime>_<season>_<member|unweighted>.geojson` adds
`median_age_days` (window-wide, no horizon facet). 026 also writes
`026_areas_<regime>_<season>_<member|unweighted>.csv` with columns
`horizon_days, q, scope, area_km2, length_km`, `scope` = `pooled` or a
release year. Figures follow the same rule —
`<Name>_<regime>_<season>_r<radius>m_<member|unweighted>[_<facet>…].png`:
the member tag follows the run identity and precedes the per-figure facets
(column, origin, year, part).

## Notebook 027 — Hex distance-quantile maps (special case)

A **distance-store consumer**: reads the per-source-hex distance histogram
built by 024b (`(release_hex, release_doy, distance_bin)→n_traj`) plus the
024a key for geometry. Pools the run's season across years by summing
histograms, then derives each quantile from the pooled cumulative count —
one panel per quantile level in a 1xN row. Like 025 it draws hex polygons
+ the model coastline on a plain EPSG:4326 axis, with the same hex
`edgecolor="face"` / black coastline `linewidth=0.5` registration
overrides.

It does **not** inherit 025's density colour scaling: distance is a linear
physical quantity, so each quantile map uses the default colormap with a
matplotlib auto-ranged norm and a colorbar labelled in km. The one
explicit label override is `legend=True` +
`legend_kwds={"label": "final displacement (km)"}`: geopandas derives no
unit-aware axis label from a column (unlike xarray reading
`long_name`/`units`), so the bare column name `distance_km` would reach
the reader without units. Source hexes below `min_traj_per_hex` are
dropped — a quantile from a handful of particles is noise. The quantile
GeoJSON is exported as `Exports/027/027_<regime>_<season>.geojson`.

## Notebook 028 — Subbasin connectivity matrices (special case)

A connectivity-store consumer reading **either** store, selected by the
`member` parameter: `""` reads the 024c partitions
(`(origin_subbasin, target_subbasin, release_doy, age_bin) → n_obs`) and
plots `n_obs`; a rate-model tag reads the 024g survconn partitions and
plots the survival-weighted `w_obs`. It pools the release years, restricts
to one release `season`, drops `-1` (unnamed/outside) rows and reports the
dropped fraction. With the shoreward subbasin rule
([hexbinning_and_connectivity.md](hexbinning_and_connectivity.md)) that
fraction is the genuinely un-Baltic part of the domain (releases outside
the named subbasins, residence there, domain exits). 024c and 024g hold the
same population (real drifters), so the two dropped fractions differ only
by the survival weighting. No hex geometry, no cartopy — every panel is `imshow` on
a plain subbasin × subbasin grid. Both axes run west → east (KAT SOU GRB KIE
MEC ARK BOR GDA EGB WGB GRI NBP GFI ALA BOS QUA BOB, 026a's overview order)
with three-letter codes as tick labels set at plot time; 029's
reference map (033) is the key. A subbasin missing from the code list
raises.

Three views, each its own figure: the raw residence matrix (log, pooled
over the window, ages `< max_age_days`, stem `_T<max_age_days>d`), the
row-normalised connectivity `x / x.sum(axis=1)` (the share of the origin's
particle-time spent in each target) per cumulative age horizon (half-open,
ages `< T` days, default 30/60/90/180 d), and the interannual mean of that
fraction over the release years (min/max go to CSV). Both stores are cut to
the same window: the 024c store is uncapped (220 d), 024g records its own
window in the attrs, so without the cut the weighted and the unweighted raw
matrix would cover different ages.
Row-normalising is the point of view 2: raw rows differ by orders of
magnitude with release count, so only the normalised rows compare origins.
In a survival-weighted run views 2 and 3 gain a last target column
`beached` (particle-time removed by beaching, from the 024e store), drawn
after one blank NaN column so it reads apart from the subbasins without a
styled separator line, labelled `beached (%)` on a top axis (under the
matrix its length would push the axis label down a band) and with the share
printed as a whole percentage in each cell, since the beached shares crowd
the top one or two classes; derivation in
[hexbinning_and_connectivity.md](hexbinning_and_connectivity.md#connectivity-views-028).

Overrides: 180 mm × 300 dpi as above, the height derived from square cells
filling the page width minus fixed label margins (`matrix_figure`), the
colorbar under the matrix at its width; one figure per horizon, not a
panel grid (17 codes per axis need cells of several mm); run context and
horizon as one two-line `fig.suptitle` (an axes title collides with it once
the fixed-aspect matrix fills the page). The run context is plain language
("surface + Stokes drift, all seasons, survival-weighted"); run keys and
member tags stay in filenames and prints, and the notebook's
`REGIME_LABELS` / `SEASON_LABELS` dicts do the mapping at plot time. **Discrete log scale, `cmc.batlow`.** The row-normalised views (share and
interannual mean) share one fixed `BoundaryNorm` across horizons, regimes and
members: `SHARE_BOUNDS`, 15 classes at 1–2–5 per decade over 10⁻⁵–1 with
`extend="min"` for shares under the floor (a fraction is bounded by 1, and
five decades below it the shares stop mattering; the thinnest cells reach
~1e-8 unweighted, ~1e-17 survival-weighted). Considered 10⁻⁴; rejected, it
put 10–31 % of the non-zero cells (ALL, 30/180 d) in the under colour, next
to the lowest class in hue (10⁻⁵: 2–20 %). Considered 10⁻⁶; rejected, 18
classes make adjacent batlow classes too close in hue to read off the
colorbar.

Every edge is labelled (decades as powers of ten, the 2 and 5 edges by
mantissa). The raw view has no fixed range: one class per half decade (edges
`10**(k/2)`) from the smallest non-zero cell to the peak, floored
`RAW_FLOOR_DECADES = 10` below the peak with `extend="min"` when that cuts
cells (the survival-weighted `exp(−A)` tail reaches 1e-25 and would take ~70
classes; 1–2–5 classes would take ~30 colours over ten decades), decade
labels thinned to at most eight. Override: `cmap=cmc.batlow` (conda-forge
`cmcrameri`) on every matrix, because connectivity must not share colours
with the density maps' turbo, and a multi-hue map with monotonic lightness
gives more structure between neighbouring classes than viridis. Discrete
rather than a continuous `LogNorm`: a cell's class reads off the colorbar,
where a continuous gradient blurs neighbouring decades. Zeros are
masked to NaN so empty cells render blank. Cell annotation
with mean and min–max range is gated at `ANNOTATE_MAX_N = 12`; the axis is
17 wide, so it is normally off and the range is read from
`Exports/028/connectivity_<regime>_<season>_<member>_T<h>d_share_by_year.csv`.
Colorbar label "share of particle-time" ("… (mean over years)" in view 3);
figures `SubbasinConnectivity_{raw,share,interannual}_…`.

## Notebook 029 — Beaching maps (special case)

A **beaching-store consumer**: reads the store built by 024e
(`(release_hex, release_doy, beach_hex, beach_age_bin, disp_bin, …) →
weight`) plus the 024a key. The `member` parameter is the opaque
rate-model tag in the store filename
(`HexAgg_beaching_r<radius>m_<regime>_<year>_mMM_<member>.parquet`); it
selects the partitions, tags every figure filename, and is never parsed.
`season` selects which monthly partitions are pooled. Two files come from the
data twin rather than the store: the release-site geojson behind the substrate contrast
and the shoreline-class table behind the substrate readout, both below. Views
on one plain EPSG:4326 axis, reusing 025's hex registration but computing
`hex_seam_lw` from the figure DPI rather than pinning a point value: the
seam is a fixed-pixel anti-aliasing artefact, not a fraction of hex width,
so pinning the stroke to ~1 px keeps the seam closed while letting the
resulting hex dilation shrink as resolution rises.

- **Where beached, and by origin** (`WhereBeached_*.png`, the paper's Fig 2)
  — one full-width figure, two half-width maps side by side, each with its own
  colourbar under it at its width, no subbasin codes and no release markers
  (those are on 033). Left, **where beached**: beached weight per beaching
  hex as % of the released drifters, summed over the store's `disp_bin` (and
  `shore_type` where the reducer emits it) axes, on a `LogNorm` floored four
  decades below the peak (weighted deposition's sparse tail carries
  fractional weight); the colorbar carries `extend="min"` because the floor
  clips hexes (production `ALL`: 110 of 1 221, < 0.01 % of the beached
  weight). `hex_map` sets `extend` from the data against the norm on every
  panel, so the horizon row's shared norm gets the arrow too. Right, **by
  release hex**: per release hex the % of its own drifters beached at ages
  below `origin_horizon_days` (default 180) — Σ `weight` with `beach_hex ≥ 0`
  and `beach_age_bin < origin_horizon_days // age_bin_days` over Σ `weight`,
  pooled like the left map — on a pinned linear 0–100 scale in the default
  colormap (a share of the hex's own releases fills the range on any run), so
  sink and source read off one figure.
  `shore_type` is deliberately **not shown at all** — neither faceted nor
  broken out in the summary. It is a threshold label on the
  HELCOM BRISK + CLMS flat fraction `ff` at the beaching hour (`flat` if
  `ff >= 50%` else `wall`), a coarser cut than the rate, which scales
  continuously with `ff` through `trap_wall + (trap_flat − trap_wall)·ff/100`
  — at the production member (`trap_flat = 1`, `trap_wall = 0`) the substrate
  signal is already inside the plotted weight, so a flat/wall split of it
  would re-report the rate model as if it were a result. See
  [beaching.md](beaching.md).
- **Source and sink substrate** — printed, not plotted: the shoreline flat
  fraction `ff` at the release sites against the flat fraction where the
  weight lands, aggregated per hex the way 033 does it (nest seam dropped,
  unattributed coast counted 0.5) and reported for `member` and for a
  substrate-inert `contrast_member`, plus a release-cells-against-beached-
  weight table per HELCOM subbasin. What it shows: *Fucus* sits on coast that
  is **wall-like relative to the domain** (`fucus_area_m2`-weighted mean `ff`
  0.430 against a domain mean of 0.534; 57 % of release cells on hexes with
  `ff < 0.5`), while under the production member the deposit sits on flat
  coast (`ff` 0.784, 77.0 % of weight on flat hexes) — and the substrate-inert
  member deposits at `ff` 0.388, i.e. **the flat bias is the rate model's trap
  term, not the drift**, which is exactly why both members are printed. The
  subbasin table shows where the two diverge: Western Gotland Basin, Bothnian
  Sea and Åland Sea hold 33.3 % of the release cells and receive 5.6 % of the
  production beached weight (29.5 % inert), while under production Great
  Belt and Gulf of Finland receive more than they release (10.7 → 16.7 %,
  10.6 → 19.5 %). Numbers from the `ALL` run, release years 2016–2024, 180 d
  window. Reading the per-hex correlation behind this is 033's job; 029 states the two means so the overlaid map has numbers
  attached.
- **Age-horizon where-beached maps** — the same log-density map at
  cumulative age cut-offs (`beach_age_bin < T // age_bin_days`, default
  30/60/90/180 d), on the where-beached map's `LogNorm` (the full-window
  deposit is the largest any cumulative panel reaches) with one colorbar
  under the row, so the fill-in over time reads on the same scale as the
  single map; this mirrors 026's horizon logic on the beaching axis. Exported
  per horizon as `Exports/029/029_<regime>_<season>_<member>_T<h>d.geojson`
  with `beached_weight` (expected particles) and `pct_released`.
- **Afloat by origin subbasin** — printed and exported, not plotted: per
  HELCOM origin subbasin (the key's `helcom_subbasin` of `release_hex`),
  `afloat(T) = Σweight − Σweight[beach_hex ≥ 0 & beach_age_bin < T/age_bin_days]`
  as % of the origin's `Σweight` (its released drifters), at the same
  horizons; pooled from the summed weights plus the per-release-year min–max.
  Origin `-1` (release hex outside every named polygon) is its own row, and
  `all` is the basin-wide value. "Afloat" is everything not beached: it
  includes drifters that left the BSH domain, and no lifetime or sinking is
  applied — the CSV
  (`Exports/029/afloat_by_origin_<regime>_<season>_<member>.csv`, columns
  `origin_subbasin, origin_name, horizon_days, released_weight, afloat_pct,
  afloat_pct_min, afloat_pct_max, n_years`) says so in its `#` header.
- **Beached-share curve** — cumulative beached % of released against age,
  with the per-release-year min–max as a shaded band
  (`BeachedFractionCurve_*.png`). Also written to
  `Exports/029/beached_curve_<regime>_<season>_<member>.csv` after `#`
  provenance lines, columns `age_days` (age-bin right edge T, beaching at
  ages < T), `beached_pct` (pooled over release years), `beached_pct_year_min`,
  `beached_pct_year_max`, `n_years`; 035 draws it as its top panel. The
  per-year curves behind the band go long-form to
  `Exports/029/beached_curve_by_year_<regime>_<season>_<member>.csv` (`#`
  provenance lines, columns `age_days, release_year, beached_pct`, one row per
  age and release year) — the same shape as 026's per-year area rows, so a
  season × year strip plot (035) reads it without a reshape. A separate file keeps the
  pooled CSV that 032/035 read unchanged.
- **Displacement at beaching** — beached share (% of released) over the store's
  `disp_bin` axis (crow-flies displacement from release at the deposit
  step), pooled over sources, with the weight-weighted median printed.
  Drawn with `drawstyle="steps-mid"`: the axis is a binned quantity, so a
  step reads as the histogram it is, where a categorical bar plot would
  label hundreds of bins. Short-displacement beaching events stay in — under a
  threshold rate model a strong-wave beaching of freshly released
  material near home is signal, so `disp_bin` is a diagnostic axis and
  never a mask.

## Notebook 030 — Survival heatmaps (special case)

A **survival-occupancy consumer**: reads the store built by 024f
(`(release_doy, age_bin, origin_subbasin, target_hex) → occ, surv`) plus the
024a key, selected by the same opaque `member` tag and the same `season`
pooling as 029. A horizon `T` (default 30/60/90/180 d) names the snapshot bin
that **ends** at `T` — ages in `[T − age_bin_days, T)`, index
`T/age_bin_days − 1` — so `T` reads as "at `T` days old", and the panel
titles carry the bin's age span. A snapshot, not 026's cumulative `[0, T)`:
being afloat at `T` is an instantaneous state, and a survival map
accumulated over `[0, T)` would be a weighted residence map, which 026
already draws. One 2 × 4 grid, a column per horizon (titled with the bin's age span, repeated on both rows so the lower row can be cut out and read alone):
row 1 **present** in % of the released drifters (`100 · occ / Σocc`, see
Units above), row 2 the **surviving fraction** `surv / occ`, one colorbar
under each row (the row is one quantity on one norm); their product is the survival-weighted share
afloat, which is therefore not drawn separately. Every panel sums over
`origin_subbasin`; the `target_hex = -1` sentinel drops at the key join.

**Discrete colour bins, fixed.** Present uses `BoundaryNorm` on log-spaced
1–3 bounds, 1e-4 … 3 % (`OCC_BOUNDS`), `extend="both"`; the fraction uses
tenths of [0, 1] (`FRACTION_BOUNDS`). A continuous four-decade `LogNorm` left
31–63 % of hexes per panel below its floor as uniform slabs and gave no
readable value per colour; discrete steps make every colour a value range,
and fixed bounds (not scaled to the peak) put every member and season on the
same legend. Ticks are formatted `%g`.

**Colormap override (present only): `magma_r`.** Sequential (positive
shares have no centre, so diverging is meaningless) with a lightness range
from pale yellow to near-black. Light-for-sparse lets the large sub-1e-3 %
periphery recede on the white page and the dense coastal hexes carry the ink;
magma's hue turns from orange through red to purple across the 1e-3–3e-2 %
bins that hold the open-sea bulk, which a single-hue ramp (tried `YlOrRd`)
renders as near-identical oranges. The fraction row keeps the default
colormap, which also keeps the two quantities apart by colour.

A drifting-fraction curve `Σsurv / Σocc` against age, with the
per-release-year min–max band, closes the notebook. It **keeps** the
sentinel: the curve is then the mean surviving fraction of every released
drifter, including those that left the BSH domain (they keep the survival
they had on leaving), which is the same population 029's afloat table
counts. Dropping the sentinel would condition on the drifters still in the
domain, a population that shrinks with age. The per-bin table prints `N` and
the share of samples at `target_hex = -1`.

## Notebook 031 — Beaching parameter sweep (special case)

Compares the **members** of the 024e store — one rate-model setting each,
named by the reducer's opaque tag (`members_csv`; the production driver passes
every member on disk), drawn in the given
order with a display label per tag (`labels_csv`, default = the tags) and
an optional `baseline_member`, for one `season`. Each member is a full
`(year, month)` set, and every member must share one window
(`max_age_days`, `age_bin_days`, `disp_bin_km`, asserted from the attrs) —
a member reduced over a longer window has had longer to beach. Beached
share and maps are in % of released, the maps on a shared `LogNorm` floored
four decades below the peak. It reports a **range** rather than a number, because
in the Baltic the beaching scheme can dominate the result. A statistics
grid plus a map row. Each partition is reduced as it is read — its total
weight (the denominator) and its beached weight per `(beach_hex,
beach_age_bin, disp_bin)` with the release year — so memory holds the
reduced frames, not the ~10⁸ raw rows per member a year-pooled season has
(measured peak 6.2 GiB for 14 members at season ALL, 2016–2024; the raw
rows would be ~112 GB):

- **Five statistics across members** — beached % by `max_age_days`, Gini
  concentration of the beached weight, number of beaching hexes,
  weight-weighted median beaching age, weight-weighted median displacement — one panel each, members on the **y axis** in the given order
  so the long tags read horizontally off one shared column, each pooled
  marker carrying its interannual lo–hi bar. Members differ in several
  parameters at once, so a numeric axis would invite reading a slope where
  there is only a list. Separate panels rather than twin-y axes: the
  quantities share no units and a crossing point would mean nothing.
- **Where-beached maps across members**, one column per member titled by
  its label, on a **shared `LogNorm`** so the difference read off the row
  is pattern, not scale — the same reasoning as 026's horizon row.

The Gini and displacement panels are the load-bearing ones: beached
totals can coincide between members whose beaching patterns differ, so
concentration and how far the beached material got are what distinguish a
wave-selective member from a residence-driven one.

## Notebook 032 — Headline report (special case)

[`032_HeadlineReport`](../notebooks/032_HeadlineReport.py) is the only stage
here that draws nothing. It regenerates `output_root/Headline/` — a
`HEADLINE.md` carrying the study's seven headline tables plus a numbered,
downscaled copy of the figures those tables are read against. Submitted by
[`scripts/headline_report_job.sh`](../scripts/headline_report_job.sh), the
last stage of the downstream chain, so the report regenerates whenever new
release years land.

Every number is **recomputed**, never transcribed:

| table | what | read from |
|---|---|---|
| A | beached % within the window per release season and year, production member, per regime | `HexAgg_beaching_*` |
| B | the same pooled value across every rate-model member on disk | `HexAgg_beaching_*` |
| C | `Σw_obs/Σn_obs` per season and cumulative horizon (`connectivity_horizons_csv`, 30/60/90/180 d), plus the top-target comparison at `top_horizon_days` (60 d) | `HexAgg_survconn_*`, `Exports/028/*.csv` |
| D | median over source hexes of each displacement quantile | `Exports/027/*.geojson` |
| E | concentration and viable-band share at `horizon_days` (180 d) | `Exports/026/026_<regime>_<season>_<weighting>_T<h>d.geojson` + the 024a key |
| F | water area (and its √) holding `area_quantile` (0.9) of the cumulative particle-time at the `area_horizons_csv` (30/60/90/180 d) map horizons, pooled [per-year min–max; the pooled value can lie outside it]; CSV rows at other `q` or horizons are filtered out | `Exports/026/026_areas_<regime>_<season>_<weighting>.csv` |
| G | afloat % per origin subbasin per horizon, pooled [per-year min–max], plus the basin-wide row per season | `Exports/029/afloat_by_origin_<regime>_<season>_<member>.csv` |

`<weighting>` is the regime's 025/026 tag: the production member where the
regime has a 024f store (every regime once its 024d sidecars are built),
`unweighted` otherwise — discovered from the partitions on disk. A regime
without 024e (024g) partitions at the production member is a gap in tables
A–B (C), printed, not an error. Table F reads its CSV generically — `scope` splits pooled from
per-year rows, every float column but `q` is a value, every other column
but `q` a row key — so a key column the export gains later becomes rows
without an edit; a requested horizon the CSV lacks is a gap. The window every number refers to comes from the 024e/024g attrs
(asserted equal across members and between the two stores), not from a
parameter.

Tables A–C go to the parquet partitions rather than to `Exports/`, because
the quantities they need are not exported: a pooled multi-year beached
fraction is a ratio of summed weights (not a mean of yearly ratios), and
`Σw/Σn` needs both weights on the same rows, which only the 024g store
carries — 028 writes one value column per CSV. D and E read `Exports/`
instead, so the table and the figure beside it are the same reduction; 027's
`min_traj_per_hex` cut and 026's cumulative horizon would otherwise be
reimplemented and drift.

**Everything that grows is discovered.** Release years, regimes and
rate-model member tags are parsed out of the partition filenames, so a store
growing from few release years to many, or from one member to a full trap
sweep, changes the report's content and never this notebook. A coverage
table states the years each store holds per regime — the regimes are not in
step (`surface` stops at the aggregates; beaching and survival exist only
where a 024d sidecar was built), and a headline that pools silently over an
uneven year set is worse than no headline.

**Figure selection is a rule, not a list.** Each entry names the producing
notebook and a filename *stem* built from the run's own parameters
(`{regime}`, `{other_regime}`, `{season}`, `{pooled}`, `{radius}`,
`{member}`, `{tag}`/`{other_tag}` — the regime's 025/026 weighting —
`{horizon}` = `top_horizon_days`); resolution takes the exact `<stem>.png`
only. Considered also accepting the first `<stem>_*.png`; rejected, a member
tag can extend another (`step_wc0p1_ts3_tcinf_tf1_tw0` →
`step_wc0p1_ts3_tcinf_tf1_tw0_b750`), so a missing figure would silently resolve
to a different member's. The map entries use the `figure_season` parameter
and the curve/sweep entries the year-pooled season, so the manifest is one
reading order rather than twelve hardcoded names. Captions take their
horizons and windows from the parameters, the store attrs and the 026
exports on disk. An entry that resolves to nothing is recorded in a "Gaps"
section of `HEADLINE.md` rather than raising: a partially-run consumer
matrix should still yield a report that says what is missing. An entry read
against another (`pairs_with`) names its figure number, or says it is
absent.

**Stale is missing.** Every export a table reads and every figure entry
carries its sources — `(store kind, regime, member)` — and is a gap if its
mtime is older than the newest `release_years` partition of those stores or
than the 024a key. Otherwise a store rebuilt at a new window would leave the
old consumer products in place under the same names, captioned with the new
window. Sources: 024f at the production member for a weighted 025/026
product, else the 024 counts; 024b for 027; 024c / 024g for unweighted /
weighted 028; 024e for 029 and (every member) 031; 024f for 030. 035
draws 026's area CSVs and 029's beaching curve, so its sources are those CSVs, each checked against
its own stores — a 035 figure drawn from a stale CSV is stale too. 036 has
no store source and is checked against the 024a key alone (its subbasin
assignment; the trajectory zarrs behind its land share are not tracked —
the seeding does not change between runs). Considered recording input build ids in
every product; rejected, mtime needs no consumer change (copying outputs
without preserving mtimes defeats it).

Copies are downscaled to `figure_width_px` (1400) with PIL; the 180 mm /
300 dpi originals stay under `Figures/` as the manuscript versions, so the
print-ready rule above is untouched — 032 adds no styling override because
it opens no figure. Stale `NN_*.png` are deleted before the copy, since the
numbers are positions in the reading order, not identities.

The narrative lines between the tables are computed from the tables
themselves (seasonal spread in points, the member range, the regime
distance ratio), never written as prose that assumes a result.

## Notebook 033 — Shoreline type map (special case)

The substrate axis of the beaching rate model, drawn once as a map and then
tested against the beaching it drives. Reads the data twin's
`shoreclass_bsh_coastline/bsh_coastline_k2_flatfraction.parquet` (64 799
BSH-coastline sub-segment midpoints in EPSG:3035, each with a `flat_fraction`,
a `seg_len_m` and an `on_seam` flag), the 024a key, and the 024e beaching
store — parquet only, no Dask.

**The nest seam is dropped first.** That table traces the outline of the BSH
model's wet cells, and the outline closes along the edge of the fine nest
wherever fine water meets coarse land outside it: the model's water simply
stops there. `on_seam` marks those sub-segments (15 of them, 6 km, 0.02 % of
the modelled coastline); they are not shore and would otherwise enter the
maps and the fit set as coast. 024d keeps the same rows and should: a particle
reaching the nest edge does meet a wall of land-flagged cells there.

**Per hex: the `seg_len_m`-weighted mean flat fraction**, plus the total
coastline length. The midpoints are reprojected 3035 → 4326 (the same `pyproj`
transform 024d uses for the reverse direction) and labelled through the key's
`HexProj`, so hex assignment is the one every `024x` stage uses. A sub-segment
with no class attribution counts **0.5**, the convention 024d applies
([beaching.md](beaching.md)); the length share that is unattributed is carried
as its own column, annotated in the map title and printed. **A hex with no
coastline at all gets no row** — it renders absent rather than as a mid-scale
"mixed" value, which a fill would be indistinguishable from.

Two members are reported, one relationship figure each, and every figure and
printed block names which is which: the
production `step_wc0p1_ts3_tcinf_tf1_tw0_b750` (`trap_flat = 1`, `trap_wall = 0`, so
the realised factor is `trap = ff/100` and **substrate drives the trapping
term**) against `contrast_member = step_wc0p1_ts3_tcinf_b750` (`trap_flat =
trap_wall = 1`, **substrate inert**). Read together they separate "beaching is
on flat coast because the model puts it there" from "beaching is on flat coast
because that is where the drift goes" — the latter is the only thing the inert
member can show.

- **Flat fraction per hex** (`ShorelineType_*.png`) — the headline map, the
  paper's shoreline-classification figure (Methods) and its **reference
  map**: one map at the full page width on the shared extent with its
  colourbar as an inset in the map's empty lower right (`CBAR_INSET`, the
  land east of the Gdansk Basin; authors 2026-11-17: no band under a single
  full-width map), title on one line (share of unattributed coast; the
  nest-seam cut belongs in the caption). **No colormap override**: the default
  sequential map on a pinned `Normalize(0, 1)`, so 0 (fully walled) and 1
  (fully flat) are the ends of the bar on every run. The value drawn is the
  one the model uses, with unattributed coast entering as 0.5; that 0.5 is a
  convention, not a meaningful midpoint, so a diverging map would claim more
  than the data carries, and the unattributed share goes in the title instead.
  This is the only map with the **subbasin codes** (`fontsize=6`, small enough
  to sit inside the western straits at 180 mm and legible in print;
  `representative_point`, KAT/MEC/GDA/ALA nudged by hand in `LABEL_AT`, SOU,
  GRB and KIE with a tight white backing at alpha 0.8 in `BOXED` because those
  straits are filled with hexes shore to shore), an on-map **code → name key**
  (`fontsize=7`, one step above the codes since it is running text; names
  from the sidecar's `subbasin_id_to_name`, in the empty land west of the
  Bothnian Sea so the figure stands alone when extracted) and the **release
  sites**: the 872 REDLIST cells with `F_vesiculo != 0`
  (`data/helcom_fucus_redlist/fucus_release_points.geojson`, baked by `000`,
  the file `010` seeds inside), one hollow marker per cell at its
  representative point. **Overrides: `markerfacecolor="none"`,
  `markeredgecolor="magenta"`, `markersize=2.5`, `markeredgewidth=0.4`.**
  Hollow because the sites sit on the very coastal hexes whose value the
  reader compares against; magenta because the field is the full-range
  default map and the marker must read against both its near-black and its
  yellow end (magenta is the anti-viridis); 2.5 pt is roughly the
  10 km cell's own size at 180 mm, so the marker stands for the cell rather
  than a point source. Considered the cell polygons as outlines (10 km squares
  exceed the 6 km hexes and mesh in the Danish straits and the Åland
  archipelago), the key's `fucus_area_m2 > 0` hexes (1 827 hexes against 872
  cells, a continuous band along the Swedish and Finnish coast) and filled dots
  (they read as noise and occlude).
- **Coastline length per hex** — the denominator of the normalised beached
  weight, and the map that says how much of the flat-fraction map rests on a
  sliver of coast. Default colormap, default linear norm, same layout.
- **Beached weight vs. shore type**, one figure per member, laid out as a
  `subplot_mosaic` — two half-width panels over one full-width panel, because
  the subbasin panel carries 17 long HELCOM names on its y axis and is
  illegible at a third of the page (028's reasoning), while the other two read
  fine at half width. Top left: the scatter of beached weight per km of coast
  against hex flat fraction with its Spearman ρ (log y; the per-km value is the
  fair comparison, since a hex with 40 km of coast catches more than one with
  4 km whatever it is made of, and the raw-weight ρ is printed beside it; the
  count of zero-weight hexes that a log axis cannot show goes in the panel
  title). Top right: the share of beached weight and the share of coastline
  length over flat-fraction bins, as grouped bars — **if beaching merely
  followed the coastline's own composition the two series would coincide**, so
  the gap between them is the whole answer. Bottom: the per-subbasin ρ, names
  on the y axis (031's reasoning: long labels read horizontally off one shared
  column).

  The fit set is the coastal hexes holding at least `min_coast_len_m` (1 km)
  of coastline whose coastline is at least `min_baltic_fraction` (half) inside
  the Baltic. The length cut is because a length-weighted mean over a sliver of
  coast is noise and its per-km weight divides by almost nothing. The Baltic
  cut is the sentinel rule adapted: the key tiles the whole BSH domain, so
  North Sea and Skagerrak coast the Baltic releases never reach would let "no
  Fucus released within reach" masquerade as a substrate signal. It uses the
  shoreline table's own `in_baltic` flag rather than the key's
  `helcom_subbasin >= 0`, because the HELCOM polygons leave 859 genuine Baltic
  coastal hexes unassigned — a coastal hex centred on land or inside an
  archipelago falls outside every polygon — and dropping those would discard
  about half the beached weight. The per-subbasin panel can only show named
  subbasins, so the share of fit-set weight it leaves out is printed alongside
  the share the fit set itself drops. The maps are **not** cut: they show every
  hex that carries coastline.

The `shore_type` flat/wall split of beached weight is printed, not plotted,
per subbasin and pooled over the Swedish-coast subbasins
(`swedish_subbasins_csv`: Western Gotland Basin, Eastern Gotland Basin,
Northern Baltic Proper, Bothnian Sea). `shore_type` is a *threshold* on `ff`
while the trap factor is *linear* in it, so under the production member
wall-labelled sites still beach at `ff/100` of the flat rate and only `ff = 0`
is fully non-trapping; under the contrast member the label moves no weight at
all and the split is the coastline's own composition as the drift samples it.

Both members' partitions are checked as 029/031 do (attrs per file, one
window and rate-model point per member, one window across the two).

Export: `Exports/033/033_<regime>_<season>_<member>.geojson`, columns `hex_id,
flat_fraction, coast_len_m, beached_weight` plus the 024a hex geometry
(EPSG:4326), matching the 025–029 export convention.

## Notebook 034 — Bottom friction (special case)

[`034_BottomFriction`](../notebooks/034_BottomFriction.py) compares the
frictionless `bottom` regime with `bottom_ub49`, the same 010 runs with bed
friction at U_b = 49 mm/s ([bottom_friction.md](bottom_friction.md)). Figure
titles use plain labels ("bottom", "bottom, bed friction") via
`REGIME_LABELS`. One season of `release_years` pooled, as the other
consumers, but **only the releases both regimes hold**: per year the common
in-season release doys (a release lost on one side is dropped from both and
printed). Parquet only (024 counts + 024e production `member` + 024a key,
plus 024f survocc when weighted), ages `[0, max_age_days)`.

- **Weighting** — parameter `weighting`, as 026: `"unweighted"` maps the
  counts store's `n_obs` (friction's effect on transport alone),
  a 024f member tag maps its survival-weighted `surv` (transport plus the
  beaching each regime sees), the released denominator from 024f's `occ`
  at age bin 0. Both run per season; every area, CSV and figure name carries
  the tag.

- **Beached share** — `100·Σw[beach_hex ≥ 0 & beach_age_bin < T/age_bin_days] / Σw`
  (029's definition) per regime at `time_horizons_days`, pooled and per
  release year, on the `(year, release_doy)` pairs both 024e stores and the
  counts comparison hold; `Exports/034/034_beached_<season>_r<radius>m_<member>.csv`
  (`regime, scope, horizon_days, released_weight, beached_pct,
  beached_pct_minus_ref`). Attrs checked per file as in 029.

- **Footprint table and CSV** — the area holding `q` (default 0.9 only, as
  in 026: the 0.5 area is dominated by particles stalling in a few coastal
  hexes) of the particle-time accumulated by `T` (cumulative `[0, T)`, as in
  026): hexes ranked by `weight / water_area_m2` descending, zero-water hexes
  first at zero area, the crossing hex taken fractionally; `length_km =
  √area_km2`. `Exports/034/034_areas_<season>_r<radius>m_<weighting>.csv` carries
  `regime, scope, horizon_days, q, area_km2, length_km` and the
  friction-over-reference area and length ratios, `scope` = `pooled` or a
  release year. Computed notebook-locally rather than read from 026's area
  CSVs, because the release set is the two regimes' intersection.
- **Length ratio vs. horizon** — one panel per `q`: the pooled ratio
  `length_km(bottom_ub49) / length_km(bottom)` as a line, the per-year ratio's
  min–max as a band in the line's colour at `alpha=0.3` (an override, as in
  035, so the line shows through). No ratio-1 reference line (authors): the
  y axis is not forced to include 1, so the ratio's own range fills the
  panel. The ratio is the answer; two absolute lines hide it in their gap.
- **Map pair** at `map_horizon_days` — 026's percentage and mean-particle-density
  rendering, one figure per view, the two regimes **side by side** (reference
  left) at the full 180 mm width under **one shared norm** and one horizontal
  colourbar below the pair (`aspect=40`, `pad=0.01`), so the same colour is
  the same value in both; density is released-normalised on the shared scale.
  The height is a tall seed with the maps' vertical slack measured and cut
  once. The validation cell prints the particle-time the extent cuts off.

`output_root/Figures/034/BottomFriction_{length_<season>,map_<season>_T<h>d}_r<radius>m_<weighting>[_<column>].png`,
180 mm × 300 dpi as above.

## Notebook 035 — Area time series (special case)

[`035_AreaTimeSeries`](../notebooks/035_AreaTimeSeries.py) draws, on one age
axis, 029's beaching curve and 026's area exports
`Exports/026/026_areas_<regime>_<season>_<tag>.csv` for several regimes —
"how much has beached, and how much water holds the cloud, by T". CSV only,
no parquet; it runs after 026 (every regime it draws) and 029
(`Exports/029/beached_curve_<regime>_<season>_<beaching_member>.csv`, one per regime); the `seasons` layout reads instead the per-year
`beached_curve_by_year_<regime>_<season>_<beaching_member>.csv`).

| parameter | default | |
|---|---|---|
| `regimes_csv`, `tags_csv` | `surface_stokes,bottom_ub49`, the production member for each | one 026 weighting tag per regime, position by position (D3) |
| `beaching_member` | `<production member>` | the 029 member whose per-regime beaching curves (029's `beached_curve_*` exports) are panel (a); a regime's missing curve is printed and left out |
| `season` | `ALL` | one release season per figure |
| `layout` | `regimes` | `regimes`: the figure below for `season`; `seasons`: the season figure (`season` ignored) |
| `area_quantile` | 0.9 | must be a `q` the CSV holds, else it raises |
| `checkpoints_csv` | `10,30,60,90,120,150,180` | `seasons` layout: the strip ages (d); one missing from an export raises |
| `seed` | 35 | `seasons` layout: RNG seed of the x jitter, printed |
| `hex_radius` | 6000 | labels the figure only; the CSV names carry no radius |

- **Two panels stacked** on one shared x axis "age / horizon T (d)", 180 mm ×
  120 mm: (a) beached % of released, (b) √area holding `q` (km, left axis;
  lines and bands drawn in √area) with the area on a right-hand
  `secondary_yaxis` (`L²/10³`, inverse clipped at 0). Beaching
  is cumulative by age as the area is by horizon (ages in `[0, T)`, every
  age-bin edge), so the panels share the axis. y from zero so regimes compare
  as ratios, top 20 % above the highest band for labels and the panel letter.
  Panel letters (a), (b) sit inside the panels, top right. No title; one
  default legend in panel (a), upper left (`REGIME_LABELS`), names the
  regimes for both panels. Considered inline text labels at the first
  horizon; rejected, the lines start together there and the labels
  collided. The weighting, the season and the band go in the caption.
- **√area primary, area secondary** (an override of the one-quantity-per-axis
  default): √area is a length scale that grows near-linearly with T, so its
  curves and bands read on a linear axis; the area is still read off the same
  curves on the right, in 10³ km² so ticks are round two- or three-digit
  numbers (0, 50, 100, …). The square scale crowds equal area steps towards
  the top: ticks are walked up from 0 and one closer than 1.2 tick-label
  heights to the last kept is dropped. Considered separate area and √area
  panels; rejected, the two carry the same information (one panel fewer).
- **One colour per regime** from the default cycle in `regimes_csv` order
  (surface_stokes C0, bottom_ub49 C1 at the defaults, as in 039; the beaching curve takes its regime's colour); the pooled value is a line with
  markers (one per exported horizon), the per-release-year min–max a band in
  the same colour at `alpha=0.3`. The pooled area can sit outside the band: it
  ranks the summed weights, which spread over more hexes than any one year's.
- **Season figure** (`layout = "seasons"`,
  `Figures/035/AreaTimeSeries_seasons_r<radius>m.png`, 180 × 240 mm):
  a 2 × 2 grid, rows (a, b) beached % against age and (c, d) √area holding
  `q` against horizon, columns one regime each (`REGIME_LABELS` as column
  titles), at the `checkpoints_csv` ages (10, 30, 60, 90, 120, 150, 180 d) on
  a categorical x axis. One jittered strip per checkpoint and panel: one dot
  per release season × release year of that regime (4 × 9 = 36), from 029's
  `beached_curve_by_year_<regime>_<season>_<member>.csv` and 026's per-year
  rows (`scope` ≠ `pooled`). x jitter uniform within ±0.3 of a category from
  `np.random.default_rng(seed)` (seed printed), so every point is drawn. The min–max (and count) over season × year per regime
  and checkpoint is printed for both quantities. Considered lines per season;
  rejected, they show only the pooled value. Considered both regimes on one
  shared y axis per quantity; rejected, bed-friction beaching (≤ 12 %) and
  √area (260–320 km) squeeze under the surface values (up to ~80 %, 310–475 km).
  Considered a seaborn swarm; rejected, at this marker size it cannot place
  every point and piles the rest at the swarm's edge. Considered dodging by
  season (a fixed sub-column per season); rejected (author's choice).
- **Override: season colours from Paul Tol's muted set**, DJF indigo
  `#332288`, MAM green `#117733`, JJA sand `#DDCC77`, SON rose `#CC6677`: the
  regime is the column, so colour carries the season; the default cycle's
  C0/C1 mean surface_stokes / bottom_ub49 everywhere else in the paper, and its
  C2–C5 fail colour-vision deficiency (C2 green / C3 red: min CIEDE2000 4.6
  under deuteranopia). Checked with the Machado et al. (2009) severity-1
  matrices: min pairwise ΔE2000 39 normal, 20 protanopia, 18 deuteranopia,
  24 tritanopia; L* 22 / 44 / 82 / 56, so it also separates in greyscale.
  Considered Okabe–Ito (black, bluish green, yellow, reddish purple; 16 under
  deuteranopia, MAM/SON 3 apart in L*), Tol bright (purple, green, yellow,
  red; 15 under deuteranopia) and Tol muted indigo/teal/sand/purple (14
  under protanopia); rejected, each has a weaker worst pair.
- **Override: marker size and page height.** Plain dots of 4.5 pt, the
  smallest that reads in print at 180 mm; the page is 240 mm high (near the
  A4-float cap) to give the strips room. No season markers: colour alone
  separates the seasons under every simulated CVD (author choice).
- **y axes**: each panel autoscaled on its own points; beached % from 0. A
  6 % headroom above the autoscaled top keeps the top-right panel letter
  clear of the highest point.
- **Missing export** — a regime whose area CSV is absent is printed as
  `MISSING:` and left out of either layout (a one-regime interim still
  draws, with one column in the seasons grid); no area CSV at all raises, and
  so does having no beaching curve at all (a single missing curve is printed
  as `MISSING:`).
- A computed table of the plotted values is printed; no export of its own.

`output_root/Figures/035/AreaTimeSeries_<season>_r<radius>m.png`, 180 mm
wide, 300 dpi; 032 picks the year-pooled season's figure. Considered drawing the
series inside 026; rejected, 026 runs one regime at a time and the
comparison is the point.

## Notebook 036 — Seeding map (special case)

[`036_SeedingMap`](../notebooks/036_SeedingMap.py) draws the release set: the
872 REDLIST cells `010` seeds from
(`data/helcom_fucus_redlist/fucus_release_points.geojson`), as filled cell
polygons on the shared extent, in two side-by-side panels, plus the
right-hand panel on its own at the full page width.

| panel | value | source |
|---|---|---|
| left | HELCOM level-2 subbasin of the cell | 024a key `helcom_subbasin` of the hex at the cell's representative point (029's mapping) |
| right | land-seeded share of the cell's particles (%) | `land_seed` of every trajectory zarr of `land_regime` / `land_release_year` (default `surface_stokes` 2019, 73 releases) |

- **Land share from the zarrs.** 010 seeds cell-major, so trajectory `i`
  belongs to cell `i // particles_per_cell`; a particle is land-seeded when
  010 flags it (`land_seed`: release position in a land cell of the 005 land
  set). No store holds land seeds (024 and 024d drop them), so the zarrs are
  the only source; reading
  `land_seed` of 73 zarrs takes seconds. One regime-year (7 300 particles per
  cell) suffices: the land set is fixed over the forcing period and differs
  between regimes only in a few fine-grid cells, so releases differ only by
  the sampled positions.
- **Subbasin borders, not outlines**: 006's borders, as on every map
  ("Subbasin borders" above).
- **Override: categorical palette beyond the default cycle.** 16 subbasins
  hold cells; the default 10-colour cycle would give pairs of subbasins one
  colour and the legend could not separate them. The palette is the default
  cycle followed by `tab20`'s light tints of the same hues (the cycle's own
  paired extension), with grey (index 7 of both) held back for the 3
  `_outside` cells. Subbasins take colours in order of their cells' mean
  latitude, so a hue and its tint go to a southern and a northern basin,
  never to neighbours. Considered `tab20` in its native order; rejected, it
  puts each hue next to its tint and adjacent basins would read as one.
- **Override: subbasin borders** in mid-grey (`"0.5"`), width and zorder
  as on every map ("Subbasin borders on every map"), over the cell fills and
  under the coastline. No subbasin codes: the legend names the subbasins.
- **Land-share panel**: default colormap, fixed `Normalize(0, 100)`, colorbar
  right of the map (027/033 placement for the tall Baltic crop). The
  single-panel copy is one map at the full page width with the
  colorbar under it, 033's full-width layout.
- **Legend** under both panels, three columns, entries in colour order with
  the cell count per subbasin.
- A table of cells, share of cells and mean land-seeded share per subbasin is
  printed; no export.

`output_root/Figures/036/SeedingMap_r<radius>m.png` (two panels) and
`LandSeededShare_r<radius>m.png` (single panel), 180 mm × 300 dpi;
`SeedingMap` is the first entry of 032's figure list.

## Notebook 037 — Median-age grid

[`037_MedianAgeGrid`](../notebooks/037_MedianAgeGrid.py)
(`scripts/037_MedianAgeGrid_job.sh [season] [hex_radius] [member]`): median
particle age per hex for the regimes of `regimes_csv` (at most two, so a
figure fits one page), layout by `weightings`:

| `weightings` | layout | job-script figures |
|---|---|---|
| `both` | one row per regime, columns "with beaching" (024f member) \| "without beaching" (unweighted), regime as row label | `surface_stokes,bottom`; `bottom_ub49` |
| `weighted` | with beaching only, one row, one panel per regime, titled regime + weighting | `surface_stokes,bottom_ub49` |

Reads only 026's `Exports/026/026_medianage_<regime>_<season>_<tag>.geojson`
(mapped hexes only), so classes, mask and backdrop are 026's; one shared
colorbar; `Figures/037/MedianAgeGrid_<regimes>_<season>_r<radius>m_<weightings>.png`.
Considered a list of weighting tags as columns; rejected, weighted-only with
regimes as rows would stack full-width maps two pages tall.
Prints hexes mapped and the weight-weighted median of hex medians per panel.
Considered a multi-member mode in 026; rejected, a per-run notebook would
then read other runs' outputs. Run after 026 for both weightings.

## Notebook 038 — Connectivity-matrix grid

[`038_ConnectivityMatrixGrid`](../notebooks/038_ConnectivityMatrixGrid.py)
(`scripts/038_ConnectivityMatrixGrid_job.sh [regimes_csv] [season] [member] [weighting]`):
one figure of 028's row-normalised connectivity matrix (share of the
origin's particle-time spent in each target), columns = every regime of
`regimes_csv` × the weightings `weighting` selects (`with_beaching`: the
024g member with the beached column; `without_beaching`: unweighted;
`both`: with | without), rows age < 30 d | < 180 d, from 028's
`Exports/028/connectivity_<regime>_<season>_<tag>_T<h>d_share.csv`;
`Figures/038/ConnectivityMatrixGrid_<regimes joined by _>_<weighting>_<season>.png`.

| parameter | default | |
|---|---|---|
| `regimes_csv` | `surface_stokes,bottom_ub49` | one column group per regime, left to right |
| `weighting` | `with_beaching` | `with_beaching`, `without_beaching` or `both` |
| `season`, `horizons_csv`, `member` | `ALL`, `30,180`, production member | |

The default is the paper figure: S | F side by side, both with beaching;
regimes as columns so the two regimes compare cell by cell along a row at
the same horizon, and the horizons stack as rows on the shared target axis.
`bottom` with `both` gives the per-regime with | without 2×2. Suptitle
"connectivity matrix" plus what every column shares (the weighting, or the
regime); column titles name what varies. 028's rendering (codes west→east,
batlow 1–2–5 classes 1e-5–1, beached column after a gap with whole-%
labels; 028's export names that target `beached`), plus: width ratios
follow each column's cell count so cells stay square (~4.0 mm for S | F)
and rows align; origin codes on the left column, target codes vertical on
the bottom row only; "beached %" as a vertical tick under each beached
column (above the matrix it lifted one column title out of line); a "0"
cell label is a beached share < 0.5 %; colorbar "share of particle-time"
with `pad=0.01` (the default left an ~8 mm blank band above it); default
font sizes. Closure printout: per regime × horizon × tag, the beached-share
range, that every origin's row sums to 1 (max deviation printed), and the
self-retention range. Run after 028 for every regime and tag drawn.

## Notebook 039 — Trajectory overview (special case)

[`039_TrajectoryOverview`](../notebooks/039_TrajectoryOverview.py)
(`scripts/039_TrajectoryOverview_job.sh [regimes_csv] [n_tracks]`): an
illustration of the run setup, `n_tracks` (3 000) hourly tracks per
regime, each cut at a sampled beaching time or else run to
`max_age_days` (180 d), overlaid on one map with the
model coastline and 006's subbasin borders (026's extent and strokes), one
default-cycle colour per regime (C0, C1, ... in `regimes_csv` order, which
is also the draw order: first at the bottom); default
`surface_stokes,bottom_ub49`.
`output_root/Figures/039/TrajectoryOverview_<regimes>_n<n>.png`, 180 mm ×
600 dpi.

- **Matched pairs.** Releases are paired on release date (zarr name) and
  trajectory index: 010 seeds cell-major in a fixed cell order, so index `i`
  is the same release cell in every regime, but the within-cell position is
  each run's own draw — matched on cell, not on start point. A pair is
  eligible when its index is in the 024d beaching-forcing sidecar of every
  regime (the sidecar's `trajectory` coordinate: real drifters,
  `land_seed == 0` with a finite release position, the set every beaching
  store counts); release dates need a trajectory zarr and a sidecar in every
  regime. `release_years` 2016–2024.
- **Beaching cut.** Each track ends at a beaching time `T*` drawn by
  inverse-transform sampling from its own survival `W(h) = exp(−A(h))`
  under the rate-model `member` (production
  `step_wc0p1_ts3_tcinf_tf1_tw0_b750`, the same criterion for both regimes,
  [beaching.md](beaching.md)): `u ~ U(0, 1)` per track and regime,
  `T* = first h with W(h) < u`, so `P(T* > h) = W(h)`. `A` is rebuilt from
  the sidecar's `w_on`/`dist`/`ff` rows (`searchsorted` of the picked
  indices in the sidecar `trajectory` coordinate) with 024e's exponent and
  member tag copied verbatim; tracks with `W ≥ u` over `[0, 180 d)` run to
  180 d. Validated per regime on the first picked date: whole-sidecar
  residual `Σ W(180 d)` per `release_hex` against the 024e partition (and
  its attrs against 039's rate parameters). Prints cut share vs the
  expected `mean(1 − W(180 d))` and 029's pooled beached % at 180 d.
- **No beaching markers**: the figure shows track coverage under beaching,
  not where beaching happens (029 maps that). Considered regime-coloured
  dots at the cut; rejected, along the coast they read as a thicker coastline.
- **Cluster sampling.** The zarrs are chunked 10 000 trajectories, so a
  scattered pick reads whole chunks. Per release date one chunk is drawn with
  probability proportional to its eligible count, then `n_tracks` pairs
  uniformly from the eligible pairs of the drawn chunks, then the beaching
  `u` (one RNG, `seed` = 20261208, printed). Counts per year and season are
  printed.
- **3 000 tracks, not 10 000.** At 10 000 the surface cloud saturates to a
  solid fill and single tracks no longer read; 3 000 keeps the line texture.
- **Override: `line_lw` 0.12 pt, `line_alpha` 0.7.** 0.12 pt is one pixel at
  600 dpi, the thinnest line that renders as a line; alpha > 0.5 keeps each
  track visible over the other regime instead of a tinted haze.
  Considered hairlines (0.05–0.08 pt) at alpha 0.15–0.25 on 10 000 tracks;
  rejected, sub-pixel lines draw as antialiasing haze.
- **Override: 256-colour palette PNG** (PIL median cut, kmeans 3, no dither)
  after `savefig`: ~4 MB in the paper PDF instead of ~10 MB, mean pixel error
  0.2/255, indistinguishable at 100–1600 % zoom. pdfTeX copies palette PNGs
  into the PDF as is. Considered pngquant + oxipng (0.2 MB smaller, two more
  dependencies), lossless oxipng (9 MB), vector PDF (12 MB, darkness depends on
  the viewer), rasterised tracks in a PDF (7.7 MB), 450/400 dpi (heavier lines),
  JPEG (ringing on 1-px lines); rejected.
- **Override: 600 dpi** (the only 025–041 figure not at 300 dpi). At 300 dpi
  one pixel is 0.24 pt, so 0.12 pt lines would again be sub-pixel haze.
- Legend upper left: one line entry per regime; no ticks (plain lon/lat axes, 026's aspect).

## Notebook 040 — Chain grid (special case)

[`040_ChainGrid`](../notebooks/040_ChainGrid.py)
(`scripts/040_ChainGrid_job.sh [season] [hex_radius] [member] [horizon_days]`):
mean particle density (code `dilution`) at one horizon (180 d) along two
chains of model choices, one figure per chain, one row, one panel per step:

| figure | panels, left to right |
|---|---|
| `_friction` | `bottom` unweighted → `bottom_ub49` unweighted → `bottom_ub49` with beaching (`member`) |
| `_beaching` | `surface_stokes` unweighted → `surface_stokes` with beaching (`member`) |

Reads only 026's `Exports/026/026_<regime>_<season>_<member|unweighted>_T<h>d.geojson`,
so scale, mask and backdrop are 026's: `BoundaryNorm` on
`dilution_floor`–`dilution_top` (1e-9–1e-3 km⁻², parameters that must match
026's) at two classes per decade, turbo, `extend="both"`, NaN `dilution`
(zero-water and sliver hexes) undrawn, every other hex drawn (below the floor
in the under colour). One colorbar per figure; panel titles name regime and
weighting. `Figures/040/ChainGrid_<season>_T<h>d_r<radius>m_<member>_{friction,beaching}.png`,
180 mm × 300 dpi, 026's `fit_height` layout (fixed page width, so no
`bbox_inches="tight"` crop). Each figure spans the page, so the two-panel
beaching maps are wider than the three-panel friction ones; the shared
scale is what compares. Prints per panel the weight share below the floor,
above the top and undrawn, and the maximum density.

- Considered one 2 × 3 grid with the surface row's friction slot empty;
  rejected, the paper cites the two chains separately.
- No Σ-weight ratio between panels: bottom and bottom_ub49 need not hold the
  same releases, and the export carries neither released total nor water
  area. Density is per released particle-time, so the colours compare.
- Run after 026 at `member` and unweighted for all three regimes; off the
  consumer matrix (work-list line `040 - <season> <member>`).

## Notebook 041 — Beaching time series and tracks (special case)

[`041_BeachingTimeSeries`](../notebooks/041_BeachingTimeSeries.py)
(`scripts/041_BeachingTimeSeries_job.sh [cases]`): the beaching rate model
([beaching.md](beaching.md)) along a few author-picked drifters, two
figures. Per `(regime, release date)` in `cases` it reads `w_on`, `dist`,
`ff` of the 024d sidecar and rebuilds `a = Δt/τ` with 024e's copied
exponent at `member` (production by default; tag rebuilt and asserted);
tracks come from the 010 trajectory zarrs (`sel(trajectory=…)`). Validation
as 039, once per `(regime, release date)` used: residual `Σ W(max_age_days)`
per `release_hex` of the whole sidecar against the 024e month partition
(`beach_hex == -1`, same `release_doy`), max rel. diff < 1e-5; each picked
trajectory must be in the sidecar (a real drifter).

**Selection = the author's pick.** `cases` = `"label|regime|YYYYMMDD|trajectory;…"`,
coloured C0, C1, … in order. Default:

| colour | label | regime | release | traj | why |
|---|---|---|---|---|---|
| C0 | one event | `surface_stokes` | 2016-02-25 | 65587 | fast event: `W` drops from ~1 to ~0 in one beaching episode |
| C1 | partial steps | `surface_stokes` | 2019-08-29 | 81677 | stepwise losses, one of them in a model-coastline corner |
| C2 | no beaching (steep shores) | `surface_stokes` | 2016-02-25 | 12187 | never beaches: stays on steep / wall shore (trap 0) |
| C3 | bottom, bed friction | `bottom_ub49` | 2019-08-29 | 70488 | bottom drifter that loses weight only in the few hours of strong onshore surface Stokes drift |

Considered keeping the criteria-based search (thresholds + seeded RNG draw)
as a `cases = ""` path; rejected, two selection paths double the notebook
and parameter cell for a pick that is made once (git history keeps it).

**Time series** — `Figures/041/BeachingTimeSeries_<member>.png`,
180 mm × 150 mm, 300 dpi; one column per case, rows (`sharey` per row):

| row | quantity | note |
|---|---|---|
| 1 | distance to land (km) | `dist·25 m`; beyond `band_max_m` (5 km) blank; `band_m` line |
| 2 | `w_on` (m s⁻¹) | `w_c` line |
| 3 | trap = `trap_wall + (trap_flat − trap_wall)·ff/100` | in band only |
| 4 | `τ` (h), log, 1–1000 h (partial steps reaches 300 h at trap 0.01) | one dot per hour with finite `τ`; blank where `τ = ∞` (outside band, `w_on < w_c`) |
| 5 | `W = exp(−A)`, linear | `A = Σ a`; guides at 0.5 and 0.25, the map's tint-class edges |

Prints a per-case table (in-band hours, rate-on hours, `W` at 30/90/180 d)
and per case the finite-`τ` hours, their range and how many lie above the axis.

- `τ` on a log axis rather than `1/τ` linear: the trap factor scales `τ`
  (`τ_strong/trap`, 3 h at trap 1), which reads as a level on a log axis.
  Considered `1/τ` linear with 0 for `τ = ∞`; rejected, `τ` in hours reads directly against `τ_strong`. No
  `A` panel: `W` carries it.

- Cases as columns, quantities as rows: each quantity compared across cases
  on one scale. Considered one figure per case; rejected, the cross-case
  contrast is the point.
- **Override: `linewidth=0.8`** — 4 320 hourly samples share a ~40 mm
  panel; the default 1.5 pt merges neighbouring spikes into a block.
- **Override: each column in its case colour**, matching the map;
  thresholds in mid-grey (`"0.5"`, every cycle colour names a case), named
  in the suptitle rather than a legend (a legend covers the data in 25 mm
  rows); short row labels for the same reason.
- **Override: `τ` as dots** (`marker="."`, markersize 2, no line):
  finite-`τ` hours are often isolated, and a line through the NaN gaps
  would drop them.
- **Override: `W` guides** at `w_hi`/`w_lo` in mid-grey, 0.5 pt, thinner than
  the data so they read as guides.
- **Override: column titles** at the body font size (`"medium"`), labels
  wrapped at 20 characters, so four columns' titles do not collide.

**Map** — `Figures/041/BeachingTracksMap_<member>.png`, 180 mm wide
(height fitted to the map, 026's loop), 300 dpi; plain lon/lat axes with
039's aspect, extent = all tracks ± `map_margin_deg` (0.6°). Backdrop as
039: model coastline (fine grid first) black 0.5 pt, 006 borders mid-grey
1.1 pt. The BSH coastline points of the data twin's shore-class table
(`shoreclass_bsh_coastline`, seam and unclassified points dropped) are
coloured by flat fraction: flat ≥ 0.5 C9, mixed 0.1–0.5 C8, steep < 0.1 C5.
Zoom inset (`zoom_*`, 10.12–10.45 °E, 55.70–56.10 °N) on the bottom
drifter, over Norway / the Skagerrak at the left, below the legend.

- **Override: line tint = `W(t)` class.** Per hourly segment the case
  colour blended towards white, `f·colour + (1 − f)·white`, `f` = 1
  (`W ≥ w_hi` = 0.5), 0.55 (`w_lo` = 0.25 ≤ `W` < 0.5), 0.25 (`W` < 0.25);
  three grey legend entries name the classes. Considered a continuous fade
  to white; rejected, the tint cannot be read back as a `W` value. Segments
  stacked by mean tint (zorder), so a pale track never covers a saturated one.
- **Override: release dot** markersize 2.5, black edge 0.3 pt — small, but
  distinct on its own track; no other markers (029 maps where beaching
  happens).
- **Override: shore dots** `s` = 0.15 (map), 3 (inset), unedged — they
  colour the coastline rather than bury it; legend handles enlarged.
- **Override: fonts** legend 6 pt (eleven entries in the emptiest corner),
  title 8 pt (one line), inset ticks 5 pt (a ~45 mm inset); inset frame
  lines grey `"0.3"`.

## Cross-references

- [beaching.md](beaching.md) — 029/031/033's store, model, and limitations.
- [survival_occupancy.md](survival_occupancy.md) — 030's store and the
  survival-weighting behind it.
- [seeding.md](seeding.md) — release-set semantics every viz reads.
- [distance_calculation.md](distance_calculation.md) — 022's metric.
- [hexbinning_and_connectivity.md](hexbinning_and_connectivity.md) — the
  stores 025/026/027 read, and 028's 024c/024g connectivity section.
- [job_scripts.md](job_scripts.md) — how each of these is submitted.
- [../AGENTS.md](../AGENTS.md) — the styling rules this doc defends
  exceptions to.
