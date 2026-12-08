# Agent guidelines for this project

(This file is `AGENTS.md` on disk and symlinked to `CLAUDE.md`.)

## Scope

Parcels-based Lagrangian dispersal study for *Fucus vesiculosus* in the
Baltic Sea, driven by BSH operational-model currents (HBMnoku) plus
optional Stokes drift from the CMEMS Baltic Wave Hindcast. The repo
covers the full pipeline: input preparation, Parcels runs, per-trajectory
visualisations, and a hex-aggregated dispersal store for interactive
source↔sink queries. Intended to support a published study.

## Principles

**This is pre-alpha research code.** No installed base, no users to migrate.
Internal API changes are free. Anything prefixed with `_` is internal.

**Greenfield mindset.** If the current shape is in the way of the right shape,
reshape it. Don't add workaround constraints when restructuring eliminates the
problem. Deletions, renames, and rewrites are the normal mode. **No produced
data on NESH needs preserving** — filenames, output layout, and notebook
numbering are free to change.

**"Already X" is not a justification.** When deciding a name, layout, or API
shape, don't defend an option on the grounds that "AGENTS.md already uses X",
"the notebooks already call it X", or "historical usage is X". That's inertia,
not an argument. State the merit-based case at the moment of the decision, or
concede there isn't one and change course. This applies equally to plan docs,
PR descriptions, and code review — scrub "already…" reasoning wherever it
appears.

**Be ruthless about dropping dead code.** Patch sparingly; rewrite when the
abstraction is wrong. Prefer clean parameter plumbing over clever hacks — no
monkey-patches, global state swaps, or closure tricks when passing a parameter
through the call chain is cleaner.

**Be diligent about follow-through.** When you touch a name, signature, or
path, grep for every reference and update them in the same pass. Don't leave
stale imports, dead references, or half-updated docs for a later cleanup step.

## Agent workflow

**Planning before code:** Write plans to `plans/*.md` before touching source.
Don't skip planning for complex changes; don't let implementation agents make
architectural decisions unguided.

**Model choice:** Use a lighter model for mechanical and verification tasks.
Reserve more capable models for architecture, design decisions, and judgment
calls.

**Always review after implementation:** A separate review agent should examine
the result. This catches both conceptual mistakes and quality issues.

**Experimental validation:** Use `tmp_*/` directories to prove ideas before
committing to architecture changes. Once validated, clean up or move to
permanent locations.

## Tooling

Use **pixi** for environment management. Run all commands with `pixi run
<command>` directly — this repo does not use `[tasks]` in `pixi.toml`.
Prefer conda packages; use pypi only when no suitable conda package exists.

**Dev-tool installs.** For tools that don't touch the project env
(git-lfs is the canonical example), recommend `pixi global install
<tool>` from conda-forge. Don't suggest `pip`, `brew`, or `apt` — not
even as "or" fallbacks — in README, docs, or chat replies. Tools that
*do* need project dependencies (jupytext, papermill, jupyter, python)
stay in the project env; invoke them via `pixi run <tool>` so they see
the kernel and the full dep tree.

**Always invoke through `pixi run`.** Don't resolve a python executable
once (e.g. `pixi run which python`) and then call that binary directly
in subsequent commands. Conda packages like GDAL, proj, and cartopy
ship `etc/conda/activate.d/*.sh` scripts that set `PROJ_DATA` /
`GDAL_DATA` and similar; bypassing `pixi run` skips those hooks and
produces cryptic env-setup failures that look like missing data files.
Same applies to `jupyter`, `jupytext`, `papermill`, `python` itself —
prefix every invocation with `pixi run`.

**Shell.** Always work from the repo root. Don't `cd` into subdirectories
between commands — pass relative paths to tools (e.g.
`pixi run jupytext --sync notebooks/foo.md`) or use a subshell
`(cd notebooks && ...)` for one-off needs. Don't pass `-C <path>` to
`git` for ordinary repo-root operations; it already operates on the cwd.

**`./data/` and `./paper/` are submodules — pwd matters.** Both point at
foreign repos (see §Data access and §Manuscript), so git commands inside
them act on the *submodule*, not the main repo. A plain `git status` in `data/` reports
only twin-side changes and ignores every modification in the main tree;
`git rm --cached -r data/` from inside `data/` resolves `data/data/` and
fails outright. Never leave cwd sitting inside `data/` between unrelated
commands — if you need to operate on a submodule (fetch, pull, the rare
twin push), use an explicit `(cd data && git <cmd>)` subshell so cwd
returns to the repo root automatically, or prefix a single command with
`git -C data <cmd>` (this is the one exception to the "no `-C`" rule
above).

A submodule checkout does not follow the superproject across branches.
After `git switch`, `git status` reports ` M data` whenever the recorded
gitlink and the checkout disagree; run `git submodule update` to
reconcile, and never `git add` a gitlink you did not deliberately move.

## Pipeline stages

A single linear pipeline, named with 3-digit stage numbers and gaps of 10
for inserts. Region/year belong to the parameters cell, never in the
filename.

- `notebooks/00x_*.{md,py}` — inputs and preprocessing (start-location
  prep, Stokes download, 2D-field extraction, BSH coastline
  extraction, wall-velocity and land fields per nest × regime for 010
  (`005`, after 003), the subbasin borders every map draws, continuous
  and ending on the model coastline, and the per-subbasin model-water
  outlines the per-origin maps ring the origin with (`006`,
  docs/visualisations.md "Subbasin borders", "Origin ring")), with `scripts/00x_*_job.sh` SLURM wrappers.
- `scripts/010_FucusDispersal_{surface_stokes,bottom,bottom_ub49}_job.sh` +
  `notebooks/010_FucusDispersal.py` — Parcels runs, papermill-swept
  across (year, doy, regime), RK4 with a wall velocity ε = 2 mm/s off
  land and a land-step reject (docs/wall_velocity.md); `bottom_ub49` is
  the bottom run with bed friction at U_b = 49 mm/s
  (`break_off_speed_mm_s`, docs/bottom_friction.md). Writes trajectory
  zarrs under `output_root/Trajectories/<regime>/<year>/`, with a
  per-trajectory `land_seed` flag that defines the real-drifter set
  downstream.
- `notebooks/020..023_*.md` — per-trajectory visualisations (raw lines,
  time stats, distance vs. time, density + mean-age heatmaps).
- `notebooks/024a_*` — static hex key (geometry/attrs, once per radius);
  `notebooks/024_*` — occupancy counts store; `notebooks/024b_*` —
  per-source-hex distance histogram store. The two stores are the heavy
  per-`(regime, year)` trajectory-zarr aggregations.
- `notebooks/024c_*` — source→sink connectivity store, reduced from the
  024 counts store.
- `notebooks/024d_*` — beaching forcing sidecar: per real drifter and
  hour, the rate-model-free ingredients (onshore Stokes, distance to
  land, hex id, shore flag, displacement), one zarr per trajectory zarr,
  for every regime (all beach under the same surface-Stokes criterion in
  a 750 m band, docs/beaching.md).
  The heavy trajectory + raw-Stokes pass. `notebooks/024e_*` (beaching
  weight) and `notebooks/024f_*` (survival-weighted occupancy) are
  seconds-per-zarr reducers over it, one store per rate-model member.
- `notebooks/024g_*` — survival-weighted connectivity: the same `exp(−A)`
  weighting as 024e/024f applied to 024c's origin→target subbasin axis,
  reduced from the 024d sidecar. One store per rate-model member; emits
  both `w_obs` and `n_obs` so 028 compares weighted and unweighted on one
  population (real drifters only — unlike 024c, which keeps land seeds).
- `notebooks/025_*`, `notebooks/026_*`, `notebooks/026a_*`,
  `notebooks/026b_*`, `notebooks/027_*`, `notebooks/028_*`,
  `notebooks/029_*`, `notebooks/030_*`, `notebooks/031_*` — lightweight
  parquet-only consumers (no Dask cluster): hex relative-density maps —
  share of particle-time and, per km² of hex water area, dilution
  (025, 026b) or mean particle density of the released particle-time (026, 026a), one
  release season per run with the `release_years` (2016–2024) pooled, from the 024
  counts (unweighted) or 024f (survival-weighted, via the `member`
  parameter) store (025), the same at cumulative elapsed-time horizons via
  the `age_bin` axis plus the median particle age per hex and the water area
  holding 90 % of the cloud (026), split per origin subbasin (026a) and per origin subbasin ×
  release year (026b), per-source-hex crow-flies distance
  quantiles via the 024b store (027), the subbasin connectivity views from
  the 024c (unweighted) or 024g (survival-weighted, via the `member`
  parameter) stores — raw matrix, row-normalised connectivity (share of the
  origin's particle-time spent in each target) per age horizon, and
  interannual range, with CSV exports (028), beaching maps
  (where beached beside beached % by release hex) and the
  afloat-by-origin-subbasin table (029) and survival occupancy
  heatmaps (030) for one 024e/024f member, and the rate-model sweep
  across members (031).
- `notebooks/034_*` — bed-friction comparison: `bottom` against
  `bottom_ub49` on the releases both hold, one season of the
  `release_years` pooled, area holding 90 % of particle-time per horizon
  (pooled and per year) plus a map pair, from the 024 counts store, and
  beached % per horizon from the two production 024e stores.
- `notebooks/035_*` — beaching and area time series: beached % (029's
  curve CSV per regime), the area holding 90 % of particle-time and its
  square root against age / cumulative horizon, one line per regime with
  the interannual band, read from 026's area CSVs and 029's beached-curve
  CSVs (so after 026 and 029).
- `notebooks/036_*` — seeding map: the release cells by HELCOM subbasin
  (the 024a key's assignment) and the land-seeded share per cell, read
  from `land_seed` of one regime-year of trajectory zarrs.
- `notebooks/037_*` — median-age grid: median particle age per hex,
  columns with | without beaching, one row per regime, or with beaching
  only as one row of regimes (at most two per figure), read from 026's
  median-age GeoJSONs (so after 026).
- `notebooks/038_*` — connectivity-matrix grid: one figure, columns
  regimes (default surface_stokes | bottom_ub49) × with | without beaching
  (`weighting`), rows age < 30 | < 180 d, read from 028's connectivity
  share CSVs (so after 028).
- `notebooks/039_*` — trajectory overview: tracks of matched release pairs
  (same date and release cell, real drifters in both) of two regimes
  overlaid on one map, each cut at a beaching time sampled from the 024e
  production rate model (rebuilt per track from the 024d sidecar) and dotted
  there, uncut tracks to 180 d; from the trajectory zarrs; 600 dpi.
- `notebooks/040_*` — chain grid: mean particle density at 180 d along the
  model-choice chains, two figures (bottom → bed friction → bed friction
  with beaching; surface + Stokes drift without → with beaching), read from 026's
  per-horizon GeoJSONs (so after 026).
- `notebooks/041_*` — beaching time series (draft for the authors): per
  drifter, hourly distance to land, onshore Stokes, trap factor, rate `1/τ`
  and surviving weight `W` over 180 d, four drifters of one release date
  chosen by explicit criteria with a seeded RNG (one event, partial steps,
  offshore `surface_stokes`; the `bottom_ub49` twin of the first), from the
  024d sidecars with 024e's rate model, validated against 024e.

## Data access

Inputs live in the **data twin repo** at
<https://git.geomar.de/od-lagrange/2025_fucus_dispersal_data>, wired in
as a git submodule at `./data/`. Clone with
`git clone --recurse-submodules` or run `scripts/fetch_data.sh` after a
plain clone. Top-level layout (`<source>_<dataset>`):
`helcom_subbasins_2022/` (HELCOM polygons),
`helcom_fucus_redlist/` (Fucus shapefile + the derived release-points
geojson baked by 000), `bsh_hbmnoku_static/` (BSH static grids
including H0 in `static_file_{fine,coarse}/` plus the wet-cell
coastline geojsons), `bsh_hbmnoku_demo/` (one-day BSH HBMnoku c/h/t/z
demo subset), `cmems_stokes_sample/` (one-day Stokes drift), and
`shoreclass_bsh_coastline/` (per-sub-segment `flat_fraction` of the BSH
coastline, consumed by 024d) — all
under the attributions listed in `ATTRIBUTION.md`.

`scripts/obtain/*.sh` is the canonical recipe for each input from
upstream public sources (HELCOM, MADS/SYKE, Copernicus, BSH). These are
the fallback when the submodule is unreachable, and the recipe the
twin's CI runs to rebuild its blobs. Keep them in sync with how the
twin was produced.

Cluster outputs live **outside** the repo tree on NESH, at
`<work>/2025_fucus_dispersal_outputs/`. Every job script sets `output_root`
as a shell variable and passes it to papermill via `-p output_root
${output_root}`; there is no `$FUCUS_OUTPUT_ROOT` environment variable.
The papermill parameter is the single contract — visible in each notebook's
parameters cell. Never commit output data, and don't leak `output/` into
the repo directory.

**BSH H0 semantics.** See [docs/h0_semantics.md](docs/h0_semantics.md).

- Subset with `.sel()` / `.isel()`; keep loads lazy until needed.
- For CMEMS data, prefer `copernicusmarine.open_dataset` (or the
  existing `notebooks/002_download_stokes.py` for bulk pulls) with
  minimal arguments.

## Manuscript

The paper lives in `./paper/`, a submodule backed by the Overleaf
project at <https://git.overleaf.com/6a7b133843b2b231750cbbd0>. Access
needs the authors' Overleaf credentials, so `.gitmodules` marks it
`update = none` and ordinary clones skip it; authors opt in with
`git submodule update --init --checkout paper`.

**Humans write the prose; agents supply the facts.** An agent's job in
`paper/` is to keep the factual scaffolding true to the code — run
parameters, dataset provenance, method settings, counts, figure
inventory — expressed as terse keyword material a human then turns into
sentences. Do not draft narrative paragraphs, argue results, or write an
abstract, and never leave prose that asserts a number the pipeline has
not produced. Every fact carries a pointer to where it came from
(notebook, docs page, or job script) so the human writing around it can
check it.

**Pushing to `paper/` publishes to Overleaf**, where co-authors see the
change immediately. Commit inside the submodule only when asked, and
push only when explicitly told to.

## Conventions

### Terminology

- **beaching** (beached, beaching model): never "stranding".
- **connectivity matrix**: the row-normalised origin→target share of
  particle-time (028, 038). Never "emission fraction", "emission grid" or
  "transition matrix".
- **mean particle density** (km⁻²): the 026/026a/034/040 map quantity
  (code: `dilution`). Never "occupancy" in figures or prose.

### Code

**Be careful with generated or derived artifacts.** Some files (executed
notebooks under `notebooks_executed/`, derived geojsons, zarr stores)
are cached outputs, not hand-written source. Before editing them, check
how they were produced and whether changing the source is the right fix
instead.

**Trust derivations; let downstream raise.** Don't add a "plausibility
check" that re-reads the source to verify a value precomputed for
performance — that defeats the precompute. The error path catches
mismatches.

**Inline at the consumer.** Don't pre-allocate arrays that are sliced
once each. Move the draw, lookup, or computation into the loop body
where it's used — pre-allocation implies a shared contract that
doesn't exist.

**Notebook-local utilities.** Notebooks own their utilities. Four
tests gate any extraction:

1. **Default: notebooks own their utilities.** A shared module isn't
   forbidden, but the bar is really high. Three copies of a 12-line
   function isn't enough — the candidate must (a) clearly pass the
   idiom and one-concern tests below, and (b) be duplicated in enough
   places that copies actively drift or bug fixes touch N callsites.
   Cross-notebook duplication is the default state; standalone
   reading is worth that price.
2. **Idiom test before `def`-ing.** Would a reader recognize the body
   as an idiom faster than the call? `sorted(path.glob("*.zarr")) +
   xr.concat(...)` reads as itself; the call `load_trajectories(path)`
   is a layer of indirection over an idiom. ~12 lines of STRtree +
   NaN handling earn a name; 2–3 lines of xarray idioms don't. When
   in doubt, inline.
3. **One concern per function.** Don't bundle unrelated assignments
   under one name. If you're reaching for `attach_metadata`,
   `prepare_dataset`, `setup_*`, you're probably bundling — split
   into one function per real concern, or inline both.
4. **Don't mutate coords for presentation.** If labels only matter at
   plot time, set them at plot time (`FacetGrid.set_title`,
   `ax.set_xticklabels`). Mutating a possibly-dask-backed coord via
   `.values` + comprehension is eager and brittle, and the dataset
   doesn't need to know about your tick labels.

### Notebooks

See the **jupytext skill** (`.agents/skills/jupytext/SKILL.md`) for the full
workflow: creating, syncing, executing, and fixing notebooks.

**Naming.** 3-digit stage number with 10-step gaps for inserts
(`000_…`, `010_…`, `020_…`). Region/date/regime belong to the
parameters cell, not the filename.

**Execution from the repo root.** Always invoke papermill with
`--cwd notebooks/` so relative paths in the notebook (`../data/foo.shp`,
`../output/...`) resolve against the notebook's directory.

**Format.** New notebooks use `py:percent,md,ipynb` with the `.py` as the
source of truth (edit the `.py`, then `jupytext --sync`). The notebooks
that predate this and still have no `.py` twin are `000`, `020`,
`021`, `022` and `023`; they stay `md,ipynb` until
otherwise touched. Commit **every** paired form — for new notebooks that's `.py`,
`.md`, and the code-only `.ipynb`; never commit executed notebooks into
`notebooks/` (full sync/strip/execute workflow in the jupytext skill
linked above).
- Markdown cells for narrative; clean code cells for execution.
- Well-scoped cells — don't mix imports, parameters, and calculations.
- Every notebook must have one early parameters cell tagged `"parameters"`
  containing only primitive assignments (`int`, `float`, `str`, `bool`,
  `None`). All calculations, transformations, and derived values belong in
  subsequent cells. This keeps notebooks papermill-compatible for parameter
  sweeps.
- **Never write summary cells with prose that assumes results.** Summary cells
  must compute and print dynamically.
- Use xarray, pandas etc. _public_ API. Example: `ds.lon.isel(trajectory=0)`
  instead of `ds.lon.values[0, :]`.
- Prefer lazy `.where(mask)` on `(trajectory, obs)` arrays over eager
  subsetting when building per-scope views — fuses block-wise with the
  trajectory graph; eager fancy indexing doesn't.
- Dask client bootstrap: `Client(scheduler_file=os.environ["SCHEDULER_FILE"])`
  when the SLURM job scripts set it, else `Client(ip="0.0.0.0")`. Use a
  single RNG seed per notebook run (`np.random.default_rng(seed)`) and
  print it for reproducibility.
- After fixing bugs, rerun immediately without asking.

### Plotting

Default to vanilla matplotlib / xarray / cartopy. **Don't pass styling
kwargs that override defaults until a real need shows up.** Concretely:

- No `color=`, `facecolor=`, `edgecolor=` overrides. When categories
  must be distinguished, take colours from the default cycle
  (`plt.rcParams["axes.prop_cycle"].by_key()["color"]`) by index — never
  hardcode names like `"tab:green"` or `"lightgray"`.
- No `cmap=` overrides — use the default colormap.
- No `figsize=` or `dpi=` overrides — use the matplotlib defaults.
- No `cbar_kwargs={"shrink": ...}` / `{"aspect": ...}` or similar size
  knobs — let xarray/matplotlib place the colorbar.
- No `linewidth=`, `markersize=`, `linestyle=` overrides.
- Axis / colorbar labels: leave whatever xarray derives from
  `long_name` / `units` attributes. Only call `ax.set_title(...)` for
  context the data doesn't carry.
- Cartopy: `ax.add_feature(cfeature.LAND)` and
  `ax.add_feature(cfeature.COASTLINE)` with no styling kwargs. Use
  Natural Earth or OSM tiles when a basemap is needed.
- Prefer xarray's built-in plotting (`.plot`, `.plot.line`, `.plot.scatter`,
  faceting via `col=` / `row=` / `hue=`) over raw matplotlib.

One standing exception: the `025`–`041` figure notebooks save print-ready
figures at a fixed 180 mm page width and 300 dpi (039 at 600 dpi), because
those PNGs *are* the manuscript figures — see [docs/visualisations.md](docs/visualisations.md).

When a default genuinely doesn't read, prefer reshaping the data
(faceting, hue) before reaching for explicit styling. If you do override
a default, leave a one-line comment explaining why and document the
rationale in [docs/visualisations.md](docs/visualisations.md).

### Documentation

`docs/*.md` contains standalone documentation for the current state of the
code. Each doc should make sense on its own without referencing previous
implementations, changelogs, or development history. Explain design choices by
comparing alternatives and their trade-offs, not by narrating what changed.
Git history is the changelog; docs describe what *is*, not what *was*.

**Keep docs concise.** Lead with what the code does (file path + a
small table or a few-line code block), pair with a short *why* recap.
Default 50–150 lines per doc; hit 200+ only if the topic is genuinely
large. Cut alternatives narratives to "Considered X, rejected because
Y" one-liners. Front-matter docs that bloat past this drift fast and
bury the implementation pointer that matters.

`plans/*.md` describe intent before implementation. When a plan is
implemented: write a corresponding `docs/` file, move the plan to
`plans/done/`, and add a one-liner at the top pointing to the doc.
Agents get context by reading `docs/*.md` (what is) + open `plans/*.md`
(what's next).

Use markdown relative links when referencing other files in `plans/` and
`docs/`. Example: `[hex_aggregate_store.md](../plans/hex_aggregate_store.md)`
from a doc, `[seafloor-location-H0-semantics.md](seafloor-location-H0-semantics.md)`
within `plans/`.

## Attribution

All redistributed data carries per-dataset terms listed in
`ATTRIBUTION.md` at the repo root. When adding a new input, check its
licence first and extend `ATTRIBUTION.md` (and the data twin's copy) in
the same PR. Code licence (MIT) applies only to code, not to data;
`README.md` makes the distinction explicit.

**Keep `ATTRIBUTION.md` minimal.** One short block per dataset: source,
catalog/DOI URL, and the literal attribution string the licence
requires. ≤5 lines per dataset. Skip introductions, licence-name/URL/
text, derivative-works reasoning, species/column lists, contact emails
(unless contact *is* the authoritative attribution channel — BSH's
`opmod@bsh.de` is the one current exception). Detailed licence
reasoning belongs in `plans/`, not the front-matter file.
