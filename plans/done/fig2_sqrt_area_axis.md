# Fig 2: √area primary axis, area on a secondary axis

Implemented: [docs/visualisations.md](../../docs/visualisations.md) "Notebook 035" (two panels; √area primary, area on a secondary axis in 10³ km²).

Author decision 2026-12-07. Scope: 035 `layout = "regimes"` only (paper Fig 2,
season ALL). The `seasons` layout is a separate code branch and stays as is.

## Change

- Drop panel (c). Two stacked panels: (a) stranded % (unchanged), (b) √area
  holding `q` (km) — lines and interannual bands drawn in √area
  (`length_km`, `length_km_year_{min,max}`) on the left axis.
- Area on a right-hand `ax.secondary_yaxis("right", functions=(fwd, inv))`
  with `fwd(L) = L² / 1000` (10³ km²) and `inv(A) = √(1000 · max(A, 0))`
  (clip: the inverse must not see a negative area at the axis origin).
- Area ticks at multiples of 50 · 10³ km² up to the axis top; on the square
  scale they crowd towards the top, so walk them upward from 0 and drop any
  tick closer than ~1.2 tick-label heights (in √area units, from the panel's
  drawn height after a `fig.canvas.draw()`) to the last kept one.
- Page height 2/3 of the 180 mm square (two panels instead of three).
- Panel letters (a)/(b), one legend in (a), default colours: unchanged.

## Follow-through

- 035 .py → sync .md/.ipynb; markdown cells describing three panels.
- docs/visualisations.md 035 section: two panels, the secondary-axis
  override and the 10³ km² unit choice; table line 30 summary.
- job script comment (mentions "its square root" — still true).
- Rerun `035 regimes ALL`; seasons not rerun (code path untouched).
- paper: copy PNG, `% Source:` line, FACTS lines, caption panel contents;
  `\todo{}` at any printed reference to panel (c).
