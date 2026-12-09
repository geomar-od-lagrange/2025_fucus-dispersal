> Implemented 2026-12-07 — [docs/visualisations.md](../../docs/visualisations.md) "Occupancy (026, 026a, 034)"; no figure text changed, no reruns.

# Occupancy: name and definition of the released-normalised maps

Authors 2026-12-07 (final), following
[dilution_label.md](dilution_label.md):

A. In the definition "probability that a released particle, observed at a
   random moment of its first `T` days, is afloat in that km²", "afloat"
   becomes "adrift (not stranded)". Only this definition; 029's afloat
   table and stranded/afloat counts keep "afloat".
B. The map family of 026, 026a and 034 (released-normalised) is called
   **occupancy** in user-visible text: paper captions, FACTS, docs prose.
   The code name `dilution` stays (parameter, column, `dilution_floor`,
   `dilution_top`, `dilution_min_water_fraction`, CSV columns, filenames,
   LaTeX labels); docs/visualisations.md says so once. 025 and 026b keep
   their own `dilution (% per km² water)` — share of present weight per km²,
   a different quantity, not in the paper — and its name.

## Steps

1. Notebooks 026, 026a, 034 (`.py`, then `jupytext --sync`): definition
   wording (A); comments/markdown that name the released-normalised maps
   say "occupancy" where they mean the quantity, keeping code names in
   backticks. No figure text says "dilution" (colourbar label is the
   occupancy term, titles name regime/weighting/horizon), so **no reruns**.
2. docs/visualisations.md: "Occupancy (026, 026a, 034)" section with the
   code-name note; 025/026b "dilution" kept and kept distinct; overview
   table, 026/026a/034 sections, exports. docs/job_scripts.md only lists
   filenames (unchanged). AGENTS.md stage line for 025/026.
3. plans/analysis_wrapup.md: current-state pointers only; dated decision
   records stay. plans/done/dilution_label.md: definition wording (A) and
   the doc-section pointer.
4. paper/main.tex: captions "Dilution …" → "Occupancy …", "every dilution
   figure" → "every occupancy figure"; FACTS name the quantity occupancy
   (code `dilution`) and use "adrift (not stranded)"; doc-section pointers.
   Build, commit in paper/, bump gitlink.
