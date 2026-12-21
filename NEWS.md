# ggtreeClonal 0.99.0.001

+ synchronize the README, vignette and book chapter with the current API: document `nudge`, `name`, per-layer palettes and the prevalence track limits, and add the missing layers to the chapter (2026-12-21, Mon)

# ggtreeClonal 0.99.0

+ version reset to 0.99.0 for the Bioconductor submission and the R dependency follows the current release; `SingleCell` added to biocViews (2026-12-21, Mon)
+ legend titles no longer leak internal column names: `geom_clone_shared()`, `geom_clone_assignment()`, `geom_clone_prevalence()` and `geom_tip_event()` set the title themselves (and accept a `name` argument) (2026-12-21, Mon)
+ layers that map fill/colour now start their own scale layer with `ggnewscale` when one already exists, so combining two such layers no longer draws the second one's values in the fallback grey (2026-12-21, Mon)
+ `geom_clone_prevalence()` documents that `geom = "line"`/`"area"` cannot be offset by `ggtreeExtra` and that faceted tracks are normalised per timepoint; a pseudo axis on a line/area track now warns and drops the axis instead of failing at draw time (2026-12-21, Mon)
+ audit fixes: layers no longer abort when a column holds no drawable values — `geom_clone_size()`, `geom_tip_metric()`, `geom_root_distance()` and `geom_clone_multiome()` now warn and skip instead of failing inside `ggtreeExtra::geom_fruit()` on an all-`NA` column, and tips without a value are dropped from the layer data so ggplot no longer warns about removed rows (2026-12-20, Sun)
+ `geom_clone_highlight()` no longer leaks `clone.x`/`clone.y` into the legend: the layer data uses an internal column name and the legend title is the clone column name (or the new `name` argument) (2026-12-20, Sun)
+ tip layers now work when the tree data already has a `value` column, which `ggtreeExtra::geom_fruit()` rejects as a name clash (2026-12-20, Sun)
+ `geom_clone_prevalence()` renames its `panel` argument to `track`, which matches what it does (split rows into separate tip-aligned tracks) and no longer reads like a ggplot2 facet (2026-12-20, Sun)
+ `geom_branch_event()` gains `nudge`, which shifts the event labels by a fraction of the x range so that labels on deep nodes can be moved outwards in circular layouts, where the arc length between two angles shrinks with the radius; the points stay on the branches (2026-12-20, Sun)
+ missing-column errors are now produced by one helper, so every layer reports `column \`x\` was not found in <the tree data|`data`>` with singular/plural agreement (2026-12-20, Sun)
+ the Description and the package-level documentation now describe all exported functions (2026-12-20, Sun)

+ `geom_clone_prevalence()` draws clone prevalence/CCF over time as tip-aligned tracks (a tree-aware alternative to fishplot); `geom_tip_event()` overlays treatment/sampling/CNV events beside the tips (2026-12-20, Sun)

+ `geom_clone_multiome()` draws multiple numeric/discrete per-tip tracks from a single annotation table; `geom_state_uncertainty()` draws ancestral-state posterior pies at internal nodes from caller-supplied probabilities (2026-12-20, Sun)

+ `clone_shared()` and `geom_clone_shared()` visualise clones shared across groups/patients; `tip_order()` and `align_tip_tracks()` provide a shared tip order for annotations and fruit layers (2026-12-20, Sun)

+ `geom_tip_metric()` gains `transform`, `limits`, `error` and mergeable aesthetic mappings; new `geom_clone_assignment()` visualises clone identity and posterior uncertainty as tip-aligned layers (2026-12-20, Sun)

+ `geom_root_distance()`, `geom_clone_size()` and `geom_tip_metric()` now draw tip-aligned layers with `ggtreeExtra::geom_fruit()` (no facet; rectangular and circular layouts supported) instead of `facet_plot()`; the functions were renamed from `facet_*()` (2026-12-20, Sun)

+ fix examples that used `%<+%` without attaching ggtree and drop the unused `grid` import (2026-12-20, Sun)

+ add scenario tests for single-cell CNV clone trees, lineage tracing and immune repertoires (as generic column values), ship example tree/annotation tables, and rewrite README/vignette around the generic workflow (2026-12-20, Sun)

+ generalize the API to domain-neutral names (`geom_clone_root()`, `root_distance()`, `facet_root_distance()`, `geom_branch_event()`), add `facet_tip_metric()`, `geom_clone_highlight()`, `geom_clone_label()`, and use `ggtree::geom_transition()` for discrete state transitions (2026-12-20, Sun)

+ `read_clonal()` and `write_clonal()` read and write clone annotation tables (TSV/CSV) using base R with no new dependencies (2026-12-20, Sun)

+ initial package: germline root annotation, somatic hypermutation load,
  mutation sites, isotype transitions, and clone-size layers for clonal
  lineage trees (2026-12-20, Sun)
