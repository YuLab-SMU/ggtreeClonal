# ggtreeClonal

`ggtreeClonal` adds domain-neutral clonal-lineage annotation layers to the
`ggtree` grammar of graphics. All plotting functions return layers that are
added to a plot with `+`; generic primitives live in `ggtree`, and tree data
input and output live in `treeio` and `tidytree`.

The same functions apply to clonal lineage trees of any kind: single-cell
clone/CNV trees, lineage tracing and barcode clone trees, and immune
repertoire lineage trees. Clone identity, state, events and root labels are
just columns and values in the tree data, not domain-specific arguments.

## Example

```r
library(ggtree)
library(ggtreeClonal)
library(treeio)

# Example data shipped with the package: a two-tree table and a clone
# annotation table for the first tree (tips A-E).
trees <- treeio::read.treetable(
    system.file("extdata", "clonal_trees.tsv", package = "ggtreeClonal"))
annot <- read_clonal(
    system.file("extdata", "clonal_annotation.tsv", package = "ggtreeClonal"))

trees
annot

tree <- trees[["T1"]]
p <- ggtree(tree) %<+% annot

# Root, root distances and a per-tip metric
p + geom_clone_root()
p + geom_root_distance()
p + geom_tip_metric("abundance")
root_distance(tree)

# Clone abundance, highlights and clade labels
clone_size(p)
clone_size(p, weight = "abundance")
p + geom_clone_highlight(alpha = 0.2) + geom_clone_label(size = TRUE)
p + geom_clone_size()

# Branch events (the column may also be a list column)
p + geom_branch_event("event")

# Discrete state transitions: the state is needed on every node, so fill
# the internal nodes before calling ggtree::geom_transition().
d <- p$data
d$state[!d$isTip] <- "Old"
p_state <- p
p_state$data <- d
p_state + ggtree::geom_transition("state")
ggtree::transition_summary(p_state, "state")

# One plot with all layers
p +
    geom_clone_root() +
    geom_branch_event("event") +
    geom_clone_highlight(alpha = 0.2) +
    geom_clone_label(size = TRUE) +
    geom_root_distance() +
    geom_clone_size() +
    geom_tip_metric("abundance")

# Write and read annotation tables
out <- tempfile(fileext = ".tsv")
write_clonal(annot, out)
read_clonal(out)
```

## Transformed, bounded tip metrics with error bars

`geom_tip_metric()` can transform a per-tip column, fix the track's x range,
and add error whiskers. `transform` is one of `"identity"`, `"log10"`,
`"log2"` or `"sqrt"`; `limits` is passed to `geom_fruit(axis.params =
list(limits = ...))` and only sets the track's axis-break range, never the
tree x scale, so use it instead of `xlim()`/`scale_x_*()`. `error` accepts a
single standard-error column or a `c(lower, upper)` pair; the whiskers are
drawn as an extra `geom_errorbar` track. A `mapping` passed through `...`
(for example `aes(colour = grp)`) is merged with the base tip aesthetics.

```r
# Add per-tip error columns to the plot data used above
d <- p$data
labs <- d$label[d$isTip]
d$abundance_se <- ifelse(d$isTip, 0.05, NA_real_)
d$abundance_lo <- ifelse(d$isTip, d$abundance - 0.05, NA_real_)
d$abundance_hi <- ifelse(d$isTip, d$abundance + 0.05, NA_real_)
p_err <- p
p_err$data <- d

p_err + geom_tip_metric("abundance", transform = "log10", limits = c(0, 1))
p_err + geom_tip_metric("abundance", error = "abundance_se")
p_err + geom_tip_metric("abundance", error = c("abundance_lo", "abundance_hi"))
```

## Clone assignment and uncertainty

`geom_clone_assignment()` draws the clone identity of each tip as a coloured
bar beside the tree. Give it a per-tip `clone` column for `mode = "ml"`, or a
posterior probability table (a matrix with tip labels as rows and clones as
columns, a data.frame with a label column, or a named list of per-tip
vectors) for `mode = "stack"` or `mode = "both"`. `palette` maps clones to
colours consistently across tracks, and `chain` labels and colours chains
separately.

```r
# A generic clone column on the tree data
tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
q <- ggtree(tr)
labs <- c("a", "b", "c", "d")
q$data$clone <- ifelse(q$data$isTip,
                       c("C1", "C1", "C2", "C2")[match(q$data$label, labs)],
                       NA_character_)
q + geom_clone_assignment()

# Posterior uncertainty from a matrix (rows = tips, columns = clones)
post <- matrix(c(0.9, 0.8, 0.1, 0.2,
                 0.1, 0.2, 0.9, 0.8), nrow = 4,
               dimnames = list(labs, c("C1", "C2")))
q + geom_clone_assignment(mode = "stack", posterior = post)
q + geom_clone_assignment(mode = "both", posterior = post,
                          palette = c(C1 = "#E69F00", C2 = "#56B4E9"))
```

## Multiple modalities on one tree

`geom_clone_multiome()` draws several tip-aligned tracks from one annotation
table whose first column holds tip labels. Numeric columns become bars (via
`geom_col()`); character, factor and logical columns become points at a
constant x with the modality value mapped to colour and fill. `columns`
selects which modalities to draw and fixes their stacking order; `palette`
colours them (a single colour gives a numeric gradient, a named vector maps
discrete values); `label_columns` adds a text label beside its track. Tracks
stack outward with a fixed offset step and also work on circular layouts.
Only the supplied table is consumed — no single-cell object parsing,
differential expression or VDJ clustering is performed.

```r
tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
q <- ggtree(tr)
ann <- data.frame(label = c("a", "b", "c", "d"),
                  score = c(0.1, 0.4, 0.6, 0.9),
                  state = c("S1", "S1", "S2", "S2"),
                  stringsAsFactors = FALSE)
q + geom_clone_multiome(ann)
q + geom_clone_multiome(ann, columns = "score")
q + geom_clone_multiome(ann,
                        palette = list(score = "#E69F00",
                                       state = c(S1 = "grey50", S2 = "black")),
                        label_columns = "score")
qc <- ggtree(tr, layout = "circular")
qc + geom_clone_multiome(ann)
```

## Clone prevalence over time

`geom_clone_prevalence()` draws the prevalence (or cancer cell fraction, CCF)
of each clone over time as a tip-aligned track, a tree-aware alternative to a
fishplot: time is encoded inside each tip's own track and the clone origin is
the tree node of that clone. The input is a long table with `clone`,
`timepoint` and `prev` columns; each clone's series is replicated to all of its
tips. `geom` selects `"stack"` (a bar per tip with timepoints stacked via
`position_stackx()`), `"line"` (a line connecting a tip's timepoints) or
`"area"` (the filled version). `facet = TRUE` instead draws one bar per
timepoint in separate stacked tracks. `palette` maps clones to colours, and
optional `lower`/`upper` columns are drawn as two bounding lines (a filled
ribbon does not build inside `geom_fruit()`). Only supplied prevalence values
are drawn — no CCF estimation or timepoint interpolation.

Two limits follow from `ggtreeExtra` and are worth knowing before choosing a
`geom`. A line or area track cannot be offset, so it is drawn from the left
edge of the tree and cannot be pushed beside the tips (the layer warns about
this); use `"stack"` or `facet = TRUE` when the track has to sit beside the
tips. With `facet = TRUE` every timepoint is its own track and each track is
normalised on its own, so bar lengths compare within a timepoint but not
across timepoints — read the panels as shapes over time.

```r
tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
q <- ggtree(tr)
q$data$clone <- ifelse(q$data$isTip,
                       c("C1", "C1", "C2", "C2")[
                           match(q$data$label, letters[1:4])],
                       NA_character_)
long <- data.frame(clone = rep(c("C1", "C2"), each = 3),
                   timepoint = rep(c(0, 1, 2), 2),
                   prev = c(0.1, 0.4, 0.7, 0.3, 0.6, 0.9))
q + geom_clone_prevalence(long)                  # stacked bar
q + geom_clone_prevalence(long, facet = TRUE)    # one bar per timepoint
q + geom_clone_prevalence(long, geom = "line",
                          palette = c(C1 = "#E69F00", C2 = "#56B4E9"))
# line and area tracks cannot be offset by ggtreeExtra, so they are drawn from
# the left edge of the tree and warn; they remain useful as overlays
suppressWarnings(q + geom_clone_prevalence(long, geom = "area"))
```

Figure: clone prevalence over time shown as tracks aligned to the tips of a
clonal lineage tree.

## Events beside the tips

`geom_tip_event()` overlays treatment, sampling, CNV or any other event on the
tip labels. Each `(label, time, event)` row becomes a point at that position on
the tip's track, coloured and shaped by the event type. `track = "below"` (the
default) places the band at the positive fruit offset beside the tips;
`track = "above"` places it at the negative offset on the other side. `palette`
maps event types to colours, `label_event = TRUE` adds the event text, and a
`geom` argument passed through `...` overrides the default point geom. Numeric
and Date positions are both accepted; use `offset` rather than `xlim()` to
move the track.

```r
ev <- data.frame(label = c("a", "b", "c", "d", "a"),
                 time = c(0, 1, 2, 3, 2),
                 event = c("treatment", "sampling", "cnv",
                           "sampling", "treatment"))
q + geom_tip_event(ev)
q + geom_tip_event(ev, track = "above")
q + geom_tip_event(ev, label_event = TRUE)
q + geom_tip_event(ev,
                   palette = c(treatment = "#E69F00",
                               sampling = "#56B4E9", cnv = "#009E73"))
```

Figure: event types aligned to the tips of a clonal lineage tree.

## Ancestral-state uncertainty at internal nodes

`geom_state_uncertainty()` draws a posterior pie at every internal node from
a wide probability table supplied by the caller (node number in the first
column, one probability column per state). Each row is normalised to sum to
one and rows whose node is not on the tree are ignored. `palette` maps state
names to colours and `width`/`height` size the insets. The function does not
reconstruct ancestral states itself: it only displays probabilities computed
elsewhere.

```r
tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
q <- ggtree(tr)
inner <- data.frame(node = c(5, 6, 7),
                    stateA = c(0.7, 0.4, 0.9),
                    stateB = c(0.3, 0.6, 0.1))
q + geom_state_uncertainty(inner)
q + geom_state_uncertainty(inner, width = 0.12, height = 0.12,
                           palette = c(stateA = "#E69F00",
                                       stateB = "#56B4E9"))
```

## Clones shared across groups or patients

`clone_shared()` counts, for every clone, how many distinct values of a
group column (patient, disease, sample, ...) it occurs in among the tips;
tips with a missing clone or group value are skipped. `geom_clone_shared()`
draws a tip-aligned bar for every tip, colouring tips whose clone occurs in
at least `min_groups` groups and greying the rest. A named `palette` colours
the shared clones; `label` adds the clone id beside each shared tip,
`connect` links tips of the same shared clone across groups, and `matrix`
attaches a clone-by-group presence/absence matrix to the plot as
`attr(p, "shared_matrix")`. Only the supplied labels are consumed; no
clustering or sequence-similarity computation is performed.

```r
# Two patients/diseases: a clone seen in both is highlighted
tr <- ape::read.tree(text = "(((a:1,b:1):1,(c:1,d:1):1):1,(e:1,f:1):1);")
q <- ggtree(tr)
labs <- c("a", "b", "c", "d", "e", "f")
idx <- match(q$data$label, labs)
q$data$clone <- ifelse(q$data$isTip,
                       c("C1", "C1", "C1", "C2", "C3", "C3")[idx],
                       NA_character_)
q$data$group <- ifelse(q$data$isTip,
                       c("P1", "P2", "P3", "P1", "P1", "P2")[idx],
                       NA_character_)
clone_shared(q)
q + geom_clone_shared(palette = c(C1 = "#E69F00", C3 = "#56B4E9"),
                      connect = TRUE)
q2 <- q + geom_clone_shared(matrix = TRUE)
attr(q2, "shared_matrix")
```

## A common tip order for tracks and annotations

`tip_order()` returns the tip labels of a plot in ascending `y` order.
`align_tip_tracks()` reorders the data of existing fruit tracks (and an
optional list of annotation tables) to a shared order, given explicitly via
`order` or derived from a tree-data column with `order_by`. Only row order
changes: tree `y` coordinates are never touched, so the tracks still line up
with the same tips. Labels absent from `order` stay at the end and no row is
dropped.

```r
d <- q$data
d$score <- ifelse(d$isTip,
                  c(6, 5, 4, 3, 2, 1)[match(d$label, labs)], NA_real_)
q_track <- q
q_track$data <- d
q_track <- q_track + geom_tip_metric("score")

tip_order(q_track)
aligned <- align_tip_tracks(q_track, order_by = "score",
                            annotations = list(data.frame(
                                label = labs, score = 1:6)))
aligned$annotations[[1]]
```

## Tuning the layers

A few arguments apply across the layers. The example below builds a small
self-contained plot to show them.

```r
tt <- ape::read.tree(text = "(((a:1,b:1):1,(c:1,d:1):1):1,(e:1,f:1):1);")
pt <- ggtree(tt)
labs <- c("a", "b", "c", "d", "e", "f")
idx <- match(pt$data$label, labs)
pt$data$clone <- ifelse(pt$data$isTip,
                        c("C1", "C1", "C1", "C2", "C3", "C3")[idx],
                        NA_character_)
pt$data$group <- ifelse(pt$data$isTip,
                        c("P1", "P2", "P3", "P1", "P1", "P2")[idx],
                        NA_character_)
pt$data$event <- NA_character_
pt$data$event[which(!pt$data$isTip)[1:2]] <- c("mut-A", "mut-B")

prev <- data.frame(clone = rep(c("C1", "C2", "C3"), each = 2),
                   timepoint = rep(c(0, 1), 3),
                   prev = c(0.5, 0.8, 0.3, 0.2, 0.2, 0.1))
ev <- data.frame(label = labs, time = seq_along(labs),
                 event = rep(c("diagnosis", "relapse"), 3))

# `nudge` moves the event labels only, never the points. In a circular layout
# the arc length between two angles shrinks with the radius, so labels on deep
# nodes crowd near the centre; nudging pushes them outwards.
pt + geom_branch_event("event", nudge = 0.12)
ptc <- ggtree(tt, layout = "circular")
ptc$data$event <- pt$data$event
ptc + geom_branch_event("event", nudge = 0.15)

# legend titles are set by the layer and can be overridden with `name`
pt + geom_clone_shared(clone = "clone", groups = "group",
                       name = "Shared clone")
pt + geom_clone_assignment(name = "Assignment")
pt + geom_clone_prevalence(prev, name = "Prevalence")
pt + geom_tip_event(ev, name = "Sampling")

# an explicit palette gives that layer its own scale (via ggnewscale), so two
# layers that colour different clone sets do not overwrite each other
pt + geom_clone_shared(clone = "clone", groups = "group",
                       palette = c(C1 = "#8C6BB1"), name = "Shared clone") +
    geom_clone_prevalence(prev, facet = TRUE,
                          palette = c(C1 = "#41B6C4", C2 = "#FDAE6B"),
                          name = "Prevalence")
```

`geom_tip_metric(limits = )` restricts the track's pseudo axis only; it never
changes the tree coordinates. Do not use `xlim()` or `scale_x_*()` for this,
because those act on the shared x scale of the whole plot.

## Layers and helpers

- `geom_clone_root()` marks the root of a clonal lineage tree, labelling it
  `"Root"` by default. A node whose tree-data label equals the `label`
  argument is preferred; otherwise the tree root is used. Pass another label,
  such as `"Founder"` (lineage tracing) or `"Germline"` (immune repertoires),
  to annotate that node instead.
- `root_distance()` computes the cumulative branch length from the root to
  every node. Branch lengths are unit-agnostic: mutations, substitutions per
  site or time units all work.
- `geom_root_distance()` adds a layer alongside the tree tips (drawn with
  `ggtreeExtra::geom_fruit()`) showing the root distance of every tip. A
  tree-data column can be used instead with `column`.
- `geom_tip_metric()` adds a layer alongside the tree tips (via
  `ggtreeExtra::geom_fruit()`) for any numeric per-tip column.
- `geom_clone_multiome()` draws several numeric/discrete per-tip tracks from
  one annotation table, stacked beside the tree.
- `geom_clone_prevalence()` draws clone prevalence/CCF over time as tip-aligned
  tracks (a tree-aware alternative to a fishplot); `geom_tip_event()` overlays
  treatment/sampling/CNV events beside the tips.
- `geom_state_uncertainty()` draws ancestral-state posterior pies at internal
  nodes from caller-supplied probabilities.
- `geom_branch_event()` marks and labels events (for example mutations or
  CNVs) at branch midpoints from a tree-data column, which may be a list
  column.
- `geom_clone_highlight()` highlights the clade of every clone.
- `geom_clone_label()` labels the clade of every clone, optionally with the
  clone size.
- `clone_shared()` tabulates clones shared across distinct groups;
  `geom_clone_shared()` highlights them and can link and tabulate their
  cross-group occurrence.
- `tip_order()` and `align_tip_tracks()` give fruit tracks and annotation
  tables one common tip order.
- `clone_size()` counts tips per clone (or sums a per-tip abundance column).
- `geom_clone_size()` adds a layer alongside the tree tips (via
  `ggtreeExtra::geom_fruit()`) showing the abundance of each tip's clone.
- These tip-aligned layers do not use facets and work with rectangular and
  circular tree layouts (`ggtree(tr, layout = "circular")`).
- `read_clonal()` and `write_clonal()` read and write clone annotation tables.

Discrete state transitions along branches (for example cell types, CNV states
or isotypes) are drawn with `ggtree::geom_transition()` and summarised with
`ggtree::transition_summary()`. Immune-repertoire terms such as `"Germline"`
and `isotype` are only root labels and column values passed to the same
generic functions; there is no immune-specific API.

## Install

```r
# install ggtree (>= 4.5.2.009), ggtreeExtra, ggnewscale and treeio
# (>= 1.39.1.007) from Bioconductor first
BiocManager::install(c("ggtree", "ggtreeExtra", "ggnewscale", "treeio"))
remotes::install_github("YuLab-SMU/ggtreeClonal")
```
