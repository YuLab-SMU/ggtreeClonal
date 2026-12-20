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
- `geom_branch_event()` marks and labels events (for example mutations or
  CNVs) at branch midpoints from a tree-data column, which may be a list
  column.
- `geom_clone_highlight()` highlights the clade of every clone.
- `geom_clone_label()` labels the clade of every clone, optionally with the
  clone size.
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
# install ggtree (>= 4.5.2.009) and treeio (>= 1.39.1.007) from Bioconductor first
BiocManager::install(c("ggtree", "treeio"))
remotes::install_github("YuLab-SMU/ggtreeClonal")
```
