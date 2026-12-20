# ggtreeClonal

`ggtreeClonal` adds domain-neutral clonal-lineage annotation layers to the
`ggtree` grammar of graphics. All plotting functions return layers that are
added to a plot with `+`; generic primitives live in `ggtree`, and tree data
input and output live in `treeio` and `tidytree`.

## Example

```r
library(ggtree)
library(ggtreeClonal)

tr <- ape::read.tree(text = "(((A:2,B:3):1,C:2):1,(D:2,E:3):1);")
meta <- data.frame(
    label = tr$tip.label,
    clone = c("clone_1", "clone_1", "clone_2", "clone_3", "clone_3"),
    score = c(0.1, 0.4, 0.7, 0.2, 0.9)
)

p <- ggtree(tr) %<+% meta +
    geom_clone_root()

p + facet_root_distance() + facet_clone_size() + facet_tip_metric("score")
```

## Layers and helpers

- `geom_clone_root()` marks the root of a clonal lineage tree, labelling it
  `"Root"` by default. A node whose tree-data label equals the `label`
  argument is preferred; otherwise the tree root is used.
- `root_distance()` computes the cumulative branch length from the root to
  every node. Branch lengths are unit-agnostic.
- `facet_root_distance()` adds a horizontal bar panel aligned with the tree
  tips showing the root distance of every tip.
- `facet_tip_metric()` adds a horizontal bar panel aligned with the tree tips
  for any numeric per-tip column.
- `geom_branch_event()` marks and labels events (for example mutations or
  CNVs) at branch midpoints from a tree-data column, which may be a list
  column.
- `geom_clone_highlight()` highlights the clade of every clone.
- `geom_clone_label()` labels the clade of every clone, optionally with the
  clone size.
- `clone_size()` counts tips per clone (or sums a per-tip abundance column).
- `facet_clone_size()` adds a horizontal bar panel aligned with the tree tips
  showing the abundance of each tip's clone.
- `read_clonal()` and `write_clonal()` read and write clone annotation tables.

Discrete state transitions along branches (for example cell types or states)
are drawn with `ggtree::geom_transition()` and summarised with
`ggtree::transition_summary()`.

## Install

```r
# install ggtree and treeio from Bioconductor first
BiocManager::install(c("ggtree", "treeio"))
remotes::install_github("YuLab-SMU/ggtreeClonal")
```
