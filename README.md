# ggtreeClonal

`ggtreeClonal` adds clonal-lineage annotation layers to the `ggtree` grammar
of graphics. All plotting functions return layers that are added to a plot
with `+`; generic primitives live in `ggtree`, and tree data input and output
live in `treeio` and `tidytree`.

## Example

```r
library(ggtree)
library(ggtreeClonal)

tr <- ape::read.tree(text = "(((A:2,B:3):1,C:2):1,(D:2,E:3):1);")
meta <- data.frame(
    label = tr$tip.label,
    clone = c("clonotype_1", "clonotype_1", "clonotype_2",
              "clonotype_3", "clonotype_3")
)

p <- ggtree(tr) %<+% meta +
    geom_germline()

p + facet_shm() + facet_clone_size()
```

## Layers and helpers

- `geom_germline()` marks the germline root of a clonal lineage tree,
  labelling it `"Germline"` by default. A node labelled `"Germline"` is used
  when present; otherwise the root node is used.
- `shm_load()` computes somatic hypermutation load as the cumulative branch
  length from the germline root to every node. Branch lengths are expected
  in mutation units.
- `facet_shm()` adds a horizontal bar panel aligned with the tree tips showing
  the SHM load of every tip.
- `geom_mutation_site()` marks and labels mutation sites at branch midpoints
  from a tree-data column.
- `geom_isotype()` draws arrows along branches where a discrete state such as
  an immunoglobulin isotype changes between parent and child.
- `clone_size()` counts tips per clone (or sums a per-tip abundance column).
- `facet_clone_size()` adds a horizontal bar panel aligned with the tree tips
  showing the abundance of each tip's clone.

## Install

```r
# install ggtree and treeio from Bioconductor first
BiocManager::install(c("ggtree", "treeio"))
remotes::install_github("YuLab-SMU/ggtreeClonal")
```
