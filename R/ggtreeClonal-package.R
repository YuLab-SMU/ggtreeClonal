#' ggtreeClonal: visualize clonal lineage trees with ggtree
#'
#' `ggtreeClonal` adds domain-neutral clonal-lineage annotation layers to
#' `ggtree`. Layers drawn on the tree annotate the clone root
#' ([geom_clone_root()]), root-to-node distances ([root_distance()],
#' [geom_root_distance()]), branch events ([geom_branch_event()]) and
#' discrete state transitions ([ggtree::geom_transition()]).
#' [geom_clone_highlight()] and [geom_clone_label()] highlight and label
#' the clade of every clone. Layers drawn beside the tips annotate clone
#' size ([geom_clone_size()]), clone assignment and its posterior
#' uncertainty ([geom_clone_assignment()]), clones shared across groups
#' ([geom_clone_shared()]), several modalities at once
#' ([geom_clone_multiome()]), any numeric tip metric
#' ([geom_tip_metric()]), clone prevalence over time
#' ([geom_clone_prevalence()]) and tip-level events ([geom_tip_event()]);
#' [geom_state_uncertainty()] draws ancestral-state posteriors at internal
#' nodes. [tip_order()] and [align_tip_tracks()] give tracks and
#' annotations a common tip order, and [read_clonal()] / [write_clonal()]
#' read and write clone annotation tables.
#'
#' The package applies to clonal lineage trees in general, such as lineage
#' tracing, single-cell clone phylogenies and clonal evolution; immune
#' repertoire lineage trees are one application among others. The generic
#' plotting primitives live in `ggtree`; tree data input and output live in
#' `treeio` and `tidytree`.
#'
#' @keywords internal
"_PACKAGE"
#'
#' @importFrom rlang .data
NULL
