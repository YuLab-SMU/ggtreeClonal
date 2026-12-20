#' Cumulative branch length from the root to every node
#'
#' Computes the cumulative branch length from the root to every node of a
#' tree. The result is independent of the unit of the branch lengths:
#' when branch lengths are in mutations it is the mutational load, when
#' they are in substitutions per site it is the divergence from the root,
#' and so on.
#'
#' @param x a `treedata` object, a `phylo` tree, a `ggtree` plot or a tree
#'   data frame with `node`, `parent` and `branch.length` columns.
#' @return a data frame with columns `node`, `parent`, `label`, `isTip`
#'   and `distance` (the root distance).
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' root_distance(tr)
root_distance <- function(x) {
    d <- .clonal_tree_data(x)
    if (!"branch.length" %in% names(d)) {
        stop("tree data does not contain `branch.length`; root distance needs branch lengths",
             call. = FALSE)
    }
    n <- nrow(d)
    parent_row <- match(d$parent, d$node)
    root <- is.na(parent_row) | d$parent == d$node
    if (!any(root)) {
        stop("no root node found in the tree data", call. = FALSE)
    }
    parent_row[root] <- NA_integer_
    if (anyNA(d$branch.length[!root])) {
        stop("`branch.length` contains missing values; root distance cannot be computed",
             call. = FALSE)
    }
    dist <- rep(NA_real_, n)
    dist[root] <- 0
    children <- split(which(!root), parent_row[!root])
    queue <- which(root)
    while (length(queue)) {
        cur <- queue[1L]
        queue <- queue[-1L]
        kids <- children[[as.character(cur)]]
        if (length(kids)) {
            dist[kids] <- dist[cur] + d$branch.length[kids]
            queue <- c(queue, kids)
        }
    }
    if (anyNA(dist)) {
        stop("could not compute root distances: the tree data has disconnected nodes or a cycle",
             call. = FALSE)
    }
    data.frame(node = d$node, parent = d$parent, label = d$label,
               isTip = d$isTip, distance = dist, stringsAsFactors = FALSE)
}
