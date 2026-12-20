## internal helpers ---------------------------------------------------------

.clonal_tree_data <- function(x) {
    if (inherits(x, "treedata")) {
        d <- as.data.frame(treeio::as_tibble(x))
    } else if (is.data.frame(x)) {
        d <- as.data.frame(x)
    } else if (inherits(x, "ggtree") || inherits(x, "ggplot")) {
        d <- x$data
        if (!is.data.frame(d)) {
            stop("`x` does not contain a tree data frame", call. = FALSE)
        }
        d <- as.data.frame(d)
    } else if (inherits(x, "phylo")) {
        d <- as.data.frame(treeio::as_tibble(x))
    } else {
        stop("`x` should be a treedata object, a phylo tree, a ggtree plot or a tree data frame",
             call. = FALSE)
    }
    if (is.null(d$node) || is.null(d$parent)) {
        stop("tree data should contain `node` and `parent` columns",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    if (!"label" %in% names(d)) {
        for (nm in c("label.x", "label.y")) {
            if (nm %in% names(d)) {
                d$label <- d[[nm]]
                break
            }
        }
    }
    d
}

.is_col_geom <- function(geom) {
    identical(geom, ggplot2::geom_col) || identical(geom, ggplot2::geom_bar)
}
