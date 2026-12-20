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

## Add a horizontal bar panel aligned with the tree tips. `data` has a
## `label` column and the metric column `value`.
.facet_tip_panel <- function(plot, panel, data, value, geom, params) {
    args <- params
    if (is.null(args$orientation) && .is_col_geom(geom)) {
        args$orientation <- "y"
    }
    if (is.null(args$width) && .is_col_geom(geom)) {
        args$width <- 0.8
    }
    mapping <- ggplot2::aes(x = !!rlang::sym(value))
    do.call(ggtree::facet_plot,
            c(list(p = plot, panel = panel, data = data,
                   geom = geom, mapping = mapping, align = "y"),
              args))
}

## Collapse the elements of one list-column entry into a single string.
.collapse_event <- function(x) {
    if (is.null(x) || !length(x)) {
        return("")
    }
    x <- x[!is.na(x)]
    if (!length(x)) {
        return("")
    }
    x <- as.character(x)
    x <- x[nzchar(x)]
    if (!length(x)) {
        return("")
    }
    paste(x, collapse = "; ")
}

## Path from a node up to the root (node itself first). The root is a node
## whose parent is missing or equals the node itself.
.ancestor_path <- function(node, parent_map) {
    path <- node
    cur <- node
    repeat {
        p <- parent_map[[as.character(cur)]]
        if (is.null(p) || is.na(p) || p == cur) {
            break
        }
        path <- c(path, p)
        cur <- p
        if (length(path) > length(parent_map) + 1L) {
            stop("could not find the MRCA: the tree data contains a cycle",
                 call. = FALSE)
        }
    }
    path
}

## MRCA of a set of nodes, using only the node/parent columns.
.mrca <- function(nodes, tree_data) {
    nodes <- unique(nodes[!is.na(nodes)])
    if (!length(nodes)) {
        return(NA)
    }
    parent_map <- stats::setNames(tree_data$parent, tree_data$node)
    paths <- lapply(nodes, .ancestor_path, parent_map = parent_map)
    for (cand in paths[[1L]]) {
        if (all(vapply(paths, function(p) any(p == cand), logical(1)))) {
            return(cand)
        }
    }
    NA
}

## One row per clone with its MRCA node and number of tips.
.clone_mrca_table <- function(d, clone) {
    if (!clone %in% names(d)) {
        stop("column `", clone, "` was not found in the tree data",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (anyNA(tips[[clone]])) {
        tips <- tips[!is.na(tips[[clone]]), , drop = FALSE]
    }
    if (!nrow(tips)) {
        return(data.frame(clone = character(0), node = numeric(0),
                          size = integer(0), stringsAsFactors = FALSE))
    }
    keys <- as.character(tips[[clone]])
    clones <- unique(keys)
    nodes <- vapply(clones, function(cl) {
        nd <- .mrca(tips$node[keys == cl], d)
        if (is.na(nd)) NA_real_ else as.numeric(nd)
    }, numeric(1))
    sizes <- vapply(clones, function(cl) sum(keys == cl), integer(1))
    data.frame(clone = clones, node = nodes, size = sizes,
               stringsAsFactors = FALSE)
}
