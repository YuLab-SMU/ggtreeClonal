#' Annotate the root of a clonal lineage tree
#'
#' Draws a marker at the root node of a clonal lineage tree and, optionally,
#' a text label. When `node` is `NULL` and `label` is not `NULL`, a node
#' whose tree-data label equals `label` is preferred; when there is no such
#' node, the root node of the tree (`parent == node`, or a missing
#' `parent`) is used. When `label = NULL` no text is drawn and only the
#' marker is shown.
#'
#' @param label text label for the root node, default `"Root"`. When `node`
#'   is `NULL` it is also matched against the node labels of the tree data.
#'   `NULL` draws only the node marker.
#' @param node optional node number of the root. When supplied it takes
#'   precedence over `label`.
#' @param size size of the root marker.
#' @param label_args optional list of additional arguments passed to
#'   [ggplot2::geom_text()], merging over the defaults.
#' @param ... additional arguments passed to [ggplot2::geom_point()].
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' ggtree::ggtree(tr) + geom_clone_root()
#' ggtree::ggtree(tr) + geom_clone_root(label = NULL)
geom_clone_root <- function(label = "Root", node = NULL, size = 3,
                            label_args = list(), ...) {
    structure(list(label = label, node = node, size = size,
                   label_args = label_args, params = list(...)),
              class = "clone_root_layer")
}

#' @method ggplot_add clone_root_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_root_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_root() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!is.null(object$node)) {
        idx <- which(d$node == object$node)
        if (length(idx) != 1L) {
            stop("could not find a single node with node = ", object$node,
                 call. = FALSE)
        }
    } else if (!is.null(object$label)) {
        labels <- if ("label" %in% names(d)) {
            as.character(d$label)
        } else {
            rep(NA_character_, nrow(d))
        }
        idx <- which(!is.na(labels) & labels == object$label)
        if (!length(idx)) {
            idx <- which(is.na(d$parent) | d$parent == d$node)
        }
        if (length(idx) != 1L) {
            stop("could not identify a single node labelled `",
                 object$label, "` or a single root node; supply `node`",
                 call. = FALSE)
        }
    } else {
        idx <- which(is.na(d$parent) | d$parent == d$node)
        if (length(idx) != 1L) {
            stop("could not identify a single root node; supply `node`",
                 call. = FALSE)
        }
    }
    row <- d[idx, , drop = FALSE]
    pt <- object$params
    if (is.null(pt$shape)) pt$shape <- 21
    if (is.null(pt$fill)) pt$fill <- "grey85"
    if (is.null(pt$colour) && is.null(pt$color)) pt$colour <- "black"
    args <- c(list(data = row,
                   mapping = ggplot2::aes(x = .data$x, y = .data$y),
                   size = object$size, inherit.aes = FALSE), pt)
    plot <- plot + do.call(ggplot2::geom_point, args)
    if (!is.null(object$label)) {
        la <- list(data = row,
                   mapping = ggplot2::aes(x = .data$x, y = .data$y),
                   label = object$label, inherit.aes = FALSE,
                   vjust = -1.2)
        if (length(object$label_args)) {
            la <- utils::modifyList(la, object$label_args)
        }
        plot <- plot + do.call(ggplot2::geom_text, la)
    }
    plot
}
