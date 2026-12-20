#' Annotate the germline root of a clonal lineage tree
#'
#' Draws a marker at the germline node and, optionally, a text label. By
#' default a node labelled `"Germline"` is used, and when there is none the
#' root node of the tree is used.
#'
#' @param label text label for the germline node; `NULL` draws only the
#'   node marker.
#' @param node optional node number of the germline.
#' @param size size of the germline marker.
#' @param label_args optional list of additional arguments passed to
#'   [ggplot2::geom_text()].
#' @param ... additional arguments passed to [ggplot2::geom_point()].
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' ggtree::ggtree(tr) + geom_germline()
geom_germline <- function(label = "Germline", node = NULL, size = 3,
                          label_args = list(), ...) {
    structure(list(label = label, node = node, size = size,
                   label_args = label_args, params = list(...)),
              class = "germline_layer")
}

#' @method ggplot_add germline_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.germline_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_germline() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!is.null(object$node)) {
        idx <- which(d$node == object$node)
    } else {
        idx <- which(!is.na(d$label) & as.character(d$label) == "Germline")
        if (!length(idx)) {
            idx <- which(is.na(d$parent) | d$parent == d$node)
        }
    }
    if (length(idx) != 1L) {
        stop("could not identify a single germline node; supply `node`",
             call. = FALSE)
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
        la <- c(list(data = row,
                     mapping = ggplot2::aes(x = .data$x, y = .data$y),
                     label = object$label, inherit.aes = FALSE,
                     vjust = -1.2),
                object$label_args)
        plot <- plot + do.call(ggplot2::geom_text, la)
    }
    plot
}
