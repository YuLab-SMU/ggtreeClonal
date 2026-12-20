#' Tip metric layer drawn alongside the tree tips
#'
#' Adds a layer drawn beside the tree tips with
#' [ggtreeExtra::geom_fruit()] showing an arbitrary numeric per-tip column
#' of the tree data. The layer is not a facet, so it works with
#' rectangular, circular and other tree layouts.
#'
#' @param column name of a numeric column in the tree data.
#' @param geom geometric function used to draw the layer; defaults to
#'   [ggplot2::geom_col()]. Pass a bare function name such as `geom_col`,
#'   `geom_col()` or `ggplot2::geom_col`, or the name as a string.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width` or `axis.params`.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' meta <- data.frame(label = tr$tip.label, score = c(1, 2, 3, 4))
#' p <- ggtree::ggtree(tr)
#' p$data$score <- meta$score[match(p$data$label, meta$label)]
#' p + geom_tip_metric("score")
geom_tip_metric <- function(column, geom = ggplot2::geom_col, ...) {
    structure(list(column = column,
                   geom = .geom_name(rlang::enquo(geom)),
                   params = list(...)),
              class = "tip_metric_layer")
}

#' @method ggplot_add tip_metric_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.tip_metric_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_tip_metric() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!object$column %in% names(d)) {
        stop("column `", object$column, "` was not found in the tree data",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    val <- tips[[object$column]]
    if (!is.numeric(val)) {
        stop("column `", object$column, "` should be numeric",
             call. = FALSE)
    }
    df <- data.frame(label = tips$label, value = val,
                     stringsAsFactors = FALSE)
    .fruit_add_tip_panel(plot, df, object$geom, object$params)
}
