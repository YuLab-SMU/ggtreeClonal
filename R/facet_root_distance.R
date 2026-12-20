#' Root distance panel aligned with the tree tips
#'
#' Adds a horizontal bar panel aligned with the tree tips showing the
#' root-to-tip distance of every tip. By default the distance is computed
#' from the branch lengths with [root_distance()]; supply `column` to use
#' a column already present in the tree data instead.
#'
#' @param column optional name of a numeric column with the root distance.
#'   When `NULL` the distance is computed from the branch lengths with
#'   [root_distance()].
#' @param panel panel label.
#' @param geom geom function for the panel; defaults to
#'   [ggplot2::geom_col()] and is drawn horizontally.
#' @param ... additional arguments passed to the geom.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' ggtree::ggtree(tr) + facet_root_distance()
facet_root_distance <- function(column = NULL, panel = "Root distance",
                                geom = ggplot2::geom_col, ...) {
    structure(list(column = column, panel = panel,
                   geom = geom, params = list(...)),
              class = "root_distance_layer")
}

#' @method ggplot_add root_distance_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.root_distance_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("facet_root_distance() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (is.null(object$column)) {
        ld <- root_distance(d)
        val <- ld$distance[match(tips$node, ld$node)]
        nm <- "distance"
    } else {
        if (!object$column %in% names(d)) {
            stop("column `", object$column, "` was not found in the tree data",
                 call. = FALSE)
        }
        val <- tips[[object$column]]
        nm <- object$column
    }
    df <- data.frame(label = tips$label, stringsAsFactors = FALSE)
    df[[nm]] <- val
    .facet_tip_panel(plot, object$panel, df, nm, object$geom,
                     object$params)
}
