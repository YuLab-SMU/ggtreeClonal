#' Root distance layer drawn alongside the tree tips
#'
#' Adds a layer drawn beside the tree tips with
#' [ggtreeExtra::geom_fruit()] showing the root-to-tip distance of every
#' tip. By default the distance is computed from the branch lengths with
#' [root_distance()]; supply `column` to use a column already present in
#' the tree data instead. The layer is not a facet, so it works with
#' rectangular, circular and other tree layouts.
#'
#' @param column optional name of a numeric column with the root distance.
#'   When `NULL` the distance is computed from the branch lengths with
#'   [root_distance()].
#' @param geom geometric function used to draw the layer; defaults to
#'   [ggplot2::geom_col()]. Pass a bare function name such as `geom_col`,
#'   `geom_col()` or `ggplot2::geom_col`, or the name as a string.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width` or `axis.params`.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' ggtree::ggtree(tr) + geom_root_distance()
geom_root_distance <- function(column = NULL, geom = ggplot2::geom_col, ...) {
    structure(list(column = column,
                   geom = .geom_name(rlang::enquo(geom)),
                   params = list(...)),
              class = "root_distance_layer")
}

#' @method ggplot_add root_distance_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.root_distance_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_root_distance() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (is.null(object$column)) {
        ld <- root_distance(d)
        val <- ld$distance[match(tips$node, ld$node)]
    } else {
        if (!object$column %in% names(d)) {
            stop("column `", object$column, "` was not found in the tree data",
                 call. = FALSE)
        }
        val <- tips[[object$column]]
    }
    df <- data.frame(label = tips$label, value = val,
                     stringsAsFactors = FALSE)
    df <- df[!is.na(df$value), , drop = FALSE]
    if (!.has_usable_values(df$value)) {
        warning("geom_root_distance(): no drawable values (every tip has a ",
                "missing distance); the layer is skipped", call. = FALSE)
        return(plot)
    }
    .fruit_add_tip_panel(plot, df, object$geom, object$params)
}
