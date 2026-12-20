#' Tip metric panel aligned with the tree tips
#'
#' Adds a horizontal bar panel aligned with the tree tips showing an
#' arbitrary numeric per-tip column of the tree data. By default the
#' panel is named after the column.
#'
#' @param column name of a numeric column in the tree data.
#' @param panel panel label; defaults to `column`.
#' @param geom geom function for the panel; defaults to
#'   [ggplot2::geom_col()] and is drawn horizontally.
#' @param ... additional arguments passed to the geom.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' meta <- data.frame(label = tr$tip.label, score = c(1, 2, 3, 4))
#' p <- ggtree::ggtree(tr)
#' p$data$score <- meta$score[match(p$data$label, meta$label)]
#' p + facet_tip_metric("score")
facet_tip_metric <- function(column, panel = NULL,
                             geom = ggplot2::geom_col, ...) {
    if (is.null(panel)) {
        panel <- column
    }
    structure(list(column = column, panel = panel,
                   geom = geom, params = list(...)),
              class = "tip_metric_layer")
}

#' @method ggplot_add tip_metric_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.tip_metric_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("facet_tip_metric() can only be added to a ggtree plot",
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
    df <- data.frame(label = tips$label, stringsAsFactors = FALSE)
    df[[object$column]] <- val
    .facet_tip_panel(plot, object$panel, df, object$column,
                     object$geom, object$params)
}
