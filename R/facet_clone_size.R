#' Clone abundance panel aligned with the tree tips
#'
#' Adds a horizontal bar panel aligned with the tree tips showing the
#' abundance of the clone that each tip belongs to. Tip counts (or a
#' weighted abundance column) are computed with [clone_size()].
#'
#' @param clone name of the clone column.
#' @param panel panel label.
#' @param weight optional name of a numeric column with per-tip abundance
#'   to sum within each clone instead of counting tips.
#' @param geom geom function for the panel; defaults to
#'   [ggplot2::geom_col()] and is drawn horizontally.
#' @param ... additional arguments passed to the geom.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' meta <- data.frame(label = tr$tip.label, clone = c("X", "X", "X", "Y"))
#' p$data$clone <- meta$clone[match(p$data$label, meta$label)]
#' p + facet_clone_size()
facet_clone_size <- function(clone = "clone", panel = "Clone size",
                             weight = NULL, geom = ggplot2::geom_col, ...) {
    structure(list(clone = clone, panel = panel, weight = weight,
                   geom = geom, params = list(...)),
              class = "clone_size_layer")
}

#' @method ggplot_add clone_size_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_size_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("facet_clone_size() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!object$clone %in% names(d)) {
        stop("column `", object$clone, "` was not found in the tree data",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (anyNA(tips[[object$clone]])) {
        tips <- tips[!is.na(tips[[object$clone]]), , drop = FALSE]
    }
    cs <- clone_size(d, clone = object$clone, weight = object$weight)
    size <- cs$size[match(as.character(tips[[object$clone]]), cs$clone)]
    df <- data.frame(label = tips$label, size = size,
                     stringsAsFactors = FALSE)
    args <- object$params
    if (is.null(args$orientation) && .is_col_geom(object$geom)) {
        args$orientation <- "y"
    }
    if (is.null(args$width) && .is_col_geom(object$geom)) {
        args$width <- 0.8
    }
    do.call(ggtree::facet_plot,
            c(list(p = plot, panel = object$panel, data = df,
                   geom = object$geom,
                   mapping = ggplot2::aes(x = .data$size), align = "y"),
              args))
}
