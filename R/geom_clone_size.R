#' Clone abundance layer drawn alongside the tree tips
#'
#' Adds a layer drawn beside the tree tips with
#' [ggtreeExtra::geom_fruit()] showing the abundance of the clone that
#' each tip belongs to. Tip counts (or a weighted abundance column) are
#' computed with [clone_size()]. The layer is not a facet, so it works
#' with rectangular, circular and other tree layouts.
#'
#' @param clone name of the clone column.
#' @param weight optional name of a numeric column with per-tip abundance
#'   to sum within each clone instead of counting tips.
#' @param geom geometric function used to draw the layer; defaults to
#'   [ggplot2::geom_col()]. Pass a bare function name such as `geom_col`,
#'   `geom_col()` or `ggplot2::geom_col`, or the name as a string.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width` or `axis.params`.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' meta <- data.frame(label = tr$tip.label, clone = c("X", "X", "X", "Y"))
#' p$data$clone <- meta$clone[match(p$data$label, meta$label)]
#' p + geom_clone_size()
geom_clone_size <- function(clone = "clone", weight = NULL,
                            geom = ggplot2::geom_col, ...) {
    structure(list(clone = clone, weight = weight,
                   geom = .geom_name(rlang::enquo(geom)),
                   params = list(...)),
              class = "clone_size_layer")
}

#' @method ggplot_add clone_size_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_size_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_size() can only be added to a ggtree plot",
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
    df <- data.frame(label = tips$label, value = size,
                     stringsAsFactors = FALSE)
    df <- df[!is.na(df$value), , drop = FALSE]
    if (!.has_usable_values(df$value)) {
        warning("geom_clone_size(): no drawable clone abundance (every tip ",
                "has a missing clone value); the layer is skipped",
                call. = FALSE)
        return(plot)
    }
    .fruit_add_tip_panel(plot, df, object$geom, object$params)
}
