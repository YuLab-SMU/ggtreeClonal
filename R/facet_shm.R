#' Somatic hypermutation load panel aligned with the tree tips
#'
#' Adds a horizontal bar panel aligned with the tree tips showing the
#' somatic hypermutation (SHM) load of every tip. By default the load is
#' computed from the root-to-tip distance with [shm_load()]; supply
#' `column` to use a column already present in the tree data instead.
#'
#' @param column optional name of a numeric column with the SHM load. When
#'   `NULL` the load is computed from the branch lengths with [shm_load()].
#' @param panel panel label.
#' @param geom geom function for the panel; defaults to
#'   [ggplot2::geom_col()] and is drawn horizontally.
#' @param ... additional arguments passed to the geom.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' ggtree::ggtree(tr) + facet_shm()
facet_shm <- function(column = NULL, panel = "SHM",
                      geom = ggplot2::geom_col, ...) {
    structure(list(column = column, panel = panel,
                   geom = geom, params = list(...)),
              class = "shm_layer")
}

#' @method ggplot_add shm_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.shm_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("facet_shm() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (is.null(object$column)) {
        ld <- shm_load(d)
        val <- ld$shm[match(tips$node, ld$node)]
        nm <- "shm"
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
    args <- object$params
    if (is.null(args$orientation) && .is_col_geom(object$geom)) {
        args$orientation <- "y"
    }
    if (is.null(args$width) && .is_col_geom(object$geom)) {
        args$width <- 0.8
    }
    mapping <- ggplot2::aes(x = !!rlang::sym(nm))
    do.call(ggtree::facet_plot,
            c(list(p = plot, panel = object$panel, data = df,
                   geom = object$geom, mapping = mapping, align = "y"),
              args))
}
