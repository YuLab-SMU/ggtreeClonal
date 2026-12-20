#' Draw isotype transitions along branches
#'
#' Draws an arrow along each branch whose discrete state (for example an
#' immunoglobulin isotype) differs between the parent node and the child
#' node. The state must be present on internal nodes as well as on tips,
#' for example from ancestral state reconstruction.
#'
#' @param trait name of the column in the tree data with the discrete state.
#' @param mapping optional ggplot2 aesthetic mapping. The data has columns
#'   `.from` and `.to` which can be mapped, e.g. `aes(color = .to)`.
#'   Coordinates `x`, `xend`, `y`, `yend` are always supplied.
#' @param ... additional arguments passed to [ggplot2::geom_segment()] or
#'   [ggplot2::geom_curve()].
#' @param geom one of `"segment"` (default) or `"curve"`.
#' @param curvature curvature of the curve when `geom = "curve"`.
#' @param arrow arrow specification, see [grid::arrow()]. Use `NULL` for no
#'   arrow head.
#' @param label logical; annotate the new state at the end of each transition.
#' @param label_args optional list of additional arguments passed to
#'   [ggplot2::geom_text()].
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
#' p <- ggtree::ggtree(tr)
#' d <- p$data
#' d$isotype <- "IgM"
#' d$isotype[d$node == max(d$node)] <- "IgG1"
#' p$data <- d
#' p + geom_isotype("isotype", label = TRUE)
geom_isotype <- function(trait = "isotype", mapping = NULL, ...,
                         geom = c("segment", "curve"), curvature = 0.2,
                         arrow = grid::arrow(length = grid::unit(0.15, "cm"),
                                             type = "closed"),
                         label = FALSE, label_args = list()) {
    geom <- match.arg(geom)
    structure(list(trait = trait, mapping = mapping, params = list(...),
                   geom = geom, curvature = curvature, arrow = arrow,
                   label = label, label_args = label_args),
              class = "isotype_layer")
}

#' @method ggplot_add isotype_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.isotype_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_isotype() can only be added to a ggtree plot",
             call. = FALSE)
    }
    trait <- object$trait
    if (!trait %in% names(d)) {
        stop("column `", trait, "` was not found in the tree data",
             call. = FALSE)
    }
    state <- d[[trait]]
    parent_idx <- match(d$parent, d$node)
    root <- is.na(parent_idx) | d$parent == d$node
    parent_idx[root] <- NA_integer_
    parent_state <- state[parent_idx]
    changed <- !root &
               !is.na(state) & !is.na(parent_state) &
               as.character(state) != as.character(parent_state)
    idx <- which(changed)
    if (!length(idx)) {
        return(plot)
    }
    p_idx <- parent_idx[idx]
    seg <- data.frame(
        x = d$x[p_idx], xend = d$x[idx],
        y = d$y[idx], yend = d$y[idx],
        .from = as.character(parent_state[idx]),
        .to = as.character(state[idx]),
        stringsAsFactors = FALSE
    )
    if (".panel" %in% names(d)) {
        seg$.panel <- factor("Tree", levels = levels(d$.panel))
    }
    base <- ggplot2::aes(x = .data$x, xend = .data$xend,
                         y = .data$y, yend = .data$yend,
                         color = .data$.to)
    if (!is.null(object$mapping)) {
        base <- utils::modifyList(base, object$mapping)
    }
    geom_fun <- if (object$geom == "curve") {
        ggplot2::geom_curve
    } else {
        ggplot2::geom_segment
    }
    pargs <- c(list(data = seg, mapping = base, arrow = object$arrow,
                    inherit.aes = FALSE), object$params)
    if (object$geom == "curve" && is.null(object$params$curvature)) {
        pargs$curvature <- object$curvature
    }
    plot <- plot + do.call(geom_fun, pargs)
    if (isTRUE(object$label)) {
        lab <- data.frame(x = seg$xend, y = seg$yend, .to = seg$.to,
                          stringsAsFactors = FALSE)
        if (".panel" %in% names(seg)) {
            lab$.panel <- seg$.panel
        }
        la <- c(list(data = lab,
                     mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                            label = .data$.to),
                     inherit.aes = FALSE, vjust = -0.8),
                object$label_args)
        plot <- plot + do.call(ggplot2::geom_text, la)
    }
    plot
}
