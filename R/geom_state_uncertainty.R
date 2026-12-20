#' Ancestral-state uncertainty as node pies
#'
#' @description
#' Draws a pie at each internal node from caller-supplied state probabilities
#' with [ggtree::nodepie()] and [ggtree::geom_inset()]. State probabilities
#' are normalised to sum to one per row before the pies are built. The
#' function does not reconstruct ancestral states, run stochastic mapping or
#' perform any Bayesian inference: it only displays probabilities supplied by
#' the caller (for example joint or marginal posterior probabilities from an
#' external analysis).
#'
#' @param data a wide data.frame. The column named by `node` holds tree node
#'   numbers, and the remaining columns hold one state probability each.
#'   Rows for nodes that are not on the tree are silently ignored.
#' @param node name of the node column in `data`; defaults to `"node"`.
#' @param columns character vector of probability columns. `NULL` uses all
#'   numeric columns of `data` other than the node column. At least two
#'   columns are required; all must be numeric.
#' @param width,height size of each inset passed to [ggtree::geom_inset()].
#' @param palette optional named vector mapping a state (column name) to a
#'   colour. Passed to `nodepie(..., color = ...)` in the order of `columns`;
#'   states absent from `palette` receive colours from
#'   `grDevices::hcl.colors(n, palette = "Dark 3")`.
#' @param outline.color colour of the pie slice outlines, passed to
#'   [ggtree::nodepie()]. Defaults to `"transparent"`.
#' @param ... additional arguments passed to [ggtree::geom_inset()], such as
#'   `hjust`, `vjust`, `reverse_x` or `reverse_y`.
#' @return a layer that can be added to a `ggtree` plot with `+`. The
#'   normalised pie list is attached to the returned plot as
#'   `attr(plot, "state_pies")` for inspection.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' prob <- data.frame(node = c(5, 6, 7),
#'                    stateA = c(0.7, 0.4, 0.9),
#'                    stateB = c(0.3, 0.6, 0.1))
#' q <- p + geom_state_uncertainty(prob)
#' attr(q, "state_pies")
#' p + geom_state_uncertainty(prob, width = 0.12, height = 0.12,
#'                            palette = c(stateA = "#E69F00",
#'                                        stateB = "#56B4E9"))
geom_state_uncertainty <- function(data, node = "node", columns = NULL,
                                   width = 0.1, height = 0.1,
                                   palette = NULL,
                                   outline.color = "transparent", ...) {
    structure(list(data = data,
                   node = node,
                   columns = columns,
                   width = width,
                   height = height,
                   palette = palette,
                   outline.color = outline.color,
                   params = list(...)),
              class = "state_uncertainty_layer")
}

#' @method ggplot_add state_uncertainty_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.state_uncertainty_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d) || !"node" %in% names(d)) {
        stop("geom_state_uncertainty() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tbl <- as.data.frame(object$data)
    if (!object$node %in% names(tbl)) {
        stop("node column `", object$node, "` was not found in `data`",
             call. = FALSE)
    }

    cols <- object$columns
    if (is.numeric(cols)) cols <- names(tbl)[cols]
    if (is.null(cols)) {
        candidates <- setdiff(names(tbl), object$node)
        cols <- candidates[vapply(tbl[candidates], is.numeric, logical(1))]
    }
    if (!is.character(cols) || length(cols) < 2L) {
        stop("at least two numeric probability columns are required",
             call. = FALSE)
    }
    missing_cols <- setdiff(cols, names(tbl))
    if (length(missing_cols)) {
        stop("probability column(s) not found in `data`: ",
             paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    if (!all(vapply(tbl[cols], is.numeric, logical(1)))) {
        stop("probability columns must be numeric", call. = FALSE)
    }

    keep <- tbl[[object$node]] %in% d$node
    tbl <- tbl[keep, , drop = FALSE]
    if (!nrow(tbl)) {
        stop("no row in `data` matches a node of the tree", call. = FALSE)
    }
    if (object$node != "node") {
        names(tbl)[names(tbl) == object$node] <- "node"
    }

    probs <- as.matrix(tbl[cols])
    row_sum <- rowSums(probs)
    if (anyNA(row_sum) || any(row_sum <= 0)) {
        stop("each row of probability columns must have a positive sum",
             call. = FALSE)
    }
    tbl[cols] <- as.data.frame(probs / row_sum)

    if (is.null(object$palette)) {
        pies <- suppressWarnings(ggtree::nodepie(
            tbl, cols = cols, outline.color = object$outline.color))
    } else {
        colours <- unname(object$palette[cols])
        bad <- is.na(colours) | !nzchar(as.character(colours))
        if (any(bad)) {
            colours[bad] <- grDevices::hcl.colors(sum(bad), palette = "Dark 3")
        }
        pies <- suppressWarnings(ggtree::nodepie(
            tbl, cols = cols, color = colours,
            outline.color = object$outline.color))
    }

    args <- c(list(pies),
              list(width = object$width, height = object$height),
              object$params)
    layer <- do.call(ggtree::geom_inset, args)
    plot <- plot + layer
    attr(plot, "state_pies") <- pies
    plot
}
