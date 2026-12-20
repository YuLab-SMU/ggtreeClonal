#' Mark events along branches
#'
#' Draws a point and an optional label at the midpoint of every branch
#' whose tree-data column holds an event, for example a mutation, a CNV
#' or any other branch-level annotation. Rows with `NA` or an empty
#' string are skipped. The column may also be a list column; the
#' non-missing, non-empty elements of each entry are then joined into a
#' single string separated by `"; "`.
#'
#' @param column name of the column in the tree data with the events.
#' @param mapping optional ggplot2 aesthetic mapping for the points.
#' @param ... additional arguments passed to [ggplot2::geom_point()].
#' @param label logical; draw the event text at the branch midpoint.
#' @param label_args optional list of additional arguments passed to
#'   [ggplot2::geom_text()], merging over the defaults.
#' @param nudge numeric, fraction of the x range added to the label position
#'   only (the points stay on the branches). In a circular layout the arc
#'   length between two angles shrinks with the radius, so labels on deep
#'   nodes crowd near the centre; increasing `nudge` pushes them outwards
#'   where the same angular separation covers more room. Negative values pull
#'   them inwards. Defaults to `0`.
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' d <- p$data
#' d$event <- NA_character_
#' d$event[1] <- "A123G"
#' p$data <- d
#' p + geom_branch_event("event")
#'
#' d$events <- vector("list", nrow(d))
#' d$events[[1]] <- c("A123G", "C456T")
#' p$data <- d
#' p + geom_branch_event("events")
geom_branch_event <- function(column = "event", mapping = NULL, ...,
                              label = TRUE, label_args = list(),
                              nudge = 0) {
    if (!is.numeric(nudge) || length(nudge) != 1L || is.na(nudge)) {
        stop("`nudge` should be a single number", call. = FALSE)
    }
    structure(list(column = column, mapping = mapping,
                   params = list(...), label = label,
                   label_args = label_args, nudge = nudge),
              class = "branch_event_layer")
}

#' @method ggplot_add branch_event_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.branch_event_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_branch_event() can only be added to a ggtree plot",
             call. = FALSE)
    }
    col <- object$column
    if (!col %in% names(d)) {
        stop("column `", col, "` was not found in the tree data",
             call. = FALSE)
    }
    val <- d[[col]]
    if (is.list(val)) {
        val <- vapply(val, .collapse_event, character(1))
        d[[col]] <- val
    } else {
        val <- as.character(val)
    }
    keep <- !is.na(val) & nzchar(val)
    if (!any(keep)) {
        return(plot)
    }
    df <- d[keep, , drop = FALSE]
    if (".panel" %in% names(df)) {
        df$.panel <- factor("Tree", levels = levels(d$.panel))
    }
    base <- ggplot2::aes(x = .data$branch, y = .data$y)
    if (!is.null(object$mapping)) {
        base <- utils::modifyList(base, object$mapping)
    }
    pt <- object$params
    if (is.null(pt$shape)) pt$shape <- 21
    if (is.null(pt$fill)) pt$fill <- "black"
    if (is.null(pt$size)) pt$size <- 2
    plot <- plot + do.call(ggplot2::geom_point,
        c(list(data = df, mapping = base, inherit.aes = FALSE), pt))
    if (isTRUE(object$label)) {
        lab_df <- df
        if (object$nudge != 0) {
            xr <- range(plot$data$x, na.rm = TRUE)
            lab_df$branch <- lab_df$branch + object$nudge * diff(xr)
        }
        lab_map <- ggplot2::aes(x = .data$branch, y = .data$y,
                                label = !!rlang::sym(col))
        if (!is.null(object$mapping)) {
            lab_map <- utils::modifyList(lab_map, object$mapping)
        }
        la <- list(data = lab_df, mapping = lab_map, inherit.aes = FALSE,
                   vjust = -0.6)
        if (length(object$label_args)) {
            la <- utils::modifyList(la, object$label_args)
        }
        plot <- plot + do.call(ggplot2::geom_text, la)
    }
    plot
}
