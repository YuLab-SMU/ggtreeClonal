#' Treatment, sampling and CNV events beside the tree tips
#'
#' @description
#' Draws an event band beside the tree tips with
#' [ggtreeExtra::geom_fruit()]. Every `(label, x, event)` row becomes a point
#' at position `x` on that tip's track, coloured and shaped by the event
#' type. This keeps events aligned to the tips they belong to, a tree-aware
#' alternative to overlaying treatment or sampling information underneath a
#' fishplot (fishplot issue #23). The function only consumes the supplied
#' table; it does not infer event times or simulate treatment effects.
#'
#' @param data a long data.frame with one event per row: tip labels, a
#'   numeric (or Date) position and an event type.
#' @param label name of the tip-label column in `data` (default `"label"`).
#' @param x name of the position/time column in `data` (default `"time"`).
#'   Date and POSIXct values are converted to numeric before drawing; the
#'   numeric values are used as the track coordinates. Do not use `xlim()` or
#'   `scale_x_*()` to change them: those act on the shared tree x scale.
#' @param event name of the event-type column in `data` (default `"event"`).
#' @param track one of `"below"` (default) or `"above"`. Controls the sign of
#'   the fruit track offset: `"below"` places the band at the default positive
#'   offset beside the tips, `"above"` places it at the negative offset on
#'   the other side. Supply `offset` through `...` to change the magnitude.
#' @param palette optional named vector mapping event types to colours.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width` or `mapping`. A `geom` argument (a
#'   bare name, a call or a string, defaulting to [ggplot2::geom_point()])
#'   overrides the geom used to draw the events.
#' @param label_event logical; when `TRUE`, draw the event type as text next
#'   to each event point.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' ev <- data.frame(
#'     label = c("a", "b", "c", "d", "a"),
#'     time = c(0, 1, 2, 3, 2),
#'     event = c("treatment", "sampling", "cnv", "sampling", "treatment"),
#'     stringsAsFactors = FALSE
#' )
#' p + geom_tip_event(ev)
#' p + geom_tip_event(ev, track = "above")
#' p + geom_tip_event(ev, label_event = TRUE)
#' p + geom_tip_event(ev,
#'                    palette = c(treatment = "#E69F00",
#'                                sampling = "#56B4E9", cnv = "#009E73"))
#' pc <- ggtree::ggtree(tr, layout = "circular")
#' pc + geom_tip_event(ev)
geom_tip_event <- function(data, label = "label", x = "time", event = "event",
                           track = c("below", "above"), palette = NULL, ...,
                           label_event = FALSE) {
    track <- match.arg(track)
    qdots <- rlang::enquos(...)
    gexpr <- qdots$geom
    qdots$geom <- NULL
    gname <- if (is.null(gexpr)) "geom_point" else .geom_name(gexpr)
    params <- lapply(qdots, rlang::eval_tidy)
    structure(list(data = data, label = label, x = x, event = event,
                   track = track, palette = palette, geom = gname,
                   label_event = label_event, params = params),
              class = "tip_event_layer")
}

#' @method ggplot_add tip_event_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.tip_event_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_tip_event() can only be added to a ggtree plot",
             call. = FALSE)
    }
    src <- as.data.frame(object$data)
    req <- c(object$label, object$x, object$event)
    miss <- setdiff(req, names(src))
    if (length(miss)) {
        stop("column(s) not found in `data`: ",
             paste(miss, collapse = ", "), call. = FALSE)
    }
    if (!"label" %in% names(d)) {
        stop("the tree data has no `label` column", call. = FALSE)
    }

    labs_src <- as.character(src[[object$label]])
    xv <- src[[object$x]]
    if (inherits(xv, "Date") || inherits(xv, "POSIXct")) {
        xv <- as.numeric(xv)
    }
    if (!is.numeric(xv)) {
        xv <- suppressWarnings(as.numeric(as.character(xv)))
    }
    if (anyNA(xv)) {
        stop("column `", object$x, "` should be numeric or Date",
             call. = FALSE)
    }
    ev <- as.character(src[[object$event]])
    keep <- !is.na(labs_src) & !is.na(ev) & nzchar(ev)
    if (!any(keep)) {
        return(plot)
    }
    df <- data.frame(label = labs_src[keep], value = xv[keep],
                     .gcp_event = ev[keep], stringsAsFactors = FALSE)
    tip_lab <- as.character(d$label[d$isTip])
    df <- df[df$label %in% tip_lab, , drop = FALSE]
    if (!nrow(df)) {
        return(plot)
    }

    params <- object$params
    base_offset <- if ("offset" %in% names(params)) params$offset else 0.03
    params$offset <- if (identical(object$track, "above")) {
        -base_offset
    } else {
        base_offset
    }
    if (object$geom == "geom_point" && is.null(params$size)) {
        params$size <- 2.5
    }

    evkey <- rlang::sym(".gcp_event")
    mp <- ggplot2::aes(x = !!rlang::sym("value"),
                       y = !!rlang::sym("label"),
                       colour = !!evkey, shape = !!evkey)
    plot <- .fruit_add_tip_panel(plot, df, object$geom, params, mapping = mp)

    if (isTRUE(object$label_event)) {
        plot <- .fruit_add_tip_panel(
            plot, df, "geom_text", params,
            mapping = ggplot2::aes(label = !!evkey))
    }

    if (!is.null(object$palette)) {
        has_colour <- any(vapply(plot$scales$scales,
                                 function(s) "colour" %in% s$aesthetics,
                                 logical(1)))
        if (!has_colour) {
            plot <- plot + ggplot2::scale_colour_manual(values = object$palette)
        }
    }
    plot
}
