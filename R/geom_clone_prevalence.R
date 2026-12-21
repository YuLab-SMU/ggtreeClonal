#' Clone prevalence / CCF over time as tip-aligned tracks
#'
#' @description
#' Draws the prevalence (or cancer cell fraction, CCF) of each clone over
#' time as tracks aligned to the tree tips with [ggtreeExtra::geom_fruit()].
#' Each tip belongs to one clone and shows that clone's time series, so the
#' clone-to-tip relationship stays visible. This is a tree-aware alternative
#' to a fishplot: fishplot/timescape put time on a separate axis and can place
#' the clone origin incorrectly, whereas here time is encoded inside each
#' tip's own track and the clone origin is the tree node of that clone.
#'
#' `geom_clone_prevalence()` only draws prevalence values supplied by the
#' caller. It never estimates CCF, interpolates timepoints or models treatment
#' response.
#'
#' @param data a long data.frame with one clone/timepoint value per row. It
#'   must contain the clone column, the time column and the value column. A
#'   `label` column may be supplied instead of the clone column to give tip
#'   labels directly; in that case the clone-to-tip expansion is skipped.
#'   Optional `lower` and `upper` columns are drawn as two bounding lines
#'   (see Details).
#' @param clone name of the clone column in `data` and in the tree data
#'   (default `"clone"`). When `data` has no `label` column, the clone column
#'   of the tree data is used to expand each clone to all of its tips.
#' @param time name of the time column in `data` (default `"timepoint"`).
#' @param value name of the prevalence column in `data` (default `"prev"`).
#' @param track optional name of a column in `data` that splits the rows into
#'   separate stacked tracks when `facet = FALSE`. Ignored when `facet = TRUE`.
#' @param geom one of `"stack"`, `"line"` or `"area"`. `"stack"` draws one
#'   horizontal bar per tip with [ggtreeExtra::position_stackx()], stacking
#'   that tip's timepoints into one bar; `"line"` connects a tip's timepoints
#'   with a line at `x = value`; `"area"` fills the same shape.
#' @param palette optional named vector mapping clone labels to colours.
#' @param name legend title for the colour/fill scale (default `"Clone"`).
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width`, `axis.params` or `mapping`. A special
#'   `gap` argument (default `0.02`) sets the spacing between consecutive
#'   tracks and is removed before forwarding. Do not pass `xlim()` or
#'   `scale_x_*()`: those act on the shared tree x scale.
#' @param facet logical. When `TRUE`, draw one tip-aligned track per
#'   timepoint (a horizontal bar of that time's prevalence), stacked with
#'   increasing offsets; when `FALSE` (default), draw a single merged track.
#' @details
#' The `geom = "stack"` track stacks the prevalence values of every
#' timepoint of a tip into one bar, so the bar width is the sum over
#' timepoints rather than the prevalence at a single time. Use `facet = TRUE`
#' for one bar per timepoint, which keeps every track beside the tips.
#'
#' With `facet = TRUE` every timepoint is its own track, and `geom_fruit()`
#' normalises each track separately, so bar lengths are comparable *within* a
#' timepoint but not across timepoints; read the panels as shapes over time,
#' not as absolute lengths.
#'
#' `geom = "line"` and `geom = "area"` draw a per-time series instead, but
#' `geom_fruit()` normalises their values and then ignores `offset`, so those
#' tracks start at the left edge of the tree and cannot be pushed outwards;
#' they cannot carry a pseudo axis either. Use `geom = "stack"`, or
#' `facet = TRUE`, when the track has to sit beside the tips with a scale.
#'
#' Confidence bounds are read from columns literally named `lower` and
#' `upper` in `data`. They are drawn as two bounding `geom_line` layers in
#' the same track (a filled `geom_ribbon` does not build inside
#' `geom_fruit()`); only rows with non-missing bounds contribute.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' p$data$clone <- ifelse(p$data$isTip,
#'                        c("C1", "C1", "C2", "C2")[
#'                            match(p$data$label, letters[1:4])],
#'                        NA_character_)
#'
#' long <- data.frame(
#'     clone = rep(c("C1", "C2"), each = 3),
#'     timepoint = rep(c(0, 1, 2), 2),
#'     prev = c(0.1, 0.4, 0.7, 0.3, 0.6, 0.9)
#' )
#' p + geom_clone_prevalence(long)
#' p + geom_clone_prevalence(long, geom = "line")
#' p + geom_clone_prevalence(long, geom = "area")
#' p + geom_clone_prevalence(long, facet = TRUE)
#' p + geom_clone_prevalence(long, geom = "line",
#'                           palette = c(C1 = "#E69F00", C2 = "#56B4E9"))
#'
#' long$lower <- long$prev - 0.05
#' long$upper <- long$prev + 0.05
#' p + geom_clone_prevalence(long, geom = "line")
#'
#' pc <- ggtree::ggtree(tr, layout = "circular")
#' pc$data$clone <- p$data$clone
#' pc + geom_clone_prevalence(long, geom = "line")
geom_clone_prevalence <- function(data, clone = "clone", time = "timepoint",
                                  value = "prev", track = NULL,
                                  geom = c("stack", "line", "area"),
                                  palette = NULL, ..., facet = FALSE,
                                  name = "Clone") {
    geom <- match.arg(geom)
    structure(list(data = data, clone = clone, time = time, value = value,
                   track = track, geom = geom, palette = palette,
                   facet = facet, name = name, params = list(...)),
              class = "clone_prevalence_layer")
}

## Expand the long prevalence table to one row per (tip, timepoint). When the
## table has no `label` column, each clone is replicated to all of its tips
## using the clone column of the tree data.
.gcp_long_prevalence <- function(object, plot) {
    d <- plot$data
    tips <- d[d$isTip, , drop = FALSE]
    src <- as.data.frame(object$data)

    .stop_missing_cols(c(object$time, object$value), src, "`data`")
    if (!is.numeric(src[[object$value]])) {
        stop("value column `", object$value, "` should be numeric",
             call. = FALSE)
    }

    has_label <- "label" %in% names(src)
    clone_col <- if (object$clone %in% names(src)) object$clone else NULL
    if (!has_label && is.null(clone_col)) {
        stop("`data` needs a `label` or `", object$clone, "` column",
             call. = FALSE)
    }
    if (!has_label && !object$clone %in% names(d)) {
        stop("column `", object$clone, "` was not found in the tree data",
             call. = FALSE)
    }
    if (!is.null(object$track) && !object$track %in% names(src)) {
        stop("column `", object$track, "` was not found in `data`",
             call. = FALSE)
    }

    tv <- as.character(src[[object$time]])
    vl <- as.numeric(src[[object$value]])
    cl <- if (!is.null(clone_col)) {
        as.character(src[[clone_col]])
    } else {
        rep(NA_character_, nrow(src))
    }
    lab <- if (has_label) as.character(src$label) else rep(NA_character_, nrow(src))
    lower <- if ("lower" %in% names(src)) as.numeric(src$lower) else NULL
    upper <- if ("upper" %in% names(src)) as.numeric(src$upper) else NULL

    tip_lab <- as.character(tips$label)
    tip_cl <- if (object$clone %in% names(d)) {
        as.character(tips[[object$clone]])
    } else {
        rep(NA_character_, length(tip_lab))
    }
    cl2tips <- split(tip_lab, tip_cl)

    out <- vector("list", nrow(src))
    for (i in seq_len(nrow(src))) {
        labs_i <- if (has_label) lab[i] else cl2tips[[cl[i]]]
        if (is.null(labs_i) || !length(labs_i)) {
            out[[i]] <- NULL
            next
        }
        labs_i <- labs_i[labs_i %in% tip_lab]
        if (!length(labs_i)) {
            out[[i]] <- NULL
            next
        }
        one <- data.frame(
            label = labs_i,
            value = vl[i],
            .gcp_clone = if (is.na(cl[i])) labs_i else cl[i],
            .gcp_time = tv[i],
            stringsAsFactors = FALSE
        )
        if (!is.null(lower)) one$.gcp_lower <- lower[i]
        if (!is.null(upper)) one$.gcp_upper <- upper[i]
        if (!is.null(object$track)) {
            one$.gcp_track <- as.character(src[[object$track]][i])
        }
        out[[i]] <- one
    }
    out <- Filter(Negate(is.null), out)
    if (!length(out)) {
        stop("no row in `data` matches a tip of the tree", call. = FALSE)
    }
    res <- do.call(rbind, out)
    ord <- match(res$.gcp_time, unique(res$.gcp_time))
    res <- res[order(res$label, ord), , drop = FALSE]
    rownames(res) <- NULL
    res
}

.gcp_has_scale <- function(plot, aesthetic) {
    any(vapply(plot$scales$scales,
               function(s) aesthetic %in% s$aesthetics, logical(1)))
}

#' @method ggplot_add clone_prevalence_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_prevalence_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_prevalence() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!"label" %in% names(d) || !"isTip" %in% names(d)) {
        stop("the tree data needs `label` and `isTip` columns", call. = FALSE)
    }

    long <- .gcp_long_prevalence(object, plot)

    params <- object$params
    gap <- 0.02
    if ("gap" %in% names(params)) {
        gap <- params$gap
        params$gap <- NULL
    }
    if (!is.numeric(gap) || length(gap) != 1L || is.na(gap)) {
        stop("`gap` should be a single number", call. = FALSE)
    }
    base_offset <- if ("offset" %in% names(params)) params$offset else 0.03
    pwidth <- if ("pwidth" %in% names(params)) params$pwidth else 0.2
    params$pwidth <- pwidth

    key <- rlang::sym(".gcp_clone")
    lab <- rlang::sym("label")
    ## A line track maps colour, everything else maps fill. The scale has to be
    ## added BEFORE the layers: ggnewscale::new_scale_fill() only affects
    ## layers added after it, so adding it later would leave this track on the
    ## previous palette (and draw the clone values in the fallback grey).
    use_colour <- identical(object$geom, "line")
    use_fill <- !use_colour
    plot <- plot + ggplot2::labs(fill = object$name, colour = object$name)
    ## With an explicit palette this track starts its own scale layer, so an
    ## earlier fill/colour scale (for example from geom_clone_shared()) does
    ## not swallow its clone values. Without a palette the track follows the
    ## plot's existing scale, which is what a single-layer plot wants.
    if (!is.null(object$palette)) {
        if (use_fill) {
            plot <- .add_fill_scale(plot, object$palette, object$name)
        } else {
            plot <- .add_colour_scale(plot, object$palette, object$name)
        }
    }

    if (isTRUE(object$facet)) {
        times <- unique(long$.gcp_time)
        for (i in seq_along(times)) {
            sub <- long[long$.gcp_time == times[i], , drop = FALSE]
            tp <- params
            tp$offset <- base_offset + (i - 1L) * (pwidth + gap)
            plot <- .fruit_add_tip_panel(plot, sub, "geom_col", tp,
                                         mapping = ggplot2::aes(fill = !!key))
            use_fill <- TRUE
        }
    } else {
        groups <- if (is.null(object$track)) {
            list(long)
        } else {
            keys <- unique(long$.gcp_track)
            lapply(keys, function(k) {
                long[long$.gcp_track == k, , drop = FALSE]
            })
        }
        for (i in seq_along(groups)) {
            sub <- groups[[i]]
            if (!nrow(sub)) next
            tp <- params
            tp$offset <- base_offset + (i - 1L) * (pwidth + gap)
            if (object$geom == "stack") {
                tp$position <- quote(ggtreeExtra::position_stackx())
                gm <- "geom_col"
                mp <- ggplot2::aes(fill = !!key)
                use_fill <- TRUE
            } else if (object$geom == "area") {
                gm <- "geom_area"
                mp <- ggplot2::aes(group = !!lab, fill = !!key)
                use_fill <- TRUE
                warning("geom_clone_prevalence(geom = \"area\"): ",
                        "ggtreeExtra cannot offset an area track, so it is ",
                        "drawn from the left edge of the tree. Use ",
                        "geom = \"stack\" or facet = TRUE to place it ",
                        "beside the tips.", call. = FALSE)
            } else {
                gm <- "geom_line"
                mp <- ggplot2::aes(group = !!lab, colour = !!key)
                use_colour <- TRUE
                warning("geom_clone_prevalence(geom = \"line\"): ",
                        "ggtreeExtra cannot offset a line track, so it is ",
                        "drawn from the left edge of the tree. Use ",
                        "geom = \"stack\" or facet = TRUE to place it ",
                        "beside the tips.", call. = FALSE)
            }
            plot <- .fruit_add_tip_panel(plot, sub, gm, tp, mapping = mp)

            ## geom_ribbon() fails to build inside geom_fruit(); two bounding
            ## lines through the `value` channel share the track's x scale.
            if (!is.null(sub$.gcp_lower) && !is.null(sub$.gcp_upper)) {
                cp <- tp
                cp$position <- NULL
                if (is.null(cp$linewidth)) cp$linewidth <- 0.4
                for (bound in c("lower", "upper")) {
                    ci <- sub
                    ci$value <- sub[[paste0(".gcp_", bound)]]
                    ci <- ci[!is.na(ci$value), , drop = FALSE]
                    if (!nrow(ci)) next
                    plot <- .fruit_add_tip_panel(
                        plot, ci, "geom_line", cp,
                        mapping = ggplot2::aes(group = !!lab))
                }
            }
        }
    }

    plot
}
