#' Tip metric layer drawn alongside the tree tips
#'
#' @description
#' Adds a layer drawn beside the tree tips with
#' [ggtreeExtra::geom_fruit()] showing an arbitrary numeric per-tip column
#' of the tree data. The layer is not a facet, so it works with
#' rectangular, circular and other tree layouts.
#'
#' @param column name of a numeric column in the tree data.
#' @param geom geometric function used to draw the layer; defaults to
#'   [ggplot2::geom_col()]. Pass a bare function name such as `geom_col`,
#'   `geom_col()` or `ggplot2::geom_col`, or the name as a string.
#' @param transform transformation applied to the tip values before drawing.
#'   One of `"identity"` (default), `"log10"`, `"log2"` or `"sqrt"`.
#'   For a log transform the standard logarithm is used when every value is
#'   positive; otherwise a symlog-style `sign(x) * log(abs(x) + 1)` is used
#'   for the whole vector so that zero and negative values stay finite.
#'   For `sqrt` the standard square root is used when all values are
#'   non-negative; otherwise `sign(x) * sqrt(abs(x))` is used. The transformed
#'   numbers are stored in the `value` column of the layer data.
#' @param limits optional length-2 numeric vector giving the x range of this
#'   track, e.g. `c(0, 1)` for a fraction. It is merged into
#'   `geom_fruit(axis.params = list(limits = ...))`, which only feeds the
#'   track's pseudo-axis break range in `get_continuous_norm()`; it never
#'   changes the tree coordinates. Do not use `xlim()` or `scale_x_*()` for
#'   this: those act on the shared tree x scale (upstream ggtreeExtra issues
#'   #17/#23/#35). If `axis.params` is also supplied through `...`, the
#'   user's `axis.params$limits` takes precedence.
#' @param error optional error specification. Either a single column name
#'   (a per-tip standard error; whiskers are drawn at `value - se` and
#'   `value + se` on the transformed scale) or a length-2 character vector
#'   `c("lower_col", "upper_col")` giving precomputed bounds (transformed
#'   with the same `transform`). An extra line range is drawn in the same tip
#'   region. It inherits `offset`, `pwidth` and `position` but deliberately
#'   receives neither `axis.params` nor `limits` (upstream position bug when
#'   a limits-bearing track is combined with an errorbar). The bounds are
#'   passed through the `value` channel so `geom_fruit()` normalises them to
#'   the same scale as the main bar (upstream `geom_errorbar` does not
#'   normalise `xmin`/`xmax`).
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width`, `axis.params` or `mapping`. A
#'   `mapping` supplied here is merged with the base `aes(x = value,
#'   y = label)` rather than replacing it, so `aes(colour = grp)` works
#'   alongside the tip-metric aesthetics (upstream issue #27).
#' @param palette optional named vector of colours applied to the `fill` or
#'   `colour` aesthetic of the layer.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' labs <- c("a", "b", "c", "d")
#' idx <- match(p$data$label, labs)
#' p$data$score <- ifelse(p$data$isTip, c(0.1, 0.4, 0.6, 0.9)[idx], NA_real_)
#' p$data$se <- ifelse(p$data$isTip, c(0.05, 0.05, 0.05, 0.05)[idx], NA_real_)
#' p$data$lo <- ifelse(p$data$isTip, c(0.05, 0.35, 0.55, 0.85)[idx], NA_real_)
#' p$data$hi <- ifelse(p$data$isTip, c(0.15, 0.45, 0.65, 0.95)[idx], NA_real_)
#' p + geom_tip_metric("score")
#' p + geom_tip_metric("score", transform = "log10", limits = c(0, 1))
#' p + geom_tip_metric("score", error = "se")
#' p + geom_tip_metric("score", error = c("lo", "hi"))
geom_tip_metric <- function(column, geom = ggplot2::geom_col,
                            transform = c("identity", "log10", "log2", "sqrt"),
                            limits = NULL, error = NULL, ...,
                            palette = NULL) {
    transform <- match.arg(transform)
    structure(list(column = column,
                   geom = .geom_name(rlang::enquo(geom)),
                   transform = transform,
                   limits = limits,
                   error = error,
                   palette = palette,
                   params = list(...)),
              class = "tip_metric_layer")
}

#' @method ggplot_add tip_metric_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.tip_metric_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_tip_metric() can only be added to a ggtree plot",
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

    v <- .transform_tip_values(val, object$transform)
    df <- data.frame(label = tips$label, value = v,
                     stringsAsFactors = FALSE)
    ## A tip without a value cannot be drawn; drop those rows here so ggplot
    ## does not warn about removed rows later on.
    df <- df[!is.na(df$value), , drop = FALSE]
    if (!.has_usable_values(df$value)) {
        warning("geom_tip_metric(): column `", object$column, "` has no ",
                "non-missing tip values; the layer is skipped", call. = FALSE)
        return(plot)
    }

    if (!is.null(object$error)) {
        err <- object$error
        if (!is.character(err) || !length(err) %in% c(1L, 2L)) {
            stop("`error` should be a column name or a length-2 vector of column names",
                 call. = FALSE)
        }
        if (length(err) == 1L) {
            if (!err %in% names(d)) {
                stop("error column `", err, "` was not found in the tree data",
                     call. = FALSE)
            }
            se <- tips[[err]]
            if (!is.numeric(se)) {
                stop("error column `", err, "` should be numeric", call. = FALSE)
            }
            df$xmin <- v - se
            df$xmax <- v + se
        } else {
            for (nm in err) {
                if (!nm %in% names(d)) {
                    stop("error column `", nm, "` was not found in the tree data",
                         call. = FALSE)
                }
                if (!is.numeric(tips[[nm]])) {
                    stop("error column `", nm, "` should be numeric", call. = FALSE)
                }
            }
            df$xmin <- .transform_tip_values(tips[[err[1L]]], object$transform)
            df$xmax <- .transform_tip_values(tips[[err[2L]]], object$transform)
        }
    }

    params <- object$params
    if (!is.null(object$limits)) {
        ap <- params$axis.params
        if (is.null(ap)) ap <- list()
        params$axis.params <- utils::modifyList(list(limits = object$limits), ap)
    }

    plot <- .fruit_add_tip_panel(plot, df, object$geom, params)

    if (!is.null(object$error)) {
        ## geom_fruit() only normalises the `value` column; an errorbar passed
        ## via xmin/xmax keeps raw numbers and lands off the track (verified).
        ## Feed both bounds through `value` and connect them with geom_line,
        ## so they share the main bar's normalised scale.
        keep <- c("offset", "pwidth", "position", "inherit.aes",
                  "size", "linewidth", "colour", "color", "alpha",
                  "linetype", "height", "width")
        eparams <- params[names(params) %in% keep]
        if (is.null(eparams$linewidth)) eparams$linewidth <- 0.5
        err_df <- data.frame(
            label = rep(tips$label, 2L),
            value = c(df$xmin, df$xmax),
            stringsAsFactors = FALSE
        )
        plot <- .fruit_add_tip_panel(plot, err_df, "geom_line", eparams,
                                     mapping = ggplot2::aes(group = .data$label))
    }

    if (!is.null(object$palette)) {
        mp <- params$mapping
        anames <- if (is.null(mp)) character(0) else names(mp)
        if ("colour" %in% anames || "color" %in% anames) {
            plot <- plot + ggplot2::scale_colour_manual(values = object$palette)
        } else {
            plot <- plot + ggplot2::scale_fill_manual(values = object$palette)
        }
    }
    plot
}
