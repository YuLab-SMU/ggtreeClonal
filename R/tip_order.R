## Tip order -----------------------------------------------------------------

## Reorder a data frame's rows so that labels follow `order`. Rows whose
## label is not in `order` are kept at the end, in their original relative
## order, so no row is ever dropped. Factor labels get their levels reordered
## to put the requested labels first as well.
.reorder_rows_by_labels <- function(df, order) {
    if (is.null(df) || !is.data.frame(df) || is.null(df$label)) {
        return(df)
    }
    ord <- as.character(order)
    idx <- match(ord, as.character(df$label))
    idx <- idx[!is.na(idx)]
    extra <- setdiff(seq_len(nrow(df)), idx)
    out <- df[c(idx, extra), , drop = FALSE]
    rownames(out) <- NULL
    if (is.factor(out$label)) {
        lv <- levels(out$label)
        out$label <- factor(out$label,
                            levels = c(ord, setdiff(lv, ord)))
    }
    out
}

## Derive a tip order from a column of plot$data (when `key` is a single
## column name present there) or from a user-supplied vector of sort keys.
## The keys are taken in the current tip order from tip_order(), so both
## forms produce labels in ascending key order; missing keys go last.
.order_by_key <- function(p, key) {
    d <- p$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("`order_by` needs a ggtree plot with tree data", call. = FALSE)
    }
    labs <- tip_order(p)
    if (!length(labs)) {
        return(character(0))
    }
    if (is.character(key) && length(key) == 1L && key %in% names(d)) {
        tipdf <- d
        if (!is.null(d$isTip)) tipdf <- d[d$isTip, , drop = FALSE]
        tipdf <- tipdf[base::order(tipdf$y), , drop = FALSE]
        keep <- !is.na(tipdf$label)
        labs <- as.character(tipdf$label[keep])
        vals <- tipdf[[key]][keep]
    } else {
        vals <- key
    }
    if (length(vals) != length(labs)) {
        stop("`order_by` should have one value per tip", call. = FALSE)
    }
    labs[base::order(vals, seq_along(vals))]
}

#' Tip order shared by tracks and annotations
#'
#' @description
#' Returns the tip labels of a `ggtree` plot in ascending `y` order. This is
#' the canonical order used by fruit tracks and external annotation tables:
#' aligning both to it keeps every track and every annotation beside the same
#' tip regardless of the tree layout or of how the layers were added.
#'
#' @param p a `ggtree` plot.
#' @return a character vector of tip labels ordered by `y`, with missing
#'   labels removed. If the plot has no tips (or no labels), `character(0)`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' tip_order(p)
tip_order <- function(p) {
    if (is.null(p) || is.null(p$data) || !is.data.frame(p$data)) {
        return(character(0))
    }
    d <- p$data
    if (is.null(d$y) || is.null(d$label)) {
        return(character(0))
    }
    if (!is.null(d$isTip)) {
        d <- d[d$isTip, , drop = FALSE]
    }
    if (!nrow(d)) {
        return(character(0))
    }
    labs <- d$label[base::order(d$y)]
    labs <- labs[!is.na(labs)]
    as.character(labs)
}

#' Align fruit tracks and annotations to a common tip order
#'
#' @description
#' Reorders the `data` of every existing plot layer that carries a `label`
#' column, and optionally reorders a list of annotation data frames the same
#' way. The tree's `y` coordinates are never touched: fruit/extra layers merge
#' their data with the tree by label when the plot is built, so changing only
#' the row order sets the stacking/drawing order without moving anything.
#'
#' @param p a `ggtree` plot, possibly with fruit tracks already added.
#' @param order explicit tip order as a character vector. When `NULL`
#'   (default), `tip_order(p)` is used, unless `order_by` is supplied.
#' @param order_by optional sort key: either the name of a column in
#'   `p$data` (a single string, whose tip values are read and sorted), or a
#'   vector with one value per tip in the current `tip_order(p)` sequence.
#'   Ignored when `order` is given explicitly. Missing keys sort last.
#' @param annotations optional list of data frames, each containing a
#'   `label` column. Each table is reordered to `order` and returned; if
#'   `label` is a factor its levels are reordered too. When `NULL`, no
#'   annotation table is returned.
#' @param enforce logical; if `TRUE` (default), reorder the `data` of every
#'   layer that is a data frame with a `label` column. Layers without a
#'   `label` column are left untouched. If `FALSE`, layer data are not
#'   changed (annotations are still reordered when supplied).
#' @return the plot with reordered layer data, or, when `annotations` is
#'   supplied, `list(plot = p, annotations = <reordered tables>)`.
#' @details
#' Labels in a layer or annotation that are absent from `order` are kept at
#' the end of the table in their original relative order; no row is dropped.
#' Only row (and factor-level) order changes: the `y` column of the tree and
#' of the layers is deliberately left as it is, because it is a tree
#' coordinate. Duplicate labels keep their first occurrence in `order`; any
#' further copies are treated as "not in order" and moved to the end.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' d <- p$data
#' d$score <- ifelse(d$isTip, c(4, 3, 2, 1)[match(d$label, c("a","b","c","d"))],
#'                   NA_real_)
#' p$data <- d
#' tip_order(p)
#'
#' # add a layer, then force its rows into a different order
#' q <- p + geom_tip_metric("score")
#' q2 <- align_tip_tracks(q, order = c("d", "c", "b", "a"))
#' q2$layers[[length(q2$layers)]]$data$label
#'
#' # sort by a tree-data column instead
#' q3 <- align_tip_tracks(q, order_by = "score")
#' q3$layers[[length(q3$layers)]]$data$label
#'
#' # annotations are reordered alongside the plot
#' ann <- data.frame(label = c("a", "b", "c", "d"), score = 1:4)
#' res <- align_tip_tracks(q, order = c("d", "c", "b", "a"),
#'                         annotations = list(ann))
#' res$annotations[[1]]$label
align_tip_tracks <- function(p, order = NULL, order_by = NULL,
                             annotations = NULL, enforce = TRUE) {
    if (is.null(order)) {
        order <- if (!is.null(order_by)) .order_by_key(p, order_by) else
            tip_order(p)
    }
    order <- as.character(order)

    if (isTRUE(enforce)) {
        ## ggplot2 4 ggplot objects are S7 with reference semantics: nested
        ## `p$layers[[i]]$data <- ...` would also change the caller's plot.
        ## Work on an explicit copy so the input is left untouched.
        p <- unserialize(serialize(p, NULL))
        for (i in seq_along(p$layers)) {
            ld <- p$layers[[i]]$data
            if (is.data.frame(ld) && "label" %in% names(ld)) {
                p$layers[[i]]$data <- .reorder_rows_by_labels(ld, order)
            }
        }
    }

    if (!is.null(annotations)) {
        if (!is.list(annotations)) {
            stop("`annotations` should be a list of data frames",
                 call. = FALSE)
        }
        annotations <- lapply(annotations, .reorder_rows_by_labels,
                              order = order)
    }

    if (is.null(annotations)) p else list(plot = p, annotations = annotations)
}
