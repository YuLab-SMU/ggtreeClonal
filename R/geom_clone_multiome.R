#' Multi-modal per-tip annotation tracks
#'
#' @description
#' Draws several tip-aligned tracks from a single annotation table with
#' [ggtreeExtra::geom_fruit()]. Numeric columns are drawn with `numeric_geom`
#' (bars by default); character, factor and logical columns are drawn with
#' `discrete_geom` (points by default) at a constant x, with the modality
#' value mapped to `colour` and `fill`. Each track is stacked outward using
#' `offset_base + i * (pwidth + gap)`, so all tracks stay aligned to the tips
#' without facets. Works with rectangular and circular tree layouts.
#'
#' The function only consumes the supplied table: it does not parse a
#' Seurat/SingleCellExperiment object, compute differential expression, or
#' cluster VDJ sequences. It is meant for showing clone identity, expression,
#' VDJ gene usage and CNV scores side by side on one clonal tree.
#'
#' @param data optional data.frame whose first column holds tip labels and
#'   whose remaining columns hold one modality per column. When `NULL`, the
#'   plot data of the tree is used instead (only its tip rows; all columns
#'   except `label` become modalities). Rows that do not match a tip label of
#'   the tree are ignored; a tip missing from `data` is an error.
#' @param columns character vector of modality column names to draw. `NULL`
#'   uses every column of `data` except its first (label) column. When `data`
#'   is `NULL` (read from the tree data), tree structural columns (`node`,
#'   `parent`, `x`, `y`, `isTip`, `branch`, ...) are excluded automatically;
#'   supply `columns` explicitly to draw them. The order of `columns` is the
#'   order in which the tracks are stacked.
#' @param numeric_geom geometric function used for numeric columns; defaults
#'   to [ggplot2::geom_col()]. Accepts a bare name, a call or a string, as
#'   long as the name begins with `geom_`.
#' @param discrete_geom geometric function used for character, factor and
#'   logical columns; defaults to [ggplot2::geom_point()]. Same accepted forms
#'   as `numeric_geom`.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth`, `width` or `mapping`. The special argument
#'   `gap` (default `0.02`) sets the spacing between consecutive tracks and is
#'   removed before the arguments are forwarded. A user `mapping` is merged
#'   with the base `aes(x = value, y = label)`. Do not pass `xlim()` or
#'   `scale_x_*()` here: those act on the shared tree x scale.
#' @param palette optional palette keyed by modality (column name). For a
#'   numeric column, a single colour is used as the high end of a grey-to-colour
#'   gradient. For a discrete column, supply a named vector of value-to-colour
#'   (or an unnamed vector of colours in level order). Entries may also be
#'   given with flattened names such as `state.S1`. Unspecified values receive
#'   colours from `grDevices::hcl.colors(n, palette = "Dark 3")`.
#' @param label_columns optional character vector of modalities whose values
#'   are additionally drawn as text next to their own track.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' ann <- data.frame(label = c("a", "b", "c", "d"),
#'                   score = c(0.1, 0.4, 0.6, 0.9),
#'                   state = c("S1", "S1", "S2", "S2"),
#'                   stringsAsFactors = FALSE)
#' p + geom_clone_multiome(ann)
#' p + geom_clone_multiome(ann, columns = "score")
#' p + geom_clone_multiome(ann, gap = 0.05,
#'                         label_columns = "score",
#'                         palette = list(score = "#E69F00",
#'                                        state = c(S1 = "grey50", S2 = "black")))
#' pc <- ggtree::ggtree(tr, layout = "circular")
#' pc + geom_clone_multiome(ann)
geom_clone_multiome <- function(data = NULL, columns = NULL,
                                numeric_geom = ggplot2::geom_col,
                                discrete_geom = ggplot2::geom_point,
                                ..., palette = NULL, label_columns = NULL) {
    structure(list(data = data,
                   columns = columns,
                   numeric_geom = .geom_name(rlang::enquo(numeric_geom)),
                   discrete_geom = .geom_name(rlang::enquo(discrete_geom)),
                   palette = palette,
                   label_columns = label_columns,
                   params = list(...)),
              class = "clone_multiome_layer")
}

## Fetch the palette entry for one modality, allowing both a named list and a
## named atomic vector (possibly with flattened names such as `state.S1`).
.multiome_pal_entry <- function(palette, nm) {
    if (is.null(palette)) return(NULL)
    if (nm %in% names(palette)) return(palette[[nm]])
    hit <- startsWith(names(palette), paste0(nm, "."))
    if (any(hit)) {
        entry <- palette[hit]
        names(entry) <- sub(paste0("^", nm, "\\."), "", names(entry))
        return(entry)
    }
    NULL
}

## Colours for a discrete modality, aligned to `values`.
.multiome_discrete_colors <- function(values, palette = NULL) {
    lev <- unique(as.character(values))
    if (!length(lev)) return(character(0))
    if (is.null(palette)) {
        cols <- grDevices::hcl.colors(length(lev), palette = "Dark 3")
    } else if (!is.null(names(palette)) && all(nzchar(names(palette)))) {
        idx <- match(lev, names(palette))
        cols <- unname(palette)[idx]
        miss <- is.na(cols)
        if (any(miss)) {
            cols[miss] <- grDevices::hcl.colors(sum(miss), palette = "Dark 3")
        }
    } else {
        cols <- rep(unname(palette), length.out = length(lev))
        miss <- is.na(cols) | !nzchar(as.character(cols))
        if (any(miss)) {
            cols[miss] <- grDevices::hcl.colors(sum(miss), palette = "Dark 3")
        }
    }
    unname(cols[match(as.character(values), lev)])
}

## Grey-to-colour gradient for a numeric modality, aligned to `values`.
.multiome_numeric_colors <- function(values, colour) {
    u <- unique(values)
    if (!length(u)) return(character(0))
    ramp <- grDevices::colorRampPalette(c("grey90", as.character(colour)[1L]))(
        max(length(u), 2L))
    unname(ramp[match(values, u)])
}

#' @method ggplot_add clone_multiome_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_multiome_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_multiome() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]

    if (is.null(object$data)) {
        if (!"label" %in% names(d)) {
            stop("the tree data has no `label` column", call. = FALSE)
        }
        src <- tips
        lab_col <- "label"
        labels <- tips$label
    } else {
        src <- as.data.frame(object$data)
        if (ncol(src) < 2L) {
            stop("`data` needs a label column and at least one modality column",
                 call. = FALSE)
        }
        lab_col <- names(src)[1L]
        idx <- match(tips$label, as.character(src[[lab_col]]))
        if (anyNA(idx)) {
            stop("`data` is missing tip labels: ",
                 paste(tips$label[is.na(idx)], collapse = ", "), call. = FALSE)
        }
        src <- src[idx, , drop = FALSE]
        labels <- as.character(src[[lab_col]])
    }

    cols <- object$columns
    if (is.numeric(cols)) cols <- names(src)[cols]
    if (is.null(cols)) {
        ## When reading from the tree data, exclude structural columns: they
        ## are not biological modalities and would otherwise be drawn as
        ## meaningless tracks (node/parent/x/y/branch/isTip/...).
        structural <- c("node", "parent", "branch.length", "label", "isTip",
                        "x", "y", "branch", "angle", ".panel", "xmaxtmp",
                        "branch.x", "branch.y")
        if (is.null(object$data)) {
            cols <- setdiff(names(src), union(lab_col, structural))
        } else {
            cols <- setdiff(names(src), lab_col)
        }
    }
    if (!is.character(cols) || !length(cols)) {
        stop("`columns` should name at least one modality column", call. = FALSE)
    }
    if (lab_col %in% cols) {
        stop("the label column cannot be drawn as a modality", call. = FALSE)
    }
    missing_cols <- setdiff(cols, names(src))
    if (length(missing_cols)) {
        stop("modality column(s) not found in `data`: ",
             paste(missing_cols, collapse = ", "), call. = FALSE)
    }

    lab_cols <- object$label_columns
    if (!is.null(lab_cols)) {
        if (!is.character(lab_cols) || !length(lab_cols)) {
            stop("`label_columns` should be a character vector", call. = FALSE)
        }
        bad <- setdiff(lab_cols, cols)
        if (length(bad)) {
            stop("`label_columns` must be drawn modalities: ",
                 paste(bad, collapse = ", "), call. = FALSE)
        }
    }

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

    colour_sym <- rlang::sym(".gcm_colour")
    text_sym <- rlang::sym(".gcm_text")
    identity <- ggplot2::aes(colour = I(!!colour_sym), fill = I(!!colour_sym))

    drawn <- 0L
    for (i in seq_along(cols)) {
        nm <- cols[i]
        v <- src[[nm]]

        ## A numeric modality whose tip values are all NA has nothing to draw;
        ## ggtreeExtra's geom_fruit() would fail on `!all(NA == 0)`. Skip it
        ## instead of aborting the whole layer.
        if (is.numeric(v) && !.has_usable_values(v)) {
            next
        }

        tp <- params
        tp$offset <- base_offset + drawn * (pwidth + gap)
        entry <- .multiome_pal_entry(object$palette, nm)

        if (is.numeric(v)) {
            df <- data.frame(label = labels, value = as.numeric(v),
                             stringsAsFactors = FALSE)
            mp <- NULL
            if (!is.null(entry)) {
                df[[".gcm_colour"]] <- .multiome_numeric_colors(df$value, entry)
                mp <- identity
            }
            geom <- object$numeric_geom
            track_value <- df$value
        } else {
            df <- data.frame(label = labels, value = rep(1, length(labels)),
                             stringsAsFactors = FALSE)
            df[[".gcm_colour"]] <- .multiome_discrete_colors(v, entry)
            mp <- identity
            geom <- object$discrete_geom
            track_value <- df$value
        }

        plot <- .fruit_add_tip_panel(plot, df, geom, tp, mapping = mp)
        drawn <- drawn + 1L

        if (nm %in% lab_cols) {
            tdf <- data.frame(label = labels, value = track_value,
                              stringsAsFactors = FALSE)
            tdf[[".gcm_text"]] <- as.character(v)
            plot <- .fruit_add_tip_panel(
                plot, tdf, "geom_text", tp,
                mapping = ggplot2::aes(label = !!text_sym))
        }
    }
    if (drawn == 0L) {
        warning("geom_clone_multiome(): none of the requested modalities has ",
                "non-missing tip values; the layer is skipped", call. = FALSE)
    }
    plot
}
