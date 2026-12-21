#' Clone assignment layer drawn alongside the tree tips
#'
#' @description
#' Draws per-tip clone identity and, optionally, posterior uncertainty as
#' tip-aligned layers with [ggtreeExtra::geom_fruit()]. It only consumes
#' clone labels and probabilities supplied by the caller: it does not
#' compute a posterior, cluster tips, or pair chains. Works with rectangular
#' and circular tree layouts.
#'
#' @param clone name of a tree-data column holding one clone label per tip
#'   (character or factor).
#' @param posterior optional posterior probabilities in one of three shapes:
#'   (1) a named list whose names are clones and whose elements are numeric
#'   vectors of per-tip probabilities in tip-label order; (2) a data.frame
#'   whose first column holds tip labels and whose remaining columns hold
#'   one probability vector per clone; or (3) a matrix with tip labels as
#'   rownames and clones as colnames. Rows are reordered to tip-label order
#'   for the matrix and data.frame forms. Required for `mode = "stack"` and
#'   `mode = "both"`.
#' @param mode one of `"ml"` (one bar per tip coloured by the
#'   maximum-a-posteriori clone, or by the `clone` column when `posterior`
#'   is absent), `"stack"` (one stacked probability bar per tip; requires
#'   `posterior`) or `"both"` (two tracks: `ml` plus `stack`, with the stack
#'   track offset past the ml track).
#' @param palette optional named vector mapping clone (or `<clone>__<chain>`)
#'   labels to colours. Keys may be the base clone name or the chained
#'   label; unnamed or missing entries are filled with
#'   `grDevices::hcl.colors(n, palette = "Dark 3")`. The same clone always
#'   receives the same colour in every track.
#' @param chain optional name of a tree-data column that distinguishes, for
#'   example, heavy and light chains. When given, the effective clone label
#'   becomes `<clone>__<chain>` (e.g. `"C1__IGH"`), so each chain gets its
#'   own palette key and colour.
#' @param name legend title for the fill scale (default `"Clone"`).
#' @param geom geometric function used to draw the bars; defaults to
#'   [ggplot2::geom_col()]. Accepts a bare name, a call or a string.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()],
#'   such as `offset`, `pwidth` or `axis.params`. A `mapping` supplied here
#'   is merged with the base `aes(x = value, y = label)`; `fill` is always
#'   mapped to the effective clone label.
#' @return a layer (or two, for `mode = "both"`) addable to a `ggtree` plot
#'   with `+`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' labs <- c("a", "b", "c", "d")
#' idx <- match(p$data$label, labs)
#' p$data$clone <- ifelse(p$data$isTip,
#'                        c("C1", "C1", "C2", "C2")[idx], NA_character_)
#' p$data$chain <- ifelse(p$data$isTip,
#'                        c("IGH", "IGH", "IGK", "IGK")[idx], NA_character_)
#' p + geom_clone_assignment()
#'
#' post <- matrix(c(0.9, 0.8, 0.1, 0.2,
#'                  0.1, 0.2, 0.9, 0.8), nrow = 4,
#'                dimnames = list(labs, c("C1", "C2")))
#' p + geom_clone_assignment(mode = "stack", posterior = post)
#' p + geom_clone_assignment(mode = "both", posterior = post,
#'                           palette = c(C1 = "#E69F00", C2 = "#56B4E9"))
#' p + geom_clone_assignment(chain = "chain", posterior = post)
geom_clone_assignment <- function(clone = "clone", posterior = NULL,
                                  mode = c("ml", "stack", "both"),
                                  palette = NULL, chain = NULL,
                                  geom = ggplot2::geom_col, name = "Clone",
                                  ...) {
    mode <- match.arg(mode)
    structure(list(clone = clone,
                   posterior = posterior,
                   mode = mode,
                   palette = palette,
                   chain = chain,
                   name = name,
                   geom = .geom_name(rlang::enquo(geom)),
                   params = list(...)),
              class = "clone_assignment_layer")
}

## Normalise the three accepted posterior input shapes into a tip x clone
## matrix whose rows are in tip-label order.
.clone_posterior_matrix <- function(posterior, labels) {
    if (is.matrix(posterior)) {
        m <- posterior
        if (is.null(rownames(m)) || is.null(colnames(m))) {
            stop("posterior matrix needs tip labels as rownames and clones as colnames",
                 call. = FALSE)
        }
        idx <- match(labels, rownames(m))
    } else if (is.data.frame(posterior)) {
        if (ncol(posterior) < 2L) {
            stop("posterior data.frame needs a label column and at least one clone column",
                 call. = FALSE)
        }
        m <- as.matrix(posterior[, -1L, drop = FALSE])
        dimnames(m) <- list(as.character(posterior[[1L]]),
                            names(posterior)[-1L])
        idx <- match(labels, rownames(m))
    } else if (is.list(posterior)) {
        nms <- names(posterior)
        if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
            stop("posterior list must be named by clone", call. = FALSE)
        }
        if (!all(vapply(posterior, is.numeric, logical(1)))) {
            stop("posterior list elements must be numeric", call. = FALSE)
        }
        lens <- vapply(posterior, length, integer(1))
        if (length(unique(lens)) != 1L || lens[1L] != length(labels)) {
            stop("each posterior vector must have one entry per tip",
                 call. = FALSE)
        }
        m <- do.call(cbind, posterior)
        dimnames(m) <- list(labels, nms)
        idx <- seq_along(labels)
    } else {
        stop("posterior must be a named list, a data.frame or a matrix",
             call. = FALSE)
    }
    if (anyNA(idx)) {
        stop("posterior is missing tip labels: ",
             paste(labels[is.na(idx)], collapse = ", "), call. = FALSE)
    }
    m <- m[idx, , drop = FALSE]
    storage.mode(m) <- "double"
    if (anyNA(m)) {
        stop("posterior contains missing values", call. = FALSE)
    }
    m
}

## Build a named clone -> colour vector. Keys may be chained labels or base
## clone names; missing keys are filled from a fixed palette.
.clone_palette <- function(labels, palette) {
    labels <- unique(as.character(labels))
    if (!length(labels)) return(character(0))
    if (is.null(palette)) {
        cols <- grDevices::hcl.colors(length(labels), palette = "Dark 3")
        names(cols) <- labels
        return(cols)
    }
    if (is.null(names(palette))) {
        stop("palette must be a named vector (clone -> colour)", call. = FALSE)
    }
    idx <- match(labels, names(palette))
    base <- sub("__.*$", "", labels)
    idx2 <- match(base, names(palette))
    idx[is.na(idx)] <- idx2[is.na(idx)]
    out <- unname(palette)[idx]
    miss <- is.na(out)
    if (any(miss)) {
        out[miss] <- grDevices::hcl.colors(sum(miss), palette = "Dark 3")
    }
    names(out) <- labels
    out
}

#' @method ggplot_add clone_assignment_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_assignment_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_assignment() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!object$clone %in% names(d)) {
        stop("column `", object$clone, "` was not found in the tree data",
             call. = FALSE)
    }
    tips <- d[d$isTip, , drop = FALSE]
    labels <- tips$label
    clone_lab <- as.character(tips[[object$clone]])
    chain_lab <- NULL
    if (!is.null(object$chain)) {
        if (!object$chain %in% names(d)) {
            stop("column `", object$chain, "` was not found in the tree data",
                 call. = FALSE)
        }
        chain_lab <- as.character(tips[[object$chain]])
    }
    with_chain <- function(cl) {
        cl <- as.character(cl)
        if (is.null(chain_lab)) cl else paste0(cl, "__", chain_lab)
    }

    P <- NULL
    if (!is.null(object$posterior)) {
        P <- .clone_posterior_matrix(object$posterior, labels)
    }
    if (object$mode %in% c("stack", "both") && is.null(P)) {
        stop("posterior is required for mode = \"", object$mode, "\"",
             call. = FALSE)
    }

    ## geom_fruit merges its data with the tree data by label; a fruit-data
    ## column named `clone` would collide with the tree's own `clone` column
    ## and become `clone.x`/`clone.y`. Use an internal, collision-free name.
    key <- ".gc_clone"
    params <- object$params
    base_offset <- if ("offset" %in% names(params)) params$offset else 0.03
    base_pwidth <- if ("pwidth" %in% names(params)) params$pwidth else 0.2

    ml_lab <- if (!is.null(P)) {
        with_chain(colnames(P)[max.col(P, ties.method = "first")])
    } else {
        with_chain(clone_lab)
    }
    ml_df <- data.frame(label = labels, value = rep(1, length(labels)),
                        stringsAsFactors = FALSE)
    ml_df[[key]] <- ml_lab

    all_labels <- ml_lab
    stack_df <- NULL
    if (!is.null(P)) {
        stack_df <- do.call(rbind, lapply(seq_len(ncol(P)), function(j) {
            one <- data.frame(label = labels, value = P[, j],
                              stringsAsFactors = FALSE)
            one[[key]] <- with_chain(rep(colnames(P)[j], length(labels)))
            one
        }))
        all_labels <- c(all_labels, stack_df[[key]])
    }

    pal <- .clone_palette(all_labels, object$palette)
    base_map <- ggplot2::aes(fill = !!rlang::sym(key))

    if (object$mode %in% c("ml", "both")) {
        plot <- .fruit_add_tip_panel(plot, ml_df, object$geom, params,
                                     mapping = base_map)
    }

    if (object$mode %in% c("stack", "both")) {
        sp <- params
        if (object$mode == "both") {
            sp$offset <- base_offset + base_pwidth + 0.02
        }
        sp$position <- quote(ggtreeExtra::position_stackx())
        plot <- .fruit_add_tip_panel(plot, stack_df, object$geom, sp,
                                     mapping = base_map)
    }

    plot <- plot + ggplot2::labs(fill = object$name)
    plot <- .add_fill_scale(plot, pal, object$name)
    plot
}
