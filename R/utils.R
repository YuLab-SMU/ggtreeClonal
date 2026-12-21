## internal helpers ---------------------------------------------------------

.clonal_tree_data <- function(x) {
    if (inherits(x, "treedata")) {
        d <- as.data.frame(treeio::as_tibble(x))
    } else if (is.data.frame(x)) {
        d <- as.data.frame(x)
    } else if (inherits(x, "ggtree") || inherits(x, "ggplot")) {
        d <- x$data
        if (!is.data.frame(d)) {
            stop("`x` does not contain a tree data frame", call. = FALSE)
        }
        d <- as.data.frame(d)
    } else if (inherits(x, "phylo")) {
        d <- as.data.frame(treeio::as_tibble(x))
    } else {
        stop("`x` should be a treedata object, a phylo tree, a ggtree plot or a tree data frame",
             call. = FALSE)
    }
    if (is.null(d$node) || is.null(d$parent)) {
        stop("tree data should contain `node` and `parent` columns",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    if (!"label" %in% names(d)) {
        for (nm in c("label.x", "label.y")) {
            if (nm %in% names(d)) {
                d$label <- d[[nm]]
                break
            }
        }
    }
    d
}

## Extract the bare geom function name from a quosure. `ggtreeExtra::geom_fruit()`
## requires a bare name (e.g. `geom_col`), not `ggplot2::geom_col`.
.geom_name <- function(quo) {
    expr <- rlang::quo_get_expr(quo)
    name <- NULL
    if (is.character(expr) && length(expr) == 1L && !is.na(expr)) {
        name <- expr
    } else if (rlang::is_symbol(expr)) {
        name <- rlang::as_name(expr)
    } else if (rlang::is_call(expr)) {
        fn <- expr[[1L]]
        if (rlang::is_symbol(fn) &&
            rlang::as_name(fn) %in% c("::", ":::")) {
            if (length(expr) >= 3L && rlang::is_symbol(expr[[3L]])) {
                name <- rlang::as_name(expr[[3L]])
            }
        } else if (rlang::is_symbol(fn)) {
            name <- rlang::as_name(fn)
        }
    }
    if (is.null(name) || !startsWith(name, "geom_")) {
        stop("`geom` should be a ggplot2 geom function such as `geom_col()` or `ggplot2::geom_col()`, or its name as a string",
             call. = FALSE)
    }
    name
}

## Evaluate `expr` with ggplot2 attached, restoring the search path afterwards.
## `geom_fruit()` looks up the geom function by name, which requires ggplot2 to
## be attached while the layer is built.
.with_ggplot2 <- function(expr) {
    if ("package:ggplot2" %in% search()) {
        return(force(expr))
    }
    suppressPackageStartupMessages(attachNamespace("ggplot2"))
    on.exit(detach("package:ggplot2", character.only = TRUE), add = TRUE)
    force(expr)
}

## Add a layer beside the tree tips with ggtreeExtra::geom_fruit().
## `data` has `label` and `value` columns. A user-supplied `mapping` may
## arrive either in `params` (from `...`) or as the `mapping` argument; both
## are merged over the base mapping instead of replacing it, so the layer is
## never built twice with a `mapping` argument (upstream issue #27).
.fruit_add_tip_panel <- function(plot, data, geom, params = list(),
                                 mapping = NULL) {
    ## ggtreeExtra::geom_fruit() refuses a layer whose column names clash with
    ## the tree data ("the following column names are the same to tree data").
    ## `value` is a common annotation column, so use a private name when the
    ## tree already has one.
    value_col <- "value"
    if (!is.null(plot$data) && value_col %in% names(plot$data) &&
        value_col %in% names(data)) {
        value_col <- ".gc_value"
        names(data)[names(data) == "value"] <- value_col
    }
    base_mapping <- ggplot2::aes(x = !!rlang::sym(value_col),
                                 y = !!rlang::sym("label"))
    user_mapping <- NULL
    if (!is.null(params$mapping)) {
        user_mapping <- params$mapping
        params$mapping <- NULL
    }
    merged <- base_mapping
    if (!is.null(user_mapping)) {
        merged <- utils::modifyList(merged, user_mapping)
    }
    if (!is.null(mapping)) {
        merged <- utils::modifyList(merged, mapping)
    }
    ## ggtreeExtra cannot compute its pseudo axis for a line/area track: the
    ## plot builds but fails at draw time with "Problem while computing
    ## position". Drop the axis (keeping the track) and say so, instead of
    ## failing later during printing or ggsave().
    if (geom %in% c("geom_line", "geom_area")) {
        ap <- params$axis.params
        axis <- if (is.null(ap) || is.null(ap$axis)) "none" else ap$axis
        if (!identical(axis, "none")) {
            warning("a pseudo axis is not supported for `", geom,
                    "` tracks; drawing the track without an axis. ",
                    "Use `limits` alone, or a bar geom such as `geom_col`, ",
                    "if you need the axis ticks.", call. = FALSE)
            ap$axis <- "none"
            params$axis.params <- ap
        }
    }
    args <- c(list(data = data, mapping = merged,
                   geom = as.name(geom)), params)
    cl <- as.call(c(list(quote(ggtreeExtra::geom_fruit)), args))
    .with_ggplot2({
        fruit <- eval(cl, envir = baseenv())
        plot + fruit
    })
}

## TRUE when at least one value can be drawn (not missing). ggtreeExtra's
## `geom_fruit()` tests `!all(dat[[xid]] == 0)` on the value column, which
## becomes `if (NA)` -- "missing value where TRUE/FALSE needed" -- when every
## value is `NA`. Layers guard with this helper and skip drawing instead.
.has_usable_values <- function(x) {
    if (is.null(x) || !length(x)) return(FALSE)
    any(!is.na(x))
}

## One consistent message for columns that were expected but are absent.
## `where` names the object: "the tree data" for columns read off a
## `ggtree` plot, "`data`" for a table supplied by the caller.
.stop_missing_cols <- function(cols, data, where = "the tree data") {
    missing <- setdiff(cols, names(data))
    if (!length(missing)) return(invisible(NULL))
    plural <- length(missing) > 1L
    stop(if (plural) "columns " else "column ",
         paste0("`", missing, "`", collapse = ", "),
         if (plural) " were not found in " else " was not found in ",
         where, call. = FALSE)
}

## Add a manual fill/colour scale, starting a new scale layer when the plot
## already maps that aesthetic. Without this, combining two fill-mapped
## layers (for example geom_clone_shared() and geom_clone_prevalence()) makes
## the first layer's palette swallow the second one's values, which then draw
## as grey.
.add_fill_scale <- function(plot, values, name = NULL) {
    has <- any(vapply(plot$scales$scales,
                      function(s) "fill" %in% s$aesthetics, logical(1)))
    if (has) plot <- plot + ggnewscale::new_scale_fill()
    plot + ggplot2::scale_fill_manual(values = values, name = name)
}

.add_colour_scale <- function(plot, values, name = NULL) {
    has <- any(vapply(plot$scales$scales,
                      function(s) "colour" %in% s$aesthetics, logical(1)))
    if (has) plot <- plot + ggnewscale::new_scale_colour()
    plot + ggplot2::scale_colour_manual(values = values, name = name)
}

## Apply a monotone transform to numeric per-tip values. For log transforms
## the standard log is used when every value is positive; if any value is
## non-positive the whole vector uses a symlog-style transform so zeros and
## negatives stay finite. sqrt is analogous with sign(x) * sqrt(abs(x)).
.transform_tip_values <- function(x, transform = "identity") {
    x <- as.numeric(x)
    switch(transform,
        identity = x,
        log10 = if (all(x > 0, na.rm = TRUE)) {
            log10(x)
        } else {
            sign(x) * log10(abs(x) + 1)
        },
        log2 = if (all(x > 0, na.rm = TRUE)) {
            log2(x)
        } else {
            sign(x) * log2(abs(x) + 1)
        },
        sqrt = if (all(x >= 0, na.rm = TRUE)) {
            sqrt(x)
        } else {
            sign(x) * sqrt(abs(x))
        },
        stop("unsupported transform: ", transform, call. = FALSE)
    )
}

## Collapse the elements of one list-column entry into a single string.
.collapse_event <- function(x) {
    if (is.null(x) || !length(x)) {
        return("")
    }
    x <- x[!is.na(x)]
    if (!length(x)) {
        return("")
    }
    x <- as.character(x)
    x <- x[nzchar(x)]
    if (!length(x)) {
        return("")
    }
    paste(x, collapse = "; ")
}

## Path from a node up to the root (node itself first). The root is a node
## whose parent is missing or equals the node itself.
.ancestor_path <- function(node, parent_map) {
    path <- node
    cur <- node
    repeat {
        p <- parent_map[[as.character(cur)]]
        if (is.null(p) || is.na(p) || p == cur) {
            break
        }
        path <- c(path, p)
        cur <- p
        if (length(path) > length(parent_map) + 1L) {
            stop("could not find the MRCA: the tree data contains a cycle",
                 call. = FALSE)
        }
    }
    path
}

## MRCA of a set of nodes, using only the node/parent columns.
.mrca <- function(nodes, tree_data) {
    nodes <- unique(nodes[!is.na(nodes)])
    if (!length(nodes)) {
        return(NA)
    }
    parent_map <- stats::setNames(tree_data$parent, tree_data$node)
    paths <- lapply(nodes, .ancestor_path, parent_map = parent_map)
    for (cand in paths[[1L]]) {
        if (all(vapply(paths, function(p) any(p == cand), logical(1)))) {
            return(cand)
        }
    }
    NA
}

## One row per clone with its MRCA node and number of tips.
.clone_mrca_table <- function(d, clone) {
    if (!clone %in% names(d)) {
        stop("column `", clone, "` was not found in the tree data",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    tips <- d[d$isTip, , drop = FALSE]
    if (anyNA(tips[[clone]])) {
        tips <- tips[!is.na(tips[[clone]]), , drop = FALSE]
    }
    if (!nrow(tips)) {
        return(data.frame(clone = character(0), node = numeric(0),
                          size = integer(0), stringsAsFactors = FALSE))
    }
    keys <- as.character(tips[[clone]])
    clones <- unique(keys)
    nodes <- vapply(clones, function(cl) {
        nd <- .mrca(tips$node[keys == cl], d)
        if (is.na(nd)) NA_real_ else as.numeric(nd)
    }, numeric(1))
    sizes <- vapply(clones, function(cl) sum(keys == cl), integer(1))
    data.frame(clone = clones, node = nodes, size = sizes,
               stringsAsFactors = FALSE)
}
