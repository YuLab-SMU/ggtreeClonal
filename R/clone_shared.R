## Shared clones -------------------------------------------------------------

## Internal empty table with the exact schema returned by clone_shared().
.empty_shared_table <- function() {
    data.frame(clone = character(0), n_groups = integer(0),
               groups = character(0), tips = integer(0), size = integer(0),
               stringsAsFactors = FALSE)
}

## Core logic shared by clone_shared() and geom_clone_shared(). `d` is a tree
## data frame (already normalised by .clonal_tree_data() or plot$data).
## Tips with a missing clone or group value are skipped. Each clone is counted
## once per distinct group (deduplicated), so an expanded clone with several
## sequences from the same patient is not mistaken for a cross-group clone.
.shared_clone_table <- function(d, clone, groups, min_groups = 2L) {
    miss <- setdiff(c(clone, groups), names(d))
    if (length(miss)) {
        stop("column(s) `", paste(miss, collapse = "`, `"),
             "` were not found in the tree data", call. = FALSE)
    }
    if (length(min_groups) != 1L || is.na(min_groups) ||
        !is.numeric(min_groups) || min_groups < 0) {
        stop("`min_groups` should be a single non-negative number",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    tips <- d[d$isTip, , drop = FALSE]
    key <- as.character(tips[[clone]])
    grp <- as.character(tips[[groups]])
    ok <- !is.na(key) & !is.na(grp)
    key <- key[ok]
    grp <- grp[ok]
    if (!length(key)) {
        return(.empty_shared_table())
    }
    clones <- unique(key)
    n_groups <- vapply(clones, function(cl) length(unique(grp[key == cl])),
                       integer(1))
    grp_list <- vapply(clones, function(cl) {
        paste(sort(unique(grp[key == cl])), collapse = ",")
    }, character(1))
    n_tips <- vapply(clones, function(cl) sum(key == cl), integer(1))
    res <- data.frame(clone = clones, n_groups = n_groups, groups = grp_list,
                      tips = n_tips, size = n_tips, stringsAsFactors = FALSE)
    res <- res[res$n_groups >= min_groups, , drop = FALSE]
    res <- res[order(-res$n_groups, res$clone), , drop = FALSE]
    rownames(res) <- NULL
    res
}

## Tip-level clone/group information after dropping rows with missing values.
## Kept separate from the summary table so that the layer can build its
## presence matrix and its taxon links from the same filtered rows.
.shared_tip_info <- function(d, clone, groups) {
    tips <- d[d$isTip, , drop = FALSE]
    key <- as.character(tips[[clone]])
    grp <- as.character(tips[[groups]])
    ok <- !is.na(key) & !is.na(grp)
    data.frame(label = as.character(tips$label[ok]),
               .gc_clone = key[ok], .gc_group = grp[ok],
               stringsAsFactors = FALSE)
}

## Colours for shared clones plus the fixed "other" colour.
.shared_clone_palette <- function(shared, palette) {
    cols <- .clone_palette(shared, palette)
    c(cols, other = "grey80")
}

#' Clones shared across groups or patients
#'
#' @description
#' For every clone label, count in how many *distinct* `groups` values it
#' occurs among the tree tips. A clone with several sequences from the same
#' patient/disease is counted once for that group, so the result is a
#' domain-neutral measure of cross-group sharing: public CDR3 clones across
#' diseases, genotypes shared by two patients, or a barcode found in several
#' samples. Only the supplied clone and group labels are consumed; no
#' clustering or sequence-similarity computation is performed.
#'
#' @param x a `treedata` object, a `phylo` tree, a `ggtree` plot or a tree
#'   data frame with `node` and `parent` columns (see `.clonal_tree_data()`).
#' @param clone name of the column holding one clone label per tip.
#' @param groups name of the column holding the group (patient, disease,
#'   sample, ...) each tip belongs to. Required; a missing column is an error.
#' @param min_groups minimum number of distinct groups a clone must occur in
#'   to be retained (default 2, i.e. shared by at least two groups).
#' @return a data frame with columns `clone`, `n_groups`, `groups` (the
#'   comma-joined, sorted distinct group labels), `tips` (number of tips in
#'   the clone) and `size` (identical to `tips`, for reuse with the other
#'   helpers), sorted by decreasing `n_groups` and then by `clone`. When no
#'   clone passes `min_groups`, a zero-row data frame with the same columns is
#'   returned.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' labs <- c("a", "b", "c", "d")
#' idx <- match(p$data$label, labs)
#' p$data$clone <- ifelse(p$data$isTip,
#'                        c("C1", "C1", "C2", "C2")[idx], NA_character_)
#' p$data$group <- ifelse(p$data$isTip,
#'                        c("P1", "P2", "P1", "P2")[idx], NA_character_)
#' clone_shared(p)
#' clone_shared(p, min_groups = 3)
clone_shared <- function(x, clone = "clone", groups = "group",
                         min_groups = 2) {
    d <- .clonal_tree_data(x)
    .shared_clone_table(d, clone, groups, min_groups)
}

#' Tip-aligned layer for clones shared across groups or patients
#'
#' @description
#' Draws one bar per tip beside the tree with [ggtreeExtra::geom_fruit()].
#' Tips whose clone occurs in at least `min_groups` distinct `groups` values
#' are coloured by clone; every other tip is coloured `"grey80"`. Optional
#' extras are a clone-id text label beside each shared tip, a
#' presence/absence matrix attached to the returned plot, and links between
#' tips of the same shared clone in different groups.
#' Only the supplied clone and group labels are used; no clustering or
#' sequence-similarity computation is performed. Rectangular and circular
#' layouts are supported.
#'
#' @param clone name of the tree-data column holding clone labels for tips.
#' @param groups name of the tree-data column holding group labels (patient,
#'   disease, sample, ...) for tips.
#' @param min_groups minimum number of distinct groups for a clone to count
#'   as shared (default 2).
#' @param palette optional named vector mapping shared clone labels to
#'   colours. Unnamed or missing keys are filled from
#'   `grDevices::hcl.colors(n, palette = "Dark 3")`, as in
#'   [geom_clone_assignment()]. Tips outside the shared set always use
#'   `"grey80"`; this cannot be overridden through `palette`.
#' @param label logical; if `TRUE` (default) add a `geom_text` fruit track
#'   with the clone id beside every shared tip.
#' @param matrix logical; if `TRUE` attach a clone-by-group presence/absence
#'   matrix (rows = shared clones, columns = all observed groups, values 0/1)
#'   to the returned plot as `attr(p, "shared_matrix")`. Retrieve it with
#'   `attr(p, "shared_matrix")` after adding the layer. It is metadata only
#'   and is not drawn.
#' @param connect logical; if `TRUE` add [ggtree::geom_taxalink()] curves
#'   between tips of the same shared clone that belong to *different*
#'   groups. All such pairs are drawn (`utils::combn()`), which is fine for
#'   moderate clone sizes; a clone with a single tip contributes no link.
#'   Internal data columns `.gc_t1` and `.gc_t2` are used so the link data
#'   never collides with the tree's own `clone`/`group` columns.
#' @param ... additional arguments passed to [ggtreeExtra::geom_fruit()] for
#'   the bar track, such as `offset`, `pwidth` or `axis.params`. A `mapping`
#'   supplied here is merged with the base tip aesthetics; `fill` is always
#'   mapped to the shared-clone label.
#' @return a layer addable to a `ggtree` plot with `+`. When `matrix = TRUE`
#'   the plot returned by `+` carries the matrix in `attr(., "shared_matrix")`.
#' @export
#' @importFrom ggplot2 ggplot_add
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' labs <- c("a", "b", "c", "d")
#' idx <- match(p$data$label, labs)
#' p$data$clone <- ifelse(p$data$isTip,
#'                        c("C1", "C1", "C2", "C2")[idx], NA_character_)
#' p$data$group <- ifelse(p$data$isTip,
#'                        c("P1", "P2", "P1", "P2")[idx], NA_character_)
#'
#' # both clones occur in P1 and P2, so both are shared
#' clone_shared(p)
#' p + geom_clone_shared(palette = c(C1 = "#E69F00", C2 = "#56B4E9"))
#'
#' # links, labels and the clone-by-group matrix
#' q <- p + geom_clone_shared(connect = TRUE, matrix = TRUE)
#' attr(q, "shared_matrix")
#'
#' # a clone seen in only one group is grey
#' p$data$group[p$data$label == "d"] <- "P1"
#' p + geom_clone_shared(min_groups = 2)
geom_clone_shared <- function(clone = "clone", groups = "group",
                              min_groups = 2, palette = NULL,
                              label = TRUE, matrix = FALSE,
                              connect = FALSE, ...) {
    structure(list(clone = clone, groups = groups,
                   min_groups = min_groups,
                   palette = palette, label = label,
                   matrix = matrix, connect = connect,
                   params = list(...)),
              class = "clone_shared_layer")
}

#' @method ggplot_add clone_shared_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_shared_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_shared() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!"isTip" %in% names(d)) {
        d$isTip <- !(d$node %in% d$parent)
    }
    tbl <- .shared_clone_table(d, object$clone, object$groups,
                               object$min_groups)
    shared <- tbl$clone
    info <- .shared_tip_info(d, object$clone, object$groups)
    key <- ".gc_shared"
    params <- object$params

    ## One bar per tip. `key` is collision-free with the tree data (upstream
    ## geom_fruit() would otherwise create clone.x / clone.y).
    bar <- info[, c("label", ".gc_clone"), drop = FALSE]
    names(bar)[names(bar) == ".gc_clone"] <- key
    bar[[key]][!(bar[[key]] %in% shared)] <- "other"
    bar$value <- rep(1, nrow(bar))
    bar <- bar[, c("label", "value", key), drop = FALSE]

    base_offset <- if ("offset" %in% names(params)) params$offset else 0.03
    base_pwidth <- if ("pwidth" %in% names(params)) params$pwidth else 0.2
    ## geom_fruit() cannot build from a zero-row data frame, so skip the
    ## track entirely when no tip carries both a clone and a group value.
    if (nrow(bar)) {
        plot <- .fruit_add_tip_panel(plot, bar, "geom_col", params,
                                     mapping = ggplot2::aes(fill = !!rlang::sym(key)))
    }

    pal <- .shared_clone_palette(shared, object$palette)
    has_fill <- any(vapply(plot$scales$scales,
                           function(s) "fill" %in% s$aesthetics, logical(1)))
    if (nrow(bar) && !has_fill) {
        plot <- plot + ggplot2::scale_fill_manual(values = pal)
    }

    if (isTRUE(object$label)) {
        lab_df <- bar[bar[[key]] %in% shared, , drop = FALSE]
        if (nrow(lab_df)) {
            lparams <- params
            lparams$offset <- base_offset + base_pwidth + 0.02
            if (is.null(lparams$hjust)) lparams$hjust <- 0
            plot <- .fruit_add_tip_panel(
                plot, lab_df, "geom_text", lparams,
                mapping = ggplot2::aes(label = !!rlang::sym(key)))
        }
    }

    if (isTRUE(object$matrix)) {
        all_groups <- sort(unique(info$.gc_group))
        m <- matrix(0L, nrow = length(shared), ncol = length(all_groups),
                    dimnames = list(shared, all_groups))
        for (i in seq_along(shared)) {
            grp <- unique(info$.gc_group[info$.gc_clone == shared[i]])
            m[i, grp] <- 1L
        }
        attr(plot, "shared_matrix") <- m
    }

    if (isTRUE(object$connect)) {
        edges <- do.call(rbind, lapply(shared, function(cl) {
            tt <- info[info$.gc_clone == cl, , drop = FALSE]
            if (nrow(tt) < 2L) return(NULL)
            pairs <- utils::combn(seq_len(nrow(tt)), 2L)
            different <- tt$.gc_group[pairs[1L, ]] != tt$.gc_group[pairs[2L, ]]
            pairs <- pairs[, different, drop = FALSE]
            if (!ncol(pairs)) return(NULL)
            data.frame(.gc_t1 = tt$label[pairs[1L, ]],
                       .gc_t2 = tt$label[pairs[2L, ]],
                       .gc_clone = cl, stringsAsFactors = FALSE)
        }))
        if (!is.null(edges) && nrow(edges)) {
            link_params <- params[names(params) %in%
                c("colour", "color", "linewidth", "size", "alpha",
                  "linetype", "curvature", "angle")]
            link_obj <- do.call(ggtree::geom_taxalink, c(
                list(data = edges,
                     mapping = ggplot2::aes(
                         taxa1 = !!rlang::sym(".gc_t1"),
                         taxa2 = !!rlang::sym(".gc_t2"))),
                link_params))
            plot <- plot + link_obj
        }
    }
    plot
}
