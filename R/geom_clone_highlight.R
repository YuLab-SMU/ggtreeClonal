#' Highlight the clade of every clone
#'
#' For each clone the most recent common ancestor (MRCA) of its tips is
#' computed from the tree data and the corresponding clade is highlighted
#' with [ggtree::geom_hilight()].
#'
#' @param clone name of the clone column in the tree data.
#' @param mapping optional ggplot2 aesthetic mapping, merged over the
#'   default `aes(node = node, fill = .gc_clone)`.
#' @param name legend title for the fill scale; defaults to the `clone`
#'   column name.
#' @param ... additional arguments passed to [ggtree::geom_hilight()], for
#'   example `alpha`.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' meta <- data.frame(label = tr$tip.label,
#'                    clone = c("X", "X", "X", "Y"))
#' p <- ggtree::ggtree(tr)
#' p$data$clone <- meta$clone[match(p$data$label, meta$label)]
#' p + geom_clone_highlight()
geom_clone_highlight <- function(clone = "clone", mapping = NULL,
                                 name = clone, ...) {
    structure(list(clone = clone, mapping = mapping, name = name,
                   params = list(...)),
              class = "clone_highlight_layer")
}

#' @method ggplot_add clone_highlight_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_highlight_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_highlight() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tbl <- .clone_mrca_table(d, object$clone)
    if (!nrow(tbl)) {
        return(plot)
    }
    ## geom_hilight() merges its data with the tree data. Naming this column
    ## `clone` collides with the tree's own clone column, which becomes
    ## `clone.x`/`clone.y` and leaks into the legend title ("clone.x"). Keep
    ## the mapping on an internal name and set the title explicitly.
    df <- tbl[, c("clone", "node"), drop = FALSE]
    names(df)[names(df) == "clone"] <- ".gc_clone"
    base <- ggplot2::aes(node = !!rlang::sym("node"),
                         fill = !!rlang::sym(".gc_clone"))
    if (!is.null(object$mapping)) {
        base <- utils::modifyList(base, object$mapping)
    }
    layer <- do.call(ggtree::geom_hilight,
                     c(list(data = df, mapping = base), object$params))
    out <- suppressMessages(plot + layer)
    if (!is.null(object$name)) {
        out <- out + ggplot2::labs(fill = object$name)
    }
    out
}
