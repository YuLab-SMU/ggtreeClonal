#' Label the clade of every clone
#'
#' For each clone the most recent common ancestor (MRCA) of its tips is
#' computed from the tree data and a clade label is placed at that node
#' with [ggtree::geom_cladelab()].
#'
#' @param clone name of the clone column in the tree data.
#' @param size logical; when `TRUE` the label includes the number of tips
#'   in the clone, formatted as `"<clone> (n=<tips>)"`.
#' @param ... additional arguments passed to [ggtree::geom_cladelab()].
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' meta <- data.frame(label = tr$tip.label,
#'                    clone = c("X", "X", "X", "Y"))
#' p <- ggtree::ggtree(tr)
#' p$data$clone <- meta$clone[match(p$data$label, meta$label)]
#' p + geom_clone_label(size = TRUE)
geom_clone_label <- function(clone = "clone", size = FALSE, ...) {
    structure(list(clone = clone, size = size, params = list(...)),
              class = "clone_label_layer")
}

#' @method ggplot_add clone_label_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clone_label_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_clone_label() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tbl <- .clone_mrca_table(d, object$clone)
    if (!nrow(tbl)) {
        return(plot)
    }
    labels <- tbl$clone
    if (isTRUE(object$size)) {
        labels <- paste0(tbl$clone, " (n=", tbl$size, ")")
    }
    layer <- do.call(ggtree::geom_cladelab,
                     c(list(node = tbl$node, label = labels),
                       object$params))
    plot + layer
}
