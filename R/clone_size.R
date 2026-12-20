#' Clone abundance from a clonal lineage tree
#'
#' Counts the number of tips assigned to each clone. By default each tip
#' counts as one sequence or cell; supply `weight` to sum a per-tip
#' abundance column instead.
#'
#' @param x a `treedata` object, a `phylo` tree, a `ggtree` plot or a tree
#'   data frame with a clone column.
#' @param clone name of the clone column.
#' @param weight optional name of a numeric column with per-tip abundance to
#'   sum within each clone instead of counting tips.
#' @return a data frame with columns `clone`, `size` and `proportion`,
#'   sorted by decreasing size.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
#' p <- ggtree::ggtree(tr)
#' meta <- data.frame(label = tr$tip.label, clone = c("X", "X", "Y", "Y"))
#' p$data$clone <- meta$clone[match(p$data$label, meta$label)]
#' clone_size(p)
clone_size <- function(x, clone = "clone", weight = NULL) {
    d <- .clonal_tree_data(x)
    tips <- d[d$isTip, , drop = FALSE]
    if (!clone %in% names(tips)) {
        stop("column `", clone, "` was not found in the tree data",
             call. = FALSE)
    }
    if (anyNA(tips[[clone]])) {
        tips <- tips[!is.na(tips[[clone]]), , drop = FALSE]
    }
    if (!nrow(tips)) {
        return(data.frame(clone = character(0), size = numeric(0),
                          proportion = numeric(0), stringsAsFactors = FALSE))
    }
    key <- as.character(tips[[clone]])
    if (is.null(weight)) {
        counts <- as.data.frame(table(clone = key), stringsAsFactors = FALSE)
        names(counts)[2] <- "size"
    } else {
        if (!weight %in% names(tips)) {
            stop("column `", weight, "` was not found in the tree data",
                 call. = FALSE)
        }
        w <- tips[[weight]]
        if (!is.numeric(w)) {
            stop("`weight` should be a numeric column", call. = FALSE)
        }
        counts <- stats::aggregate(list(size = w),
                                   by = list(clone = key), FUN = sum)
    }
    total <- sum(counts$size)
    counts$proportion <- if (total > 0) counts$size / total else NA_real_
    counts <- counts[order(-counts$size, counts$clone), , drop = FALSE]
    rownames(counts) <- NULL
    counts
}
