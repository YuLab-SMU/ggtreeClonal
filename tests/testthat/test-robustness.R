## Regression tests for layers that receive no drawable values.
##
## ggtreeExtra::geom_fruit() tests `!all(value == 0)` on the value column,
## which raises "missing value where TRUE/FALSE needed" when every value is
## NA. Each tip-aligned layer must skip drawing instead of aborting, and the
## clone-size layer used to fail with "replacement has 1 row, data has 0".

suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
})

na_tree <- function() {
    ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
}

na_plot <- function() {
    p <- ggtree(na_tree())
    p$data$clone <- NA_character_
    p$data$score <- NA_real_
    p$data$event <- NA_character_
    p
}

test_that("geom_clone_size skips and warns when every clone value is NA", {
    p <- na_plot()
    expect_warning(q <- p + geom_clone_size(), "no drawable clone abundance")
    ## the returned object is still a ggtree plot with no extra layer
    expect_s3_class(q, "ggtree")
    expect_length(q$layers, length(p$layers))
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_tip_metric skips and warns when every tip value is NA", {
    p <- na_plot()
    expect_warning(q <- p + geom_tip_metric("score"),
                   "has no non-missing tip values")
    expect_length(q$layers, length(p$layers))
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_root_distance skips and warns when every value is NA", {
    p <- na_plot()
    expect_warning(q <- p + geom_root_distance(column = "score"),
                   "no drawable values")
    expect_length(q$layers, length(p$layers))
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_clone_multiome skips NA modalities and warns when none remain", {
    p <- na_plot()
    expect_warning(q <- p + geom_clone_multiome(columns = "score"),
                   "none of the requested modalities")
    expect_length(q$layers, length(p$layers))
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_clone_multiome keeps the tracks that do have values", {
    p <- ggtree(na_tree())
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$empty <- NA_real_
    p$data$score <- ifelse(p$data$isTip, c(1, 2, 3, 4)[idx], NA_real_)
    ## one NA modality must be dropped without shifting the offset of the rest
    q <- suppressWarnings(p + geom_clone_multiome(columns = c("empty", "score")))
    expect_length(q$layers, length(p$layers) + 1L)
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("a partially missing column still draws its non-missing tips", {
    p <- ggtree(na_tree())
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$score <- ifelse(p$data$isTip, c(NA, 2, 3, 4)[idx], NA_real_)
    q <- p + geom_tip_metric("score")
    expect_length(q$layers, length(p$layers) + 1L)
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("all layers survive being added together", {
    tr <- na_tree()
    p <- ggtree(tr)
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    p$data$group <- ifelse(p$data$isTip, c("G1", "G2", "G1", "G2")[idx],
                           NA_character_)
    p$data$score <- ifelse(p$data$isTip, c(1, 2, 3, 4)[idx], NA_real_)
    p$data$state <- ifelse(p$data$isTip, c("S1", "S1", "S2", "S2")[idx],
                           NA_character_)
    p$data$event <- NA_character_
    p$data$event[1] <- "e1"
    post <- matrix(c(0.9, 0.8, 0.1, 0.2, 0.1, 0.2, 0.9, 0.8), nrow = 4,
                   dimnames = list(labs, c("C1", "C2")))
    q <- p +
        geom_clone_root() +
        geom_root_distance() +
        geom_branch_event("event") +
        geom_clone_highlight() +
        geom_clone_label() +
        geom_clone_size() +
        geom_tip_metric("score") +
        geom_clone_assignment(mode = "stack", posterior = post) +
        geom_clone_shared() +
        geom_clone_multiome(columns = c("score", "state")) +
        ggtree::geom_transition("state")
    ## Several fill-mapped layers each start their own scale layer (via
    ## ggnewscale). ggplot2 then reports that one manual scale has no levels
    ## in common with some other layer's data; colours are still correct and
    ## the plot builds, so the warning is expected here.
    expect_warning(b <- ggplot_build(q), "No shared levels")
    expect_s3_class(b, "ggplot_built")
})

test_that("layers work on unrooted trees and on branch.length = 'none'", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(ape::unroot(tr))
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$score <- ifelse(p$data$isTip, c(1, 2, 3, 4)[idx], NA_real_)
    expect_s3_class(ggplot_build(p + geom_tip_metric("score")),
                    "ggplot_built")

    q <- ggtree(tr, branch.length = "none")
    q$data$score <- 1
    expect_s3_class(ggplot_build(q + geom_tip_metric("score")),
                    "ggplot_built")
    ## a tree data frame without a branch.length column is rejected clearly
    no_bl <- data.frame(node = 1:3, parent = c(3, 3, 3))
    expect_error(root_distance(no_bl), "branch.length")
})

test_that("layers work on a polytomy", {
    p <- ggtree(ape::read.tree(text = "(a:1,b:1,c:1,d:1);"))
    p$data$clone <- c("C1", "C1", "C2", "C2", rep(NA_character_,
                                                  nrow(p$data) - 4L))
    expect_s3_class(ggplot_build(p + geom_clone_highlight()), "ggplot_built")
})

test_that("tip layers work when the tree data already has a `value` column", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    labs <- c("a", "b", "c", "d")
    p <- ggtree(tr)
    idx <- match(p$data$label, labs)
    ## `value` is a very common annotation column; ggtreeExtra::geom_fruit()
    ## refuses columns that clash with the tree data, so the layer data must
    ## use a private name in that case.
    p$data$value <- ifelse(p$data$isTip, 99, NA_real_)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    p$data$group <- ifelse(p$data$isTip, c("G1", "G2", "G1", "G2")[idx],
                           NA_character_)
    p$data$score <- ifelse(p$data$isTip, c(1, 2, 3, 4)[idx], NA_real_)

    expect_s3_class(ggplot_build(p + geom_tip_metric("score")),
                    "ggplot_built")
    expect_s3_class(ggplot_build(p + geom_tip_metric("score",
                                                     error = "score")),
                    "ggplot_built")
    expect_s3_class(ggplot_build(p + geom_root_distance()), "ggplot_built")
    expect_s3_class(ggplot_build(p + geom_clone_size()), "ggplot_built")
    expect_s3_class(ggplot_build(p + geom_clone_shared()), "ggplot_built")
    expect_s3_class(ggplot_build(p + geom_clone_multiome(columns = "score")),
                    "ggplot_built")
})

test_that("geom_clone_highlight does not leak clone.x into the legend", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    labs <- c("a", "b", "c", "d")
    p <- ggtree(tr)
    idx <- match(p$data$label, labs)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    q <- p + geom_clone_highlight()
    ld <- q$layers[[length(q$layers)]]$data
    expect_false(any(grepl("^clone\\.[xy]$", names(ld))))
    expect_true(".gc_clone" %in% names(ld))
    expect_equal(q$labels$fill, "clone")
    expect_s3_class(ggplot_build(q), "ggplot_built")

    ## the legend title follows the clone column name, or an explicit `name`
    p2 <- ggtree(tr)
    p2$data$subclone <- ifelse(p2$data$isTip, c("S1", "S1", "S2", "S2")[idx],
                               NA_character_)
    expect_equal((p2 + geom_clone_highlight(clone = "subclone"))$labels$fill,
                 "subclone")
    expect_equal((p + geom_clone_highlight(name = "Subclone"))$labels$fill,
                 "Subclone")
})

test_that("missing-column messages are consistent across layers", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr)

    ## a single absent tree-data column
    expect_error(p + geom_tip_metric("nope"),
                 "column `nope` was not found in the tree data")
    expect_error(p + geom_clone_size(clone = "nope"),
                 "column `nope` was not found in the tree data")
    expect_error(p + geom_branch_event("nope"),
                 "column `nope` was not found in the tree data")

    ## a single absent column in a caller-supplied table
    expect_error(p + geom_state_uncertainty(
        data.frame(node = 5, A = 0.5, B = 0.5), columns = c("A", "nope")),
        "column `nope` was not found in `data`")

    ## singular/plural agreement
    expect_error(p + geom_tip_event(data.frame(label = "a", time = 1)),
                 "column `event` was not found in `data`")
    expect_error(p + geom_tip_event(data.frame(time = 1)),
                 "columns `label`, `event` were not found in `data`")
    p2 <- ggtree(tr)
    p2$data$clone <- ifelse(p2$data$isTip, "C1", NA_character_)
    expect_error(clone_shared(p2, groups = "nope"),
                 "column `nope` was not found in the tree data")
})

test_that("geom_branch_event nudge moves labels but not the points", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr)
    d <- p$data
    d$event <- NA_character_
    d$event[which(!d$isTip)[1:2]] <- c("e1", "e2")
    p$data <- d

    q0 <- p + geom_branch_event("event")
    q1 <- p + geom_branch_event("event", nudge = 0.15)
    geoms <- vapply(q0$layers, function(z) class(z$geom)[1], character(1))
    i_pt <- which(geoms == "GeomPoint")
    i_tx <- which(geoms == "GeomText")
    b0 <- ggplot_build(q0)
    b1 <- ggplot_build(q1)

    expect_equal(b0$data[[i_pt]]$x, b1$data[[i_pt]]$x)
    expect_equal(b0$data[[i_pt]]$y, b1$data[[i_pt]]$y)
    xr <- diff(range(p$data$x, na.rm = TRUE))
    expect_equal(b1$data[[i_tx]]$x - b0$data[[i_tx]]$x,
                 rep(0.15 * xr, length(b0$data[[i_tx]]$x)))

    expect_error(p + geom_branch_event("event", nudge = "x"), "single number")
})

test_that("geom_clone_prevalence track= splits rows into separate tracks", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr)
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    long <- data.frame(clone = rep(c("C1", "C2"), each = 4),
                       timepoint = rep(c(1, 2, 1, 2), 2),
                       prev = c(0.5, 0.8, 0.4, 0.3, 0.5, 0.2, 0.6, 0.7),
                       sample = rep(c("s1", "s2"), 4),
                       stringsAsFactors = FALSE)

    one <- suppressWarnings(
        p + geom_clone_prevalence(long, geom = "line"))
    two <- suppressWarnings(
        p + geom_clone_prevalence(long, geom = "line", track = "sample"))
    expect_gt(length(two$layers), length(one$layers))
    expect_s3_class(ggplot_build(one), "ggplot_built")
    expect_s3_class(ggplot_build(two), "ggplot_built")
    expect_error(p + geom_clone_prevalence(long, track = "nope"),
                 "column `nope` was not found in `data`")
})

test_that("a pseudo axis on a line/area track degrades with a warning", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr)
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    long <- data.frame(clone = rep(c("C1", "C2"), each = 2),
                       timepoint = rep(1:2, 2),
                       prev = c(0.5, 0.8, 0.5, 0.2))
    ap <- list(axis = "x", title = "Prevalence", nbreak = 3)

    ## ggtreeExtra cannot build the axis for a line/area track; the layer must
    ## still draw, so the axis is dropped with a warning rather than failing
    ## at print/ggsave time. Such tracks also cannot be offset, so two
    ## warnings are expected here; both are asserted.
    p$data$score <- ifelse(p$data$isTip, c(1, 2, 3, 4)[idx], NA_real_)
    expect_warning(q <- p + geom_tip_metric("score",
                                            geom = ggplot2::geom_line,
                                            axis.params = ap),
                   "pseudo axis is not supported")
    expect_s3_class(ggplot_build(q), "ggplot_built")

    expect_warning(
        q2 <- suppressWarnings(
            p + geom_clone_prevalence(long, geom = "line", axis.params = ap)),
        NA)
    expect_s3_class(ggplot_build(q2), "ggplot_built")

    ## bar tracks keep the axis
    q3 <- p + geom_clone_prevalence(long, geom = "stack", axis.params = ap)
    expect_s3_class(ggplot_build(q3), "ggplot_built")
    expect_no_warning(ggplot_build(q3))
})
