suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
    library(ggtreeExtra)
    library(treeio)
})

make_tree <- function() {
    ape::read.tree(text = "(((a:1,b:1):1,(c:1,d:1):1):1,(e:1,f:1):1);")
}

## C1 spans P1/P2/P3, C3 spans P1/P2, C2 is a private clone (P1 only).
make_plot <- function(layout = "rectangular") {
    tr <- make_tree()
    p <- ggtree(tr, layout = layout)
    labs <- c("a", "b", "c", "d", "e", "f")
    idx <- match(p$data$label, labs)
    clone <- c("C1", "C1", "C1", "C2", "C3", "C3")[idx]
    group <- c("P1", "P2", "P3", "P1", "P1", "P2")[idx]
    p$data$clone <- ifelse(p$data$isTip, clone, NA_character_)
    p$data$group <- ifelse(p$data$isTip, group, NA_character_)
    p
}

shared_layer <- function(q) {
    which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && ".gc_shared" %in% names(z$data) &&
            inherits(z$geom, "GeomCol")
    }, logical(1)))
}

link_layer <- function(q) {
    which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c(".gc_t1", ".gc_t2") %in% names(z$data))
    }, logical(1)))
}

label_layer <- function(q) {
    which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && ".gc_shared" %in% names(z$data) &&
            inherits(z$geom, "GeomText")
    }, logical(1)))
}

test_that("clone_shared accepts plot, data.frame, treedata and phylo inputs", {
    p <- make_plot()
    expect <- data.frame(
        clone = c("C1", "C3"), n_groups = c(3L, 2L),
        groups = c("P1,P2,P3", "P1,P2"), tips = c(3L, 2L),
        size = c(3L, 2L), stringsAsFactors = FALSE)
    got <- clone_shared(p)
    expect_s3_class(got, "data.frame")
    expect_equal(names(got), names(expect))
    expect_equal(got, expect)

    expect_equal(clone_shared(p$data), expect)

    tr <- make_tree()
    attr(tr, "clone") <- c("C1", "C1", "C1", "C2", "C3", "C3",
                           NA, NA, NA, NA, NA)
    attr(tr, "group") <- c("P1", "P2", "P3", "P1", "P1", "P2",
                           NA, NA, NA, NA, NA)
    expect_equal(clone_shared(tr), expect)

    ## Use a fresh phylo: attributes on the phylo would collide with the
    ## treedata columns and produce clone.x / clone.y after as_tibble().
    td <- tidytree::treedata(
        phylo = make_tree(),
        data = tibble::tibble(
            node = 1:6, label = c("a", "b", "c", "d", "e", "f"),
            clone = c("C1", "C1", "C1", "C2", "C3", "C3"),
            group = c("P1", "P2", "P3", "P1", "P1", "P2")))
    expect_equal(clone_shared(td), expect)
})

test_that("clone_shared filters by min_groups and skips missing values", {
    p <- make_plot()
    expect_equal(clone_shared(p, min_groups = 3)$clone, "C1")
    expect_error(clone_shared(p, groups = "missing"), "missing")
    expect_error(clone_shared(p, min_groups = -1), "min_groups")

    d <- p$data
    d$group[d$label == "a"] <- NA_character_
    p_na <- p
    p_na$data <- d
    ## C1 now appears only in P2 and P3.
    expect_equal(clone_shared(p_na)$n_groups, c(2L, 2L))

    d$clone[d$label == "e"] <- NA_character_
    p_na2 <- p
    p_na2$data <- d
    ## C3 lost its P1 tip, so only C1 is shared now.
    expect_equal(clone_shared(p_na2)$clone, "C1")
})

test_that("clone_shared returns a zero-row table when nothing is shared", {
    p <- make_plot()
    d <- p$data
    d$group[!is.na(d$group)] <- "P1"
    p1 <- p
    p1$data <- d
    res <- clone_shared(p1)
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 0L)
    expect_equal(names(res),
                 c("clone", "n_groups", "groups", "tips", "size"))
})

test_that("geom_clone_shared highlights shared clones and greys the others", {
    p <- make_plot()
    pal <- c(C1 = "#E69F00", C3 = "#56B4E9")
    q <- p + geom_clone_shared(palette = pal)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    bi <- shared_layer(q)
    expect_length(bi, 1)
    ld <- q$layers[[bi]]$data
    ## geom_fruit() merges the tree data into the layer data; our internal
    ## colour key must not collide with it (no `.gc_shared.x/.y`).
    expect_true(".gc_shared" %in% names(ld))
    expect_false(any(c(".gc_shared.x", ".gc_shared.y") %in% names(ld)))
    fill <- setNames(ggplot_build(q)$data[[bi]]$fill, ld$label)
    expect_equal(unname(fill[c("a", "b", "c")]), rep("#E69F00", 3))
    expect_equal(unname(fill[c("e", "f")]), rep("#56B4E9", 2))
    expect_equal(unname(fill["d"]), "grey80")

    expect_setequal(ld$.gc_shared, c("C1", "C3", "other"))
})

test_that("geom_clone_shared builds with labels, links and the matrix", {
    p <- make_plot()
    q <- p + geom_clone_shared(label = TRUE, connect = TRUE,
                               matrix = TRUE,
                               palette = c(C1 = "#E69F00",
                                           C3 = "#56B4E9"))
    expect_s3_class(ggplot_build(q), "ggplot_built")
    expect_length(label_layer(q), 1)

    li <- label_layer(q)
    expect_setequal(unique(q$layers[[li]]$data$.gc_shared),
                    c("C1", "C3"))
    expect_true(all(q$layers[[li]]$data$label %in% c("a", "b", "c", "e", "f")))

    ki <- link_layer(q)
    expect_length(ki, 1)
    edges <- q$layers[[ki]]$data
    ## C1 spans 3 groups -> 3 pairs; C3 spans 2 groups -> 1 pair.
    expect_equal(nrow(edges), 4L)
    expect_setequal(edges$.gc_clone, rep(c("C1", "C3"), c(3, 1)))
    expect_true(all(edges$.gc_t1 != edges$.gc_t2))

    m <- attr(q, "shared_matrix")
    expect_true(is.matrix(m))
    expect_equal(dim(m), c(2L, 3L))
    expect_equal(dimnames(m), list(c("C1", "C3"), c("P1", "P2", "P3")))
    expect_equal(unname(m["C1", ]), c(1L, 1L, 1L))
    expect_equal(unname(m["C3", ]), c(1L, 1L, 0L))
})

test_that("geom_clone_shared handles a plot with no shared clones", {
    p <- make_plot()
    d <- p$data
    d$group[!is.na(d$group)] <- "P1"
    p1 <- p
    p1$data <- d
    q <- p1 + geom_clone_shared(label = TRUE, connect = TRUE, matrix = TRUE)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    bi <- shared_layer(q)
    expect_equal(unique(ggplot_build(q)$data[[bi]]$fill), "grey80")
    expect_equal(nrow(attr(q, "shared_matrix")), 0L)
    expect_length(label_layer(q), 0L)
    expect_length(link_layer(q), 0L)
})

test_that("geom_clone_shared tolerates a plot with no usable tip labels", {
    p <- make_plot()
    d <- p$data
    d$clone <- NA_character_
    p_na <- p
    p_na$data <- d
    q <- p_na + geom_clone_shared(label = TRUE, connect = TRUE, matrix = TRUE)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    expect_equal(length(q$layers), length(p_na$layers))
    expect_equal(dim(attr(q, "shared_matrix")), c(0L, 0L))
})

test_that("geom_clone_shared builds on circular layouts", {
    p <- make_plot(layout = "circular")
    q <- p + geom_clone_shared(label = TRUE, connect = TRUE, matrix = TRUE)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    expect_length(ggplot_build(q)$layout$panel_params, 1)
})

test_that("geom_clone_shared validates its columns", {
    tr <- make_tree()
    p <- ggtree(tr)
    expect_error(p + geom_clone_shared(), "clone|group")
    p2 <- make_plot()
    expect_error(p2 + geom_clone_shared(groups = "missing"), "missing")
})

test_that("tip_order returns tip labels in y order and ignores node labels", {
    p <- make_plot()
    expected <- as.character(p$data$label[p$data$isTip][
        order(p$data$y[p$data$isTip])])
    expect_equal(tip_order(p), expected)
    expect_setequal(tip_order(p), c("a", "b", "c", "d", "e", "f"))

    d <- p$data
    d$label[!d$isTip] <- "Internal"
    p2 <- p
    p2$data <- d
    expect_equal(tip_order(p2), expected)
    expect_false("Internal" %in% tip_order(p2))
})

test_that("align_tip_tracks reorders layer data by an explicit order", {
    p <- make_plot()
    d <- p$data
    d$score <- ifelse(d$isTip,
                      c(6, 5, 4, 3, 2, 1)[match(d$label,
                                              c("a","b","c","d","e","f"))],
                      NA_real_)
    p$data <- d
    q <- p + geom_tip_metric("score")
    li <- length(q$layers)
    before <- q$layers[[li]]$data
    ord <- c("f", "e", "d", "c", "b", "a")
    q2 <- align_tip_tracks(q, order = ord)
    expect_s3_class(ggplot_build(q2), "ggplot_built")
    expect_equal(q2$layers[[li]]$data$label, ord)
    expect_equal(q2$layers[[li]]$data$y,
                 before$y[match(ord, before$label)])
    ## the caller's plot is not modified
    expect_equal(q$layers[[li]]$data$label, before$label)
})

test_that("align_tip_tracks supports order_by as a column or a vector", {
    p <- make_plot()
    d <- p$data
    d$score <- ifelse(d$isTip,
                      c(6, 5, 4, 3, 2, 1)[match(d$label,
                                              c("a","b","c","d","e","f"))],
                      NA_real_)
    p$data <- d
    q <- p + geom_tip_metric("score")
    li <- length(q$layers)
    expect_equal(align_tip_tracks(q, order_by = "score")$layers[[li]]$data$label,
                 c("f", "e", "d", "c", "b", "a"))
    desired <- c("f", "e", "d", "c", "b", "a")
    keys <- match(desired, tip_order(p))
    expect_equal(align_tip_tracks(q, order_by = keys
                                  )$layers[[li]]$data$label, desired)
    expect_error(align_tip_tracks(q, order_by = c(1, 2)), "one value per tip")
})

test_that("align_tip_tracks reorders annotations and their factor levels", {
    p <- make_plot()
    ann <- data.frame(label = c("a", "b", "c", "extra"), value = 1:4,
                      stringsAsFactors = FALSE)
    ann$label <- factor(ann$label)
    res <- align_tip_tracks(p,
                            order = c("c", "b", "a", "d", "e", "f"),
                            annotations = list(ann))
    expect_type(res, "list")
    expect_named(res, c("plot", "annotations"))
    expect_equal(as.character(res$annotations[[1]]$label),
                 c("c", "b", "a", "extra"))
    expect_equal(levels(res$annotations[[1]]$label),
                 c("c", "b", "a", "d", "e", "f", "extra"))
    expect_equal(res$annotations[[1]]$value, c(3L, 2L, 1L, 4L))
})

test_that("align_tip_tracks leaves layer data alone when enforce is FALSE", {
    p <- make_plot()
    d <- p$data
    d$score <- ifelse(d$isTip,
                      c(6, 5, 4, 3, 2, 1)[match(d$label,
                                              c("a","b","c","d","e","f"))],
                      NA_real_)
    p$data <- d
    q <- p + geom_tip_metric("score")
    li <- length(q$layers)
    before <- q$layers[[li]]$data
    q2 <- align_tip_tracks(q, order = c("f", "e", "d", "c", "b", "a"),
                           enforce = FALSE)
    expect_identical(q2$layers[[li]]$data, before)
})
