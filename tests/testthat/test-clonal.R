suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
})

make_tree <- function() {
    ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
}

make_clone_plot <- function() {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label,
                   clone = c("X", "X", "X", "Y"))
    p
}

test_that("shm_load computes root distances from branch lengths", {
    tr <- make_tree()
    res <- shm_load(tr)
    expect_s3_class(res, "data.frame")
    expect_true(all(c("node", "parent", "label", "isTip", "shm") %in%
                    names(res)))
    tips <- res[res$isTip, , drop = FALSE]
    shm <- setNames(tips$shm, tips$label)
    expect_equal(shm[["a"]], 2)
    expect_equal(shm[["b"]], 3)
    expect_equal(shm[["c"]], 2)
    expect_equal(shm[["d"]], 3)
    expect_equal(min(res$shm), 0)
})

test_that("shm_load works on a ggtree plot and a treedata", {
    tr <- make_tree()
    p <- ggtree(tr)
    res <- shm_load(p)
    expect_equal(sum(res$shm), sum(shm_load(tr)$shm))
    td <- tidytree::treedata(phylo = tr,
                             data = tibble::tibble(node = 1:4,
                                                   label = tr$tip.label,
                                                   clone = c("X", "X", "Y", "Y")))
    res2 <- shm_load(td)
    expect_equal(sum(res2$shm), sum(res$shm))
})

test_that("shm_load rejects data without branch lengths", {
    d <- data.frame(node = 1:3, parent = c(3, 3, 3))
    expect_error(shm_load(d), "branch.length")
})

test_that("clone_size counts tips per clone", {
    p <- make_clone_plot()
    cs <- clone_size(p)
    expect_equal(cs$clone, c("X", "Y"))
    expect_equal(cs$size, c(3, 1))
    expect_equal(cs$proportion, c(3 / 4, 1 / 4))
})

test_that("clone_size can sum a weight column", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label,
                   clone = c("X", "X", "Y", "Y"),
                   n = c(1, 3, 2, 4))
    cs <- clone_size(p, weight = "n")
    expect_equal(cs$size, c(6, 4))
})

test_that("clone_size rejects a missing clone column", {
    expect_error(clone_size(ggtree(make_tree())), "clone")
})

test_that("geom_germline marks the root node", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + geom_germline()
    expect_true(length(q$layers) > length(p$layers))
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomPoint", geoms)))
    expect_true(any(grepl("GeomText", geoms)))
    pt <- q$layers[[which(grepl("GeomPoint", geoms))]]$data
    root <- p$data$node[p$data$parent == p$data$node]
    expect_equal(pt$node, root)
})

test_that("geom_germline can draw only the marker or use a given node", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + geom_germline(label = NULL)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_false(any(grepl("GeomText", geoms)))

    q2 <- p + geom_germline(node = 1)
    pt <- q2$layers[[which(grepl("GeomPoint",
        vapply(q2$layers, function(z) class(z$geom)[1], character(1))))]]$data
    expect_equal(pt$node, 1L)
})

test_that("geom_germline uses a node labelled Germline when present", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$label[d$node == 1] <- "Germline"
    p$data <- d
    q <- p + geom_germline()
    pt <- q$layers[[which(grepl("GeomPoint",
        vapply(q$layers, function(z) class(z$geom)[1], character(1))))]]$data
    expect_equal(pt$node, 1L)
})

test_that("geom_isotype draws one segment per state change", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$isotype <- "IgM"
    root <- d$node[d$parent == d$node]
    kids <- setdiff(d$node[d$parent == root], root)
    clade <- c(kids[1], d$node[d$parent == kids[1]])
    d$isotype[d$node %in% clade] <- "IgG1"
    p$data <- d
    q <- p + geom_isotype("isotype")
    seg <- q$layers[[length(q$layers)]]$data
    expect_equal(nrow(seg), 1)
    expect_equal(seg$.from, "IgM")
    expect_equal(seg$.to, "IgG1")
    built <- ggplot_build(q)$data[[length(q$layers)]]
    expect_equal(nrow(built), 1)
    expect_true(all(is.finite(built$xend)))
})

test_that("geom_isotype supports curves and labels", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$isotype <- "IgM"
    root <- d$node[d$parent == d$node]
    kids <- setdiff(d$node[d$parent == root], root)
    clade <- c(kids[1], d$node[d$parent == kids[1]])
    d$isotype[d$node %in% clade] <- "IgG1"
    p$data <- d
    q <- p + geom_isotype("isotype", geom = "curve", label = TRUE)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomCurve", geoms)))
    expect_true(any(grepl("GeomText", geoms)))
})

test_that("geom_isotype rejects a missing trait", {
    p <- ggtree(make_tree())
    expect_error(p + geom_isotype("not_a_column"), "not found")
})

test_that("geom_mutation_site marks and labels only non-empty sites", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$site <- NA_character_
    d$site[1] <- "A123G"
    d$site[2] <- "C456T"
    p$data <- d
    q <- p + geom_mutation_site("site")
    b <- ggplot_build(q)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    pt_i <- which(grepl("GeomPoint", geoms))
    pt <- b$data[[pt_i]]
    expect_equal(nrow(pt), 2)
    txt <- b$data[[which(grepl("GeomText", geoms))]]
    expect_true(all(c("A123G", "C456T") %in% txt$label))
})

test_that("geom_mutation_site can be point-only and errors on missing column", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$site <- NA_character_
    d$site[1] <- "A123G"
    p$data <- d
    q <- p + geom_mutation_site("site", label = FALSE)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_false(any(grepl("GeomText", geoms)))
    expect_error(ggtree(tr) + geom_mutation_site("missing"), "missing")
})

test_that("facet_shm aligns a panel with the tree tips", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + facet_shm()
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    expect_equal(levels(q$data$.panel), c("Tree", "SHM"))
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$shm[match(c("a", "b", "c", "d"), ld$label)],
                 c(2, 3, 2, 3))
})

test_that("facet_shm accepts a column from the tree data", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label, my_shm = c(10, 20, 30, 40))
    q <- p + facet_shm(column = "my_shm")
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$my_shm[match(c("a", "b", "c", "d"), ld$label)],
                 c(10, 20, 30, 40))
    expect_error(ggtree(tr) + facet_shm(column = "missing"), "missing")
})

test_that("facet_clone_size aligns clone abundance with the tree tips", {
    p <- make_clone_plot()
    q <- p + facet_clone_size()
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    expect_equal(levels(q$data$.panel), c("Tree", "Clone size"))
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$size[match(c("a", "b", "c", "d"), ld$label)],
                 c(3, 3, 3, 1))
})

test_that("facet_clone_size supports weights and validates its column", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label,
                   clone = c("X", "X", "Y", "Y"),
                   n = c(1, 3, 2, 4))
    q <- p + facet_clone_size(weight = "n")
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$size[match(c("a", "b", "c", "d"), ld$label)],
                 c(4, 4, 6, 6))
    expect_error(ggtree(tr) + facet_clone_size(), "clone")
})

test_that("clonal layers compose in one plot", {
    p <- make_clone_plot()
    q <- p + geom_germline() + facet_shm() + facet_clone_size()
    expect_s3_class(ggplot_build(q), "ggplot_built")
})
