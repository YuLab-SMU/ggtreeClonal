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

make_split_clone_plot <- function() {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label,
                   clone = c("X", "X", "Y", "Y"))
    p
}

layer_geoms <- function(q) {
    vapply(q$layers, function(z) class(z$geom)[1], character(1))
}

test_that("root_distance computes root distances from branch lengths", {
    tr <- make_tree()
    res <- root_distance(tr)
    expect_s3_class(res, "data.frame")
    expect_true(all(c("node", "parent", "label", "isTip", "distance") %in%
                    names(res)))
    tips <- res[res$isTip, , drop = FALSE]
    dist <- setNames(tips$distance, tips$label)
    expect_equal(dist[["a"]], 2)
    expect_equal(dist[["b"]], 3)
    expect_equal(dist[["c"]], 2)
    expect_equal(dist[["d"]], 3)
    expect_equal(min(res$distance), 0)
})

test_that("root_distance works on a ggtree plot and a treedata", {
    tr <- make_tree()
    p <- ggtree(tr)
    res <- root_distance(p)
    expect_equal(sum(res$distance), sum(root_distance(tr)$distance))
    td <- tidytree::treedata(phylo = tr,
                             data = tibble::tibble(node = 1:4,
                                                   label = tr$tip.label,
                                                   clone = c("X", "X", "Y", "Y")))
    res2 <- root_distance(td)
    expect_equal(sum(res2$distance), sum(res$distance))
})

test_that("root_distance rejects invalid tree data", {
    d <- data.frame(node = 1:3, parent = c(3, 3, 3))
    expect_error(root_distance(d), "branch.length")

    d_na <- data.frame(node = 1:3, parent = c(3, 3, 3),
                       branch.length = c(1, NA, 1))
    expect_error(root_distance(d_na), "missing values")

    d_cycle <- data.frame(node = 1:3, parent = c(2, 1, 3),
                          branch.length = c(1, 1, 1))
    expect_error(root_distance(d_cycle), "disconnected|cycle")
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

test_that("geom_clone_root marks the root node", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + geom_clone_root()
    expect_true(length(q$layers) > length(p$layers))
    geoms <- layer_geoms(q)
    expect_true(any(grepl("GeomPoint", geoms)))
    expect_true(any(grepl("GeomText", geoms)))
    pt <- q$layers[[which(grepl("GeomPoint", geoms))]]$data
    root <- p$data$node[p$data$parent == p$data$node]
    expect_equal(pt$node, root)
    txt <- q$layers[[which(grepl("GeomText", geoms))]]
    expect_equal(txt$aes_params$label, "Root")
})

test_that("geom_clone_root can draw only the marker or use a given node", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + geom_clone_root(label = NULL)
    geoms <- layer_geoms(q)
    expect_false(any(grepl("GeomText", geoms)))

    q2 <- p + geom_clone_root(node = 6)
    pt <- q2$layers[[which(grepl("GeomPoint", layer_geoms(q2)))]]$data
    expect_equal(pt$node, 6L)
})

test_that("geom_clone_root prefers a node labelled like `label` and falls back to the root", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$label[d$node == 6] <- "Root"
    p2 <- p
    p2$data <- d
    q <- p2 + geom_clone_root()
    pt <- q$layers[[which(grepl("GeomPoint", layer_geoms(q)))]]$data
    expect_equal(pt$node, 6L)

    d$label[d$node == 6] <- "MRCA"
    p3 <- p
    p3$data <- d
    q2 <- p3 + geom_clone_root(label = "MRCA")
    pt2 <- q2$layers[[which(grepl("GeomPoint", layer_geoms(q2)))]]$data
    expect_equal(pt2$node, 6L)

    q3 <- p3 + geom_clone_root(label = "not-found")
    root <- p$data$node[p$data$parent == p$data$node]
    pt3 <- q3$layers[[which(grepl("GeomPoint", layer_geoms(q3)))]]$data
    expect_equal(pt3$node, root)
})

test_that("geom_clone_root errors when the node is ambiguous", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$label[d$node %in% c(6, 7)] <- "Root"
    p$data <- d
    expect_error(p + geom_clone_root(), "single")
    expect_error(ggtree(tr) + geom_clone_root(node = 999), "single")
})

test_that("geom_clone_root merges label_args over its defaults", {
    tr <- make_tree()
    q <- ggtree(tr) +
        geom_clone_root(label_args = list(vjust = -2, colour = "red"))
    txt <- q$layers[[which(grepl("GeomText", layer_geoms(q)))]]
    expect_equal(txt$aes_params$vjust, -2)
    expect_equal(txt$aes_params$colour, "red")
})

test_that("geom_branch_event marks and labels only non-empty events", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$event <- NA_character_
    d$event[1] <- "A123G"
    d$event[2] <- "C456T"
    p$data <- d
    q <- p + geom_branch_event()
    b <- ggplot_build(q)
    geoms <- layer_geoms(q)
    pt <- b$data[[which(grepl("GeomPoint", geoms))]]
    expect_equal(nrow(pt), 2)
    txt <- b$data[[which(grepl("GeomText", geoms))]]
    expect_true(all(c("A123G", "C456T") %in% txt$label))
})

test_that("geom_branch_event can be point-only and errors on missing column", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$event <- NA_character_
    d$event[1] <- "A123G"
    p$data <- d
    q <- p + geom_branch_event("event", label = FALSE)
    geoms <- layer_geoms(q)
    expect_false(any(grepl("GeomText", geoms)))
    expect_error(ggtree(tr) + geom_branch_event("missing"), "missing")

    p0 <- ggtree(tr)
    d0 <- p0$data
    d0$event <- NA_character_
    p0$data <- d0
    q0 <- p0 + geom_branch_event("event")
    expect_equal(length(q0$layers), length(p0$layers))
})

test_that("geom_branch_event collapses list-column entries", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$events <- vector("list", nrow(d))
    d$events[[1]] <- c("A123G", "C456T")
    d$events[[2]] <- c(NA, "")
    d$events[[3]] <- c("G78A", NA_character_, "T9C")
    d$events[[4]] <- character(0)
    p$data <- d
    q <- p + geom_branch_event("events")
    b <- ggplot_build(q)
    geoms <- layer_geoms(q)
    pt <- b$data[[which(grepl("GeomPoint", geoms))]]
    expect_equal(nrow(pt), 2)
    txt <- b$data[[which(grepl("GeomText", geoms))]]
    expect_true(all(c("A123G; C456T", "G78A; T9C") %in% txt$label))
})

test_that("ggtree::geom_transition draws discrete state transitions", {
    tr <- make_tree()
    p <- ggtree(tr)
    d <- p$data
    d$state <- "A"
    root <- d$node[d$parent == d$node]
    kids <- setdiff(d$node[d$parent == root], root)
    clade <- c(kids[1], d$node[d$parent == kids[1]])
    d$state[d$node %in% clade] <- "B"
    p$data <- d
    q <- p + ggtree::geom_transition("state")
    seg <- q$layers[[length(q$layers)]]$data
    expect_equal(nrow(seg), 1)
    expect_equal(seg$.from, "A")
    expect_equal(seg$.to, "B")
    built <- ggplot_build(q)$data[[length(q$layers)]]
    expect_equal(nrow(built), 1)
    expect_true(all(is.finite(built$xend)))
    ts <- ggtree::transition_summary(p, "state")
    expect_equal(ts$count, 1)
    expect_equal(ts$from, "A")
    expect_equal(ts$to, "B")
})

test_that("geom_root_distance draws a layer alongside the tree tips", {
    tr <- make_tree()
    p <- ggtree(tr)
    q <- p + geom_root_distance()
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 1)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(2, 3, 2, 3))
})

test_that("geom_root_distance accepts a column from the tree data", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label, my_dist = c(10, 20, 30, 40))
    q <- p + geom_root_distance(column = "my_dist")
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(10, 20, 30, 40))
    expect_error(ggtree(tr) + geom_root_distance(column = "missing"),
                 "missing")
})

test_that("geom_tip_metric draws an arbitrary numeric column alongside the tree tips", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label, score = c(10, 20, 30, 40))
    q <- p + geom_tip_metric("score")
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 1)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(10, 20, 30, 40))

    q2 <- p + geom_tip_metric("score", geom = geom_col)
    expect_equal(q2$layers[[length(q2$layers)]]$data$value,
                 q$layers[[length(q$layers)]]$data$value)
})

test_that("geom_tip_metric validates its column and geom", {
    tr <- make_tree()
    expect_error(ggtree(tr) + geom_tip_metric("missing"), "missing")
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label, txt = letters[1:4])
    expect_error(p + geom_tip_metric("txt"), "numeric")
    expect_error(geom_tip_metric("txt", geom = "not_a_geom"), "geom")
})

test_that("geom_clone_size draws clone abundance alongside the tree tips", {
    p <- make_clone_plot()
    q <- p + geom_clone_size()
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 1)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(3, 3, 3, 1))
})

test_that("geom_clone_size supports weights and validates its column", {
    tr <- make_tree()
    p <- ggtree(tr) %<+%
        data.frame(label = tr$tip.label,
                   clone = c("X", "X", "Y", "Y"),
                   n = c(1, 3, 2, 4))
    q <- p + geom_clone_size(weight = "n")
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(4, 4, 6, 6))
    expect_error(ggtree(tr) + geom_clone_size(), "clone")
})

test_that("tip-aligned layers work on circular layouts", {
    tr <- make_tree()
    p <- ggtree(tr, layout = "circular") %<+%
        data.frame(label = tr$tip.label,
                   score = c(10, 20, 30, 40),
                   clone = c("X", "X", "X", "Y"))
    q_root <- p + geom_root_distance()
    q_metric <- p + geom_tip_metric("score")
    q_clone <- p + geom_clone_size()
    for (q in list(q_root, q_metric, q_clone)) {
        b <- ggplot_build(q)
        expect_s3_class(b, "ggplot_built")
        expect_length(b$layout$panel_params, 1)
    }
    ld <- q_metric$layers[[length(q_metric$layers)]]$data
    expect_equal(ld$value[match(c("a", "b", "c", "d"), ld$label)],
                 c(10, 20, 30, 40))
})

test_that("geom_clone_highlight highlights the clade of every clone", {
    p <- make_split_clone_plot()
    q <- p + geom_clone_highlight()
    expect_true(length(q$layers) > length(p$layers))
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    idx <- which(vapply(b$data, function(z) {
        all(c("xmin", "xmax", "ymin", "ymax") %in% names(z))
    }, logical(1)))
    expect_length(idx, 1)
    hd <- b$data[[idx]]
    expect_equal(nrow(hd), 2)
    expect_equal(length(unique(hd$fill)), 2)
    expect_equal(min(hd$ymin), 0.5)
    expect_equal(max(hd$ymax), 4.5)
})

test_that("geom_clone_highlight passes arguments and validates its column", {
    p <- make_split_clone_plot()
    q <- p + geom_clone_highlight(alpha = 0.2)
    b <- ggplot_build(q)
    idx <- which(vapply(b$data, function(z) {
        all(c("xmin", "xmax", "ymin", "ymax") %in% names(z))
    }, logical(1)))
    expect_true(all(b$data[[idx]]$alpha == 0.2))

    q2 <- p + geom_clone_highlight(mapping = aes(fill = clone))
    expect_s3_class(ggplot_build(q2), "ggplot_built")

    expect_error(ggtree(make_tree()) + geom_clone_highlight(), "clone")
    d <- p$data
    d$clone <- NA_character_
    p0 <- p
    p0$data <- d
    q0 <- p0 + geom_clone_highlight()
    expect_equal(length(q0$layers), length(p0$layers))
})

test_that("geom_clone_label labels the clade of every clone at its MRCA", {
    p <- make_split_clone_plot()
    q <- p + geom_clone_label()
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("X", "Y") %in% labels))
    dl <- which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c("label", "node") %in% names(z$data))
    }, logical(1)))
    expect_length(dl, 1)
    expect_equal(sort(q$layers[[dl]]$data$node), c(6, 7))

    qs <- p + geom_clone_label(size = TRUE)
    bs <- ggplot_build(qs)
    labels_s <- unlist(lapply(bs$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("X (n=2)", "Y (n=2)") %in% labels_s))

    expect_error(ggtree(make_tree()) + geom_clone_label(), "clone")
})

test_that("the exported API uses domain-neutral names", {
    exports <- getNamespaceExports("ggtreeClonal")
    expect_false(any(c("geom_germline", "shm_load", "facet_shm",
                       "geom_isotype", "geom_mutation_site") %in% exports))
    expect_false(any(c("facet_root_distance", "facet_tip_metric",
                       "facet_clone_size") %in% exports))
    expect_true(all(c("geom_clone_root", "root_distance",
                      "geom_root_distance", "geom_branch_event",
                      "geom_tip_metric", "geom_clone_assignment",
                      "geom_clone_highlight",
                      "geom_clone_label", "clone_size",
                      "geom_clone_size", "read_clonal",
                      "write_clonal") %in% exports))
})

test_that("clonal layers compose in one plot", {
    p <- make_clone_plot()
    q <- p + geom_clone_root() + geom_root_distance() + geom_clone_size() +
        geom_clone_highlight() + geom_clone_label()
    expect_s3_class(ggplot_build(q), "ggplot_built")
})
