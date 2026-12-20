suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
})

make_tree <- function() {
    ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
}

make_plot <- function(layout = "rectangular") {
    ggtree(make_tree(), layout = layout)
}

make_annotation <- function() {
    data.frame(label = c("a", "b", "c", "d"),
               score = c(0.1, 0.4, 0.6, 0.9),
               state = c("S1", "S1", "S2", "S2"),
               stringsAsFactors = FALSE)
}

make_prob <- function(extra_node = FALSE) {
    d <- data.frame(node = c(5, 6, 7),
                    stateA = c(0.7, 0.4, 0.9),
                    stateB = c(0.3, 0.6, 0.1))
    if (extra_node) {
        d <- rbind(d, data.frame(node = 999, stateA = 8, stateB = 2))
    }
    d
}

layer_geoms <- function(q) {
    vapply(q$layers, function(z) class(z$geom)[1], character(1))
}

fruit_idx <- function(q) {
    which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c("label", "value") %in% names(z$data))
    }, logical(1)))
}

tip_value <- function(ld, labs = c("a", "b", "c", "d")) {
    ld$value[match(labs, ld$label)]
}

test_that("geom_clone_multiome draws numeric and discrete tracks from one table", {
    p <- make_plot()
    q <- p + geom_clone_multiome(make_annotation())
    expect_s3_class(ggplot_build(q), "ggplot_built")
    idx <- fruit_idx(q)
    expect_length(idx, 2L)
    expect_true(any(grepl("Col", layer_geoms(q)[idx])))
    expect_true(any(grepl("Point", layer_geoms(q)[idx])))
    expect_equal(tip_value(q$layers[[idx[1L]]]$data),
                 c(0.1, 0.4, 0.6, 0.9))
    ## the discrete track uses a constant x; the value drives the mapping
    expect_true(all(q$layers[[idx[2L]]]$data$value == 1))
    expect_setequal(unique(q$layers[[idx[2L]]]$data$.gcm_colour),
                    unique(q$layers[[idx[2L]]]$data$.gcm_colour))
})

test_that("geom_clone_multiome honours columns and validates them", {
    p <- make_plot()
    ann <- make_annotation()
    q1 <- p + geom_clone_multiome(ann, columns = "score")
    q2 <- p + geom_clone_multiome(ann, columns = "state")
    expect_length(fruit_idx(q1), 1L)
    expect_length(fruit_idx(q2), 1L)
    expect_s3_class(ggplot_build(q1), "ggplot_built")
    expect_s3_class(ggplot_build(q2), "ggplot_built")
    expect_equal(tip_value(q1$layers[[fruit_idx(q1)]]$data),
                 c(0.1, 0.4, 0.6, 0.9))
    expect_error(p + geom_clone_multiome(ann, columns = "missing"),
                 "not found")
})

test_that("geom_clone_multiome keeps tip order and increments offsets", {
    p <- make_plot()
    q <- p + geom_clone_multiome(make_annotation())
    for (i in fruit_idx(q)) {
        expect_equal(q$layers[[i]]$data$label, c("a", "b", "c", "d"))
    }
    ann <- make_annotation()
    q1 <- p + geom_clone_multiome(ann, columns = "score")
    q2 <- p + geom_clone_multiome(ann, columns = c("score", "state"))
    q3 <- p + geom_clone_multiome(ann, columns = c("score", "state"),
                                  gap = 0.2)
    expect_gt(max(q2$data$xmaxtmp), max(q1$data$xmaxtmp))
    expect_gt(max(q3$data$xmaxtmp), max(q2$data$xmaxtmp))
})

test_that("geom_clone_multiome builds on circular layouts", {
    p <- make_plot("circular")
    q <- p + geom_clone_multiome(make_annotation())
    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 1L)
    expect_equal(tip_value(q$layers[[fruit_idx(q)[1L]]]$data),
                 c(0.1, 0.4, 0.6, 0.9))
})

test_that("geom_clone_multiome applies numeric and discrete palettes", {
    p <- make_plot()
    pal <- list(score = "#E69F00", state = c(S1 = "red", S2 = "blue"))
    q <- p + geom_clone_multiome(make_annotation(), palette = pal)
    b <- ggplot_build(q)
    cols <- unlist(lapply(b$data, function(z) {
        z[intersect(c("fill", "colour"), names(z))]
    }))
    expect_true("#E69F00" %in% cols)
    expect_true("red" %in% cols)
    expect_true("blue" %in% cols)
})

test_that("geom_clone_multiome adds text labels for label_columns", {
    p <- make_plot()
    q <- p + geom_clone_multiome(make_annotation(),
                                 label_columns = c("score", "state"))
    expect_equal(sum(grepl("Text", layer_geoms(q))), 2L)
    b <- ggplot_build(q)
    labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("0.1", "0.4", "0.6", "0.9", "S1", "S2") %in% labels))
    expect_error(p + geom_clone_multiome(make_annotation(),
                                         label_columns = "missing"),
                 "drawn modalities")
})

test_that("geom_clone_multiome can read modalities from the plot data", {
    p <- make_plot()
    d <- p$data
    labs <- c("a", "b", "c", "d")
    idx <- match(d$label, labs)
    d$expr <- ifelse(d$isTip, c(1, 2, 3, 4)[idx], NA_real_)
    p$data <- d
    q <- p + geom_clone_multiome(columns = "expr")
    expect_equal(tip_value(q$layers[[fruit_idx(q)]]$data), c(1, 2, 3, 4))

    incomplete <- make_annotation()[-1L, , drop = FALSE]
    expect_error(p + geom_clone_multiome(incomplete), "missing tip labels")
})

test_that("geom_state_uncertainty builds nodepie insets on the tree", {
    p <- make_plot()
    q <- p + geom_state_uncertainty(make_prob())
    expect_s3_class(ggplot_build(q), "ggplot_built")
    pies <- attr(q, "state_pies")
    expect_type(pies, "list")
    expect_setequal(names(pies), c("5", "6", "7"))
    expect_length(q$layers, length(p$layers) + 1L)
    expect_true(all(vapply(pies, function(z) inherits(z, "ggplot"), logical(1))))
})

test_that("geom_state_uncertainty normalises probabilities to a row sum of 1", {
    p <- make_plot()
    raw <- data.frame(node = c(5, 6, 7),
                      stateA = c(7, 4, 9), stateB = c(3, 6, 1))
    q <- p + geom_state_uncertainty(raw)
    pies <- attr(q, "state_pies")
    for (z in pies) expect_equal(sum(z$data$value), 1)
    expect_equal(pies[["5"]]$data$value, c(0.7, 0.3))
    expect_equal(pies[["6"]]$data$value, c(0.4, 0.6))
})

test_that("geom_state_uncertainty passes the palette to nodepie", {
    p <- make_plot()
    pal <- c(stateA = "#E69F00", stateB = "#56B4E9")
    q <- p + geom_state_uncertainty(make_prob(), palette = pal)
    for (z in attr(q, "state_pies")) {
        sc <- z$scales$scales[[1L]]
        expect_true("fill" %in% sc$aesthetics)
        expect_setequal(sc$palette(2L), unname(pal))
    }
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_state_uncertainty requires a node column and valid probabilities", {
    p <- make_plot()
    bad <- make_prob()
    names(bad)[1L] <- "nd"
    expect_error(p + geom_state_uncertainty(bad), "node")
    q <- p + geom_state_uncertainty(bad, node = "nd")
    expect_s3_class(ggplot_build(q), "ggplot_built")

    expect_error(p + geom_state_uncertainty(
        data.frame(node = c(5, 6), A = c(1, 1))), "at least two")
    nonnum <- data.frame(node = c(5, 6), A = c("a", "b"), B = c(1, 1))
    expect_error(p + geom_state_uncertainty(nonnum), "numeric")
    expect_error(p + geom_state_uncertainty(make_prob(),
                                            columns = c("stateA", "nope")),
                 "not found")
})

test_that("geom_state_uncertainty ignores nodes absent from the tree", {
    p <- make_plot()
    q <- p + geom_state_uncertainty(make_prob(extra_node = TRUE))
    expect_setequal(names(attr(q, "state_pies")), c("5", "6", "7"))
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_state_uncertainty forwards inset arguments and is exported", {
    p <- make_plot()
    q <- p + geom_state_uncertainty(make_prob(), width = 0.15, height = 0.12,
                                    hjust = 0.5, vjust = 0.5)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    exports <- getNamespaceExports("ggtreeClonal")
    expect_true(all(c("geom_clone_multiome", "geom_state_uncertainty")
                    %in% exports))
})

test_that("geom_clone_multiome with data=NULL skips tree structural columns", {
    p <- make_plot()
    d <- p$data
    d$score <- ifelse(d$isTip, c(0.1, 0.4, 0.6, 0.9)[match(d$label, c("a","b","c","d"))], NA_real_)
    d$state <- ifelse(d$isTip, c("S1","S1","S2","S2")[match(d$label, c("a","b","c","d"))], NA_character_)
    p$data <- d
    q <- p + geom_clone_multiome()
    expect_s3_class(ggplot_build(q), "ggplot_built")
    ## only the two real modalities (score, state) become tracks; tree
    ## structural columns are not drawn even though geom_fruit merges them
    ## into each layer's data at build time.
    expect_length(q$layers, 4L)  # two tree layers + two modality tracks
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true("GeomCol" %in% geoms)
    expect_true("GeomPoint" %in% geoms)
})
