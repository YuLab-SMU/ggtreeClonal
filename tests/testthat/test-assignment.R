suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
})

make_tree <- function() {
    ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
}

make_plot <- function(layout = "rectangular") {
    tr <- make_tree()
    p <- ggtree(tr, layout = layout)
    labs <- c("a", "b", "c", "d")
    idx <- match(p$data$label, labs)
    tip <- function(v) ifelse(p$data$isTip, v[idx], NA_real_)
    p$data$score <- tip(c(10, 20, 30, 40))
    p$data$neg <- tip(c(-1, 0, 2, 3))
    p$data$se <- tip(c(1, 2, 3, 4))
    p$data$lo <- tip(c(9, 18, 27, 36))
    p$data$hi <- tip(c(11, 22, 33, 44))
    p$data$grp <- ifelse(p$data$isTip, c("g1", "g1", "g2", "g2")[idx],
                         NA_character_)
    p$data$clone <- ifelse(p$data$isTip, c("C1", "C1", "C2", "C2")[idx],
                           NA_character_)
    p$data$chain <- ifelse(p$data$isTip, c("IGH", "IGH", "IGK", "IGK")[idx],
                           NA_character_)
    p
}

post_matrix <- function() {
    matrix(c(0.9, 0.8, 0.1, 0.2,
             0.1, 0.2, 0.9, 0.8), nrow = 4,
           dimnames = list(c("a", "b", "c", "d"), c("C1", "C2")))
}

layer_geoms <- function(q) {
    vapply(q$layers, function(z) class(z$geom)[1], character(1))
}

tip_value <- function(ld, labels = c("a", "b", "c", "d")) {
    ld$value[match(labels, ld$label)]
}

test_that("geom_tip_metric transform applies log10 and sqrt to layer values", {
    p <- make_plot()
    q10 <- p + geom_tip_metric("score", transform = "log10")
    expect_s3_class(ggplot_build(q10), "ggplot_built")
    ld <- q10$layers[[length(q10$layers)]]$data
    expect_equal(tip_value(ld), log10(c(10, 20, 30, 40)))

    qs <- p + geom_tip_metric("score", transform = "sqrt")
    expect_s3_class(ggplot_build(qs), "ggplot_built")
    expect_equal(tip_value(qs$layers[[length(qs$layers)]]$data),
                 sqrt(c(10, 20, 30, 40)))

    q2 <- p + geom_tip_metric("score", transform = "log2")
    expect_equal(tip_value(q2$layers[[length(q2$layers)]]$data),
                 log2(c(10, 20, 30, 40)))
})

test_that("geom_tip_metric transform handles non-positive values without error", {
    p <- make_plot()
    q <- p + geom_tip_metric("neg", transform = "log10")
    expect_s3_class(ggplot_build(q), "ggplot_built")
    v <- tip_value(q$layers[[length(q$layers)]]$data)
    expect_true(all(is.finite(v)))
    expect_equal(v, sign(c(-1, 0, 2, 3)) * log10(abs(c(-1, 0, 2, 3)) + 1))

    qs <- p + geom_tip_metric("neg", transform = "sqrt")
    expect_s3_class(ggplot_build(qs), "ggplot_built")
    vs <- tip_value(qs$layers[[length(qs$layers)]]$data)
    expect_true(all(is.finite(vs)))
    expect_equal(vs, sign(c(-1, 0, 2, 3)) * sqrt(abs(c(-1, 0, 2, 3))))

    expect_error(p + geom_tip_metric("score", transform = "nope"), "arg")
})

test_that("geom_tip_metric limits is track-local and leaves tree x unchanged", {
    p <- make_plot()
    qa <- p + geom_tip_metric("score")
    qb <- p + geom_tip_metric("score", limits = c(0, 40))
    expect_s3_class(ggplot_build(qb), "ggplot_built")
    expect_length(ggplot_build(qb)$layout$panel_params, 1)
    expect_true(length(qb$layers) > length(p$layers))
    expect_equal(qb$data$x, qa$data$x)
    expect_equal(ggplot_build(qb)$layout$panel_params[[1]]$x.range,
                 ggplot_build(qa)$layout$panel_params[[1]]$x.range)

    # user axis.params$limits takes precedence over the convenience argument
    qc <- p + geom_tip_metric("score", limits = c(0, 40),
                              axis.params = list(limits = c(0, 10), nbreak = 3))
    expect_s3_class(ggplot_build(qc), "ggplot_built")
})

test_that("geom_tip_metric error draws a normalised error track for both input forms", {
    p <- make_plot()
    q1 <- p + geom_tip_metric("score", error = "se")
    expect_s3_class(ggplot_build(q1), "ggplot_built")
    idx <- which(grepl("Line", layer_geoms(q1)))
    expect_length(idx, 1)
    ld <- q1$layers[[idx]]$data
    ## bounds travel through the `value` channel and are normalised by
    ## geom_fruit, so they share the main bar's scale (upstream xmin/xmax
    ## would stay raw and land off the track).
    expect_true(all(c("value", "label") %in% names(ld)))
    labs <- c("a", "b", "c", "d")
    for (i in seq_along(labs)) {
        v <- ld$value[ld$label == labs[i]]
        expect_equal(v, c(c(10, 20, 30, 40)[i] - c(1, 2, 3, 4)[i],
                          c(10, 20, 30, 40)[i] + c(1, 2, 3, 4)[i]))
    }

    q2 <- p + geom_tip_metric("score", error = c("lo", "hi"))
    expect_s3_class(ggplot_build(q2), "ggplot_built")
    idx2 <- which(grepl("Line", layer_geoms(q2)))
    expect_length(idx2, 1)
    ld2 <- q2$layers[[idx2]]$data
    labs2 <- c("a", "b", "c", "d")
    for (i in seq_along(labs2)) {
        v <- ld2$value[ld2$label == labs2[i]]
        expect_equal(v, c(c(9, 18, 27, 36)[i], c(11, 22, 33, 44)[i]))
    }

    expect_error(p + geom_tip_metric("score", error = "missing"), "missing")
})

test_that("geom_tip_metric merges a user mapping without an argument conflict", {
    p <- make_plot()
    q <- p + geom_tip_metric("score", mapping = aes(colour = grp))
    expect_s3_class(ggplot_build(q), "ggplot_built")
    built <- ggplot_build(q)$data[[length(ggplot_build(q)$data)]]
    expect_true("colour" %in% names(built))
})

test_that("geom_clone_assignment supports ml, stack and both modes", {
    p <- make_plot()
    post <- post_matrix()
    qml <- p + geom_clone_assignment()
    qst <- p + geom_clone_assignment(mode = "stack", posterior = post)
    qbo <- p + geom_clone_assignment(mode = "both", posterior = post)
    for (q in list(qml, qst, qbo)) {
        expect_s3_class(ggplot_build(q), "ggplot_built")
    }
    expect_true(length(qbo$layers) > length(qst$layers))
    expect_true(length(qst$layers) > length(p$layers))
})

test_that("geom_clone_assignment applies the palette consistently", {
    p <- make_plot()
    pal <- c(C1 = "#E69F00", C2 = "#56B4E9")
    q <- p + geom_clone_assignment(palette = pal)
    b <- ggplot_build(q)
    got <- unique(b$data[[length(b$data)]]$fill)
    expect_setequal(got, unname(pal))

    q2 <- p + geom_clone_assignment(mode = "both", posterior = post_matrix(),
                                    palette = pal)
    b2 <- ggplot_build(q2)
    for (i in seq_along(b2$data)) {
        if ("fill" %in% names(b2$data[[i]])) {
            expect_true(all(b2$data[[i]]$fill %in% unname(pal)))
        }
    }
})

test_that("geom_clone_assignment accepts list, data.frame and matrix posteriors", {
    p <- make_plot()
    m <- post_matrix()
    inputs <- list(
        m,
        list(C1 = m[, "C1"], C2 = m[, "C2"]),
        data.frame(label = rownames(m), C1 = m[, "C1"], C2 = m[, "C2"],
                   stringsAsFactors = FALSE)
    )
    for (post in inputs) {
        q <- p + geom_clone_assignment(mode = "stack", posterior = post)
        expect_s3_class(ggplot_build(q), "ggplot_built")
    }
})

test_that("geom_clone_assignment requires posterior for stack and both", {
    p <- make_plot()
    expect_error(p + geom_clone_assignment(mode = "stack"), "posterior")
    expect_error(p + geom_clone_assignment(mode = "both"), "posterior")
})

test_that("geom_clone_assignment chain labels and separates chains", {
    p <- make_plot()
    q <- p + geom_clone_assignment(chain = "chain")
    ld <- q$layers[[length(q$layers)]]$data
    expect_true(all(grepl("__", ld$.gc_clone)))
    expect_setequal(unique(ld$.gc_clone), c("C1__IGH", "C2__IGK"))
    expect_s3_class(ggplot_build(q), "ggplot_built")

    q2 <- p + geom_clone_assignment(chain = "chain",
                                    posterior = post_matrix(),
                                    palette = c(C1__IGH = "red",
                                                C2__IGK = "blue"))
    b2 <- ggplot_build(q2)
    expect_true(all(b2$data[[length(b2$data)]]$fill %in% c("red", "blue")))
})

test_that("geom_clone_assignment builds on circular layouts", {
    p <- make_plot(layout = "circular")
    post <- post_matrix()
    qs <- list(
        p + geom_clone_assignment(),
        p + geom_clone_assignment(mode = "stack", posterior = post),
        p + geom_clone_assignment(mode = "both", posterior = post)
    )
    for (q in qs) {
        expect_s3_class(ggplot_build(q), "ggplot_built")
        expect_length(ggplot_build(q)$layout$panel_params, 1)
    }
})

test_that("geom_clone_assignment validates its columns", {
    tr <- make_tree()
    p <- ggtree(tr)
    expect_error(p + geom_clone_assignment(), "clone")
    p2 <- make_plot()
    expect_error(p2 + geom_clone_assignment(chain = "missing"), "missing")
})
