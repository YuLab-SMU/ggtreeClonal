suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
    library(treeio)
})

make_prev_tree <- function() {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr)
    p$data$clone <- ifelse(
        p$data$isTip,
        c("C1", "C1", "C2", "C2")[match(p$data$label, letters[1:4])],
        NA_character_
    )
    p
}

make_prev_data <- function() {
    data.frame(
        clone = rep(c("C1", "C2"), each = 3),
        timepoint = rep(c(0, 1, 2), 2),
        prev = c(0.1, 0.4, 0.7, 0.3, 0.6, 0.9)
    )
}

make_event_data <- function() {
    data.frame(
        label = c("a", "b", "c", "d", "a"),
        time = c(0, 1, 2, 3, 2),
        event = c("treatment", "sampling", "cnv", "sampling", "treatment"),
        stringsAsFactors = FALSE
    )
}

fruit_layers <- function(q) {
    which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c("label", "value") %in% names(z$data))
    }, logical(1)))
}

test_that("geom_clone_prevalence builds for stack, line and area", {
    p <- make_prev_tree()
    long <- make_prev_data()
    for (g in c("stack", "line", "area")) {
        ## line/area tracks cannot be offset by ggtreeExtra and warn; they
        ## must still build (see ?geom_clone_prevalence)
        q <- if (g == "stack") {
            p + geom_clone_prevalence(long, geom = g)
        } else {
            expect_warning(qq <- p + geom_clone_prevalence(long, geom = g),
                           "cannot offset")
            qq
        }
        b <- ggplot_build(q)
        expect_s3_class(b, "ggplot_built")
        expect_length(b$layout$panel_params, 1)
        expect_length(fruit_layers(q), 1)
    }
})

test_that("geom_clone_prevalence expands each clone to all of its tips", {
    p <- make_prev_tree()
    long <- make_prev_data()
    q <- suppressWarnings(p + geom_clone_prevalence(long, geom = "line"))
    idx <- fruit_layers(q)
    expect_length(idx, 1)
    ld <- q$layers[[idx]]$data
    expect_setequal(ld$label, rep(c("a", "b", "c", "d"), each = 3))
    expect_equal(ld$value[ld$label == "a"], c(0.1, 0.4, 0.7))
    expect_equal(ld$value[ld$label == "b"], c(0.1, 0.4, 0.7))
    expect_equal(ld$value[ld$label == "c"], c(0.3, 0.6, 0.9))
    expect_equal(ld$value[ld$label == "d"], c(0.3, 0.6, 0.9))
    expect_true(all(ld$.gcp_clone[ld$label %in% c("a", "b")] == "C1"))
    expect_true(all(ld$.gcp_clone[ld$label %in% c("c", "d")] == "C2"))
})

test_that("geom_clone_prevalence accepts a label column directly", {
    p <- make_prev_tree()
    long <- make_prev_data()
    long$label <- rep(c("a", "c"), each = 3)
    q <- suppressWarnings(p + geom_clone_prevalence(long, geom = "line"))
    ld <- q$layers[[fruit_layers(q)]]$data
    expect_setequal(unique(ld$label), c("a", "c"))
    expect_equal(ld$value[ld$label == "a"], c(0.1, 0.4, 0.7))
})

test_that("geom_clone_prevalence facet=TRUE draws one track per timepoint", {
    p <- make_prev_tree()
    long <- make_prev_data()
    q <- p + geom_clone_prevalence(long, facet = TRUE)
    idx <- fruit_layers(q)
    expect_length(idx, 3)
    for (i in seq_along(idx)) {
        expect_equal(nrow(q$layers[[idx[i]]]$data), 4)
        expect_setequal(q$layers[[idx[i]]]$data$.gcp_time, as.character(i - 1))
    }
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_clone_prevalence draws confidence bounds as two lines", {
    p <- make_prev_tree()
    long <- make_prev_data()
    long$lower <- long$prev - 0.05
    long$upper <- long$prev + 0.05
    q <- suppressWarnings(p + geom_clone_prevalence(long, geom = "line"))
    idx <- fruit_layers(q)
    expect_length(idx, 3)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_equal(sum(geoms[idx] == "GeomLine"), 3)
    expect_s3_class(ggplot_build(q), "ggplot_built")
})

test_that("geom_clone_prevalence applies the palette by clone", {
    p <- make_prev_tree()
    long <- make_prev_data()
    q <- suppressWarnings(
        p + geom_clone_prevalence(
            long, geom = "line",
            palette = c(C1 = "#E69F00", C2 = "#56B4E9")))
    b <- ggplot_build(q)
    idx <- fruit_layers(q)
    expect_setequal(unique(b$data[[idx]]$colour), c("#E69F00", "#56B4E9"))
})

test_that("geom_clone_prevalence builds on a circular layout", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr, layout = "circular")
    p$data$clone <- ifelse(
        p$data$isTip,
        c("C1", "C1", "C2", "C2")[match(p$data$label, letters[1:4])],
        NA_character_
    )
    for (g in c("stack", "line", "area")) {
        ## ggtreeExtra cannot offset a line/area track, so those two warn and
        ## draw from the left edge of the tree; both must still build.
        q <- if (g == "stack") {
            p + geom_clone_prevalence(make_prev_data(), geom = g)
        } else {
            suppressWarnings(p + geom_clone_prevalence(make_prev_data(),
                                                       geom = g))
        }
        expect_s3_class(ggplot_build(q), "ggplot_built")
    }
})

test_that("geom_clone_prevalence validates its inputs", {
    p <- make_prev_tree()
    long <- make_prev_data()
    expect_error(p + geom_clone_prevalence(long[, c("clone", "timepoint")]),
                 "not found in `data`")
    bad <- long
    names(bad)[names(bad) == "prev"] <- "fraction"
    expect_error(p + geom_clone_prevalence(bad), "not found in `data`")
    p0 <- make_prev_tree()
    d0 <- p0$data
    d0$label <- NULL
    p0$data <- d0
    expect_error(p0 + geom_clone_prevalence(long), "label")
})

test_that("geom_tip_event builds below and above the tips", {
    p <- make_prev_tree()
    ev <- make_event_data()
    qb <- p + geom_tip_event(ev, track = "below")
    qa <- p + geom_tip_event(ev, track = "above")
    bb <- ggplot_build(qb)
    ba <- ggplot_build(qa)
    expect_s3_class(bb, "ggplot_built")
    expect_s3_class(ba, "ggplot_built")
    ib <- fruit_layers(qb)
    ia <- fruit_layers(qa)
    expect_length(ib, 1)
    expect_length(ia, 1)
    expect_false(identical(bb$data[[ib]]$x, ba$data[[ia]]$x))
    expect_true(min(bb$data[[ib]]$x) > min(ba$data[[ia]]$x))
})

test_that("geom_tip_event carries label, value and event into the layer", {
    p <- make_prev_tree()
    ev <- make_event_data()
    q <- p + geom_tip_event(ev)
    ld <- q$layers[[fruit_layers(q)]]$data
    expect_setequal(unique(ld$label), c("a", "b", "c", "d"))
    expect_equal(ld$value[ld$label == "a"], c(0, 2))
    expect_true(all(ld$.gcp_event[ld$label == "a"] == "treatment"))
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomPoint", geoms)))
})

test_that("geom_tip_event adds event labels when label_event=TRUE", {
    p <- make_prev_tree()
    ev <- make_event_data()
    q <- p + geom_tip_event(ev, label_event = TRUE)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomText", geoms)))
    expect_length(fruit_layers(q), 2)
})

test_that("geom_tip_event applies the palette by event", {
    p <- make_prev_tree()
    ev <- make_event_data()
    q <- p + geom_tip_event(
        ev,
        palette = c(treatment = "#E69F00", sampling = "#56B4E9",
                    cnv = "#009E73"))
    b <- ggplot_build(q)
    idx <- fruit_layers(q)
    expect_setequal(unique(b$data[[idx]]$colour),
                    c("#E69F00", "#56B4E9", "#009E73"))
})

test_that("geom_tip_event accepts a Date position and a geom override", {
    p <- make_prev_tree()
    ev <- make_event_data()
    ev$time <- as.Date("2020-01-01") + ev$time
    q <- p + geom_tip_event(ev)
    expect_s3_class(ggplot_build(q), "ggplot_built")
    q2 <- p + geom_tip_event(ev, geom = geom_point)
    expect_identical(vapply(q2$layers, function(z) class(z$geom)[1],
                            character(1)),
                     vapply(q$layers, function(z) class(z$geom)[1],
                            character(1)))
})

test_that("geom_tip_event builds on a circular layout", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1);")
    p <- ggtree(tr, layout = "circular")
    for (tk in c("below", "above")) {
        q <- p + geom_tip_event(make_event_data(), track = tk)
        expect_s3_class(ggplot_build(q), "ggplot_built")
    }
})

test_that("geom_tip_event validates its inputs", {
    p <- make_prev_tree()
    ev <- make_event_data()
    expect_error(p + geom_tip_event(ev[, c("label", "time")]),
                 "not found in `data`")
    bad <- ev
    names(bad)[names(bad) == "event"] <- "kind"
    expect_error(p + geom_tip_event(bad), "not found in `data`")
    bad2 <- ev
    bad2$time <- letters[seq_len(nrow(bad2))]
    expect_error(p + geom_tip_event(bad2), "numeric or Date")
})
