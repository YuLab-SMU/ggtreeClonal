suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
    library(treeio)
})

layer_geoms <- function(q) {
    vapply(q$layers, function(z) class(z$geom)[1], character(1))
}

facet_col_layers <- function(q) {
    which(layer_geoms(q) == "GeomCol")
}

test_that("single-cell tumour clone/CNV tree composes all clonal layers", {
    tr <- ape::read.tree(
        text = "(((c1:1,c2:1):1,(c3:1,c4:1):1):1,(c5:1,c6:1):1);")
    p <- ggtree(tr)
    d <- p$data

    ## subclones: sizes 2, 1 and 3
    d$clone <- NA_character_
    d$clone[d$node %in% c(1, 2)] <- "sub1"
    d$clone[d$node == 3] <- "sub2"
    d$clone[d$node %in% c(4, 5, 6)] <- "sub3"

    ## CNV state on every node so geom_transition() detects the changes
    d$cnv_state <- "neutral"
    d$cnv_state[d$node %in% c(8, 9, 10, 1, 2)] <- "gain"
    d$cnv_state[d$node %in% c(11, 3, 4, 5, 6)] <- "loss"

    ## list column of CNV events, including empty and missing elements
    d$cnv_event <- vector("list", nrow(d))
    d$cnv_event[which(d$node == 8)] <- list(c("+7q", "-3p"))
    d$cnv_event[which(d$node == 9)] <- list("del(10p)")
    d$cnv_event[which(d$node == 10)] <- list(character(0))
    d$cnv_event[which(d$node == 11)] <- list(c(NA_character_, "+1q"))

    scores <- c(c1 = 1.2, c2 = 0.8, c3 = 2.5, c4 = 1.9, c5 = 0.4,
                c6 = 6)
    d$cnv_score <- unname(scores[d$label])
    p$data <- d

    q <- p +
        ggtree::geom_transition("cnv_state") +
        geom_branch_event("cnv_event") +
        geom_clone_highlight(alpha = 0.2) +
        geom_clone_label(size = TRUE) +
        facet_clone_size() +
        facet_tip_metric("cnv_score")

    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 3)
    expect_equal(levels(q$data$.panel),
                 c("Tree", "Clone size", "cnv_score"))

    cs <- clone_size(p)
    expect_equal(cs$clone, c("sub3", "sub1", "sub2"))
    expect_equal(cs$size, c(3, 2, 1))
    expect_equal(cs$proportion, c(0.5, 2 / 6, 1 / 6))

    ts <- ggtree::transition_summary(p, "cnv_state")
    expect_equal(sum(ts$count), 4)
    expect_equal(ts$count[ts$from == "gain" & ts$to == "loss"], 2)
    expect_true(all(c("gain", "loss", "neutral") %in%
                    c(ts$from, ts$to)))

    geoms <- layer_geoms(q)
    ## transition segments
    tr_idx <- which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c(".from", ".to") %in% names(z$data))
    }, logical(1)))
    expect_length(tr_idx, 1)
    expect_equal(nrow(q$layers[[tr_idx]]$data), 4)

    ## branch event points and labels
    pt_idx <- which(geoms == "GeomPoint")
    event_pt <- pt_idx[vapply(pt_idx, function(i) {
        nrow(q$layers[[i]]$data) == 3L
    }, logical(1))]
    expect_length(event_pt, 1)
    txt_idx <- which(geoms == "GeomText")
    expect_length(txt_idx, 1)
    event_labels <- as.character(b$data[[txt_idx]]$label)
    expect_true(all(c("+7q; -3p", "del(10p)", "+1q") %in%
                    event_labels))

    ## clone highlights and labels at the MRCA of each clone
    hl_idx <- which(geoms == "GeomInteractiveHilightRect")
    expect_length(hl_idx, 1)
    expect_equal(nrow(b$data[[hl_idx]]), 3)
    expect_equal(length(unique(b$data[[hl_idx]]$fill)), 3)
    clone_labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("sub1 (n=2)", "sub2 (n=1)", "sub3 (n=3)") %in%
                    clone_labels))

    ## facet panels carry the expected values
    col_idx <- facet_col_layers(q)
    expect_length(col_idx, 2)
    cs_df <- q$layers[[col_idx[1]]]$data
    expect_equal(cs_df$size[match(c("c1", "c2", "c3", "c4", "c5", "c6"),
                                  cs_df$label)],
                 c(2, 2, 1, 3, 3, 3))

    sc_df <- q$layers[[col_idx[2]]]$data
    expect_equal(sc_df$cnv_score[match(c("c1", "c2", "c3", "c4", "c5", "c6"),
                                       sc_df$label)],
                 c(1.2, 0.8, 2.5, 1.9, 0.4, 6))
})

test_that("lineage tracing / barcode clone tree uses the generic layers", {
    tr <- ape::read.tree(
        text = "((t1:1,t2:2):1,(t3:1.5,t4:0.5):2);")
    tr$node.label <- c("Founder", "", "")
    p <- ggtree(tr)
    root <- p$data$node[p$data$parent == p$data$node]
    expect_equal(p$data$label[p$data$node == root], "Founder")

    meta <- data.frame(
        label = tr$tip.label,
        clone = c("L1", "L1", "L2", "L2"),
        event = c("edit1", NA, "edit2", "edit3"),
        abundance = c(10, 5, 20, 15),
        stringsAsFactors = FALSE
    )
    p <- p %<+% meta

    rd <- root_distance(tr)
    tips <- rd[rd$isTip, , drop = FALSE]
    dist <- setNames(tips$distance, tips$label)
    expect_equal(unname(dist[c("t1", "t2", "t3", "t4")]),
                 c(2, 3, 3.5, 2.5))

    cs <- clone_size(p, weight = "abundance")
    expect_equal(cs$clone, c("L2", "L1"))
    expect_equal(cs$size, c(35, 15))

    q <- p +
        geom_clone_root(label = "Founder") +
        geom_branch_event() +
        facet_root_distance() +
        facet_clone_size(weight = "abundance") +
        facet_tip_metric("abundance")

    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 4)
    expect_equal(levels(q$data$.panel),
                 c("Tree", "Root distance", "Clone size", "abundance"))

    geoms <- layer_geoms(q)
    pt_idx <- which(geoms == "GeomPoint")
    root_pt <- pt_idx[vapply(pt_idx, function(i) {
        nrow(q$layers[[i]]$data) == 1L
    }, logical(1))]
    expect_length(root_pt, 1)
    expect_equal(q$layers[[root_pt]]$data$node, root)

    labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("Founder", "edit1", "edit2", "edit3") %in%
                    labels))

    col_idx <- facet_col_layers(q)
    expect_length(col_idx, 3)
    rd_df <- q$layers[[col_idx[1]]]$data
    expect_equal(rd_df$distance[match(c("t1", "t2", "t3", "t4"),
                                      rd_df$label)],
                 c(2, 3, 3.5, 2.5))

    cs_df <- q$layers[[col_idx[2]]]$data
    expect_equal(cs_df$size[match(c("t1", "t2", "t3", "t4"),
                                  cs_df$label)],
                 c(15, 15, 35, 35))

    ab_df <- q$layers[[col_idx[3]]]$data
    expect_equal(ab_df$abundance[match(c("t1", "t2", "t3", "t4"),
                                       ab_df$label)],
                 c(10, 5, 20, 15))
})

test_that("immune repertoire traits are just generic column values", {
    tr <- ape::read.tree(
        text = "((g1:1,g2:1):1,(g3:1,g4:1):1);")
    tr$node.label <- c("Germline", "", "")
    p <- ggtree(tr)
    d <- p$data
    root <- d$node[d$parent == d$node]
    expect_equal(d$label[d$node == root], "Germline")

    d$clone <- NA_character_
    d$clone[d$node %in% c(1, 2, 6)] <- "IG1"
    d$clone[d$node %in% c(3, 4, 7)] <- "IG2"

    ## isotype on every node so geom_transition() finds the changes
    d$isotype <- "IgM"
    d$isotype[d$node %in% c(7, 2, 3)] <- "IgG"
    d$isotype[d$node == 4] <- "IgA"

    d$site <- NA_character_
    d$site[d$node == 2] <- "S2"
    d$site[d$node == 3] <- "S3"
    d$site[d$node == 4] <- "S4"

    abundance <- c(g1 = 4, g2 = 6, g3 = 2, g4 = 8)
    d$abundance <- unname(abundance[d$label])
    p$data <- d

    ts <- ggtree::transition_summary(p, "isotype")
    expect_equal(sum(ts$count), 3)
    expect_equal(ts$count[ts$from == "IgM" & ts$to == "IgG"], 2)
    expect_equal(ts$count[ts$from == "IgG" & ts$to == "IgA"], 1)

    q <- p +
        geom_clone_root(label = "Germline") +
        ggtree::geom_transition("isotype") +
        geom_branch_event("site") +
        geom_clone_highlight(alpha = 0.2) +
        geom_clone_label(size = TRUE) +
        facet_root_distance() +
        facet_clone_size() +
        facet_tip_metric("abundance")

    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 4)
    expect_equal(levels(q$data$.panel),
                 c("Tree", "Root distance", "Clone size", "abundance"))

    geoms <- layer_geoms(q)
    pt_idx <- which(geoms == "GeomPoint")
    root_pt <- pt_idx[vapply(pt_idx, function(i) {
        nrow(q$layers[[i]]$data) == 1L
    }, logical(1))]
    expect_length(root_pt, 1)
    expect_equal(q$layers[[root_pt]]$data$node, root)

    tr_idx <- which(vapply(q$layers, function(z) {
        is.data.frame(z$data) && all(c(".from", ".to") %in% names(z$data))
    }, logical(1)))
    expect_length(tr_idx, 1)
    expect_equal(nrow(q$layers[[tr_idx]]$data), 3)

    labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("Germline", "S2", "S3", "S4") %in% labels))

    ## no immune-specific exported API, only the generic functions
    exports <- getNamespaceExports("ggtreeClonal")
    expect_false(any(grepl("germline|isotype|shm|mutation_site",
                           exports, ignore.case = TRUE)))
})

test_that("packaged example tree table and annotation drive the generic workflow", {
    trees_file <- system.file("extdata", "clonal_trees.tsv",
                              package = "ggtreeClonal")
    ann_file <- system.file("extdata", "clonal_annotation.tsv",
                            package = "ggtreeClonal")
    expect_true(nzchar(trees_file))
    expect_true(file.exists(trees_file))
    expect_true(nzchar(ann_file))
    expect_true(file.exists(ann_file))

    trees <- treeio::read.treetable(trees_file)
    expect_s3_class(trees, "treedataList")
    expect_length(trees, 2)
    expect_equal(names(trees), c("T1", "T2"))
    expect_equal(trees[["T1"]]@phylo$tip.label,
                 c("A", "B", "C", "D", "E"))
    expect_equal(trees[["T2"]]@phylo$tip.label, c("F", "G", "H"))
    expect_equal(attr(trees, "tree_table")$clone_id, c("C1", "C2"))

    ann <- read_clonal(ann_file)
    expect_s3_class(ann, "data.frame")
    expect_equal(names(ann),
                 c("label", "clone", "state", "event", "abundance"))
    expect_equal(ann$label, c("A", "B", "C", "D", "E"))

    out <- tempfile(fileext = ".tsv")
    on.exit(unlink(out), add = TRUE)
    write_clonal(ann, out)
    expect_equal(read_clonal(out), ann)

    rd1 <- root_distance(trees[["T1"]])
    dist1 <- setNames(rd1$distance[rd1$isTip], rd1$label[rd1$isTip])
    expect_equal(unname(dist1[c("A", "B", "C", "D", "E")]),
                 c(4, 5, 3, 3, 4))
    rd2 <- root_distance(trees[["T2"]])
    dist2 <- setNames(rd2$distance[rd2$isTip], rd2$label[rd2$isTip])
    expect_equal(unname(dist2[c("F", "G", "H")]), c(2, 3, 1))

    p <- ggtree(trees[["T1"]]) %<+% ann
    expect_true(all(c("clone", "state", "event", "abundance") %in%
                    names(p$data)))

    cs <- clone_size(p)
    expect_equal(cs$clone, c("cl1", "cl3", "cl2"))
    expect_equal(cs$size, c(2, 2, 1))
    csw <- clone_size(p, weight = "abundance")
    expect_equal(csw$size, c(8, 5, 2))

    q <- p +
        geom_clone_root() +
        geom_branch_event("event") +
        ggtree::geom_transition("state") +
        facet_root_distance() +
        facet_clone_size() +
        geom_clone_highlight(alpha = 0.2) +
        geom_clone_label(size = TRUE) +
        facet_tip_metric("abundance")

    b <- ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_length(b$layout$panel_params, 4)
    expect_equal(levels(q$data$.panel),
                 c("Tree", "Root distance", "Clone size", "abundance"))

    labels <- unlist(lapply(b$data, function(z) {
        if ("label" %in% names(z)) as.character(z$label) else character(0)
    }))
    expect_true(all(c("cl1 (n=2)", "cl2 (n=1)", "cl3 (n=2)") %in%
                    labels))
    expect_true(all(c("A123G", "B456T", "C789A") %in% labels))

    col_idx <- facet_col_layers(q)
    expect_length(col_idx, 3)
    rd_df <- q$layers[[col_idx[1]]]$data
    expect_equal(rd_df$distance[match(c("A", "B", "C", "D", "E"),
                                      rd_df$label)],
                 c(4, 5, 3, 3, 4))

    ab_df <- q$layers[[col_idx[3]]]$data
    expect_equal(ab_df$abundance[match(c("A", "B", "C", "D", "E"),
                                       ab_df$label)],
                 c(5, 3, 2, 4, 1))
})
