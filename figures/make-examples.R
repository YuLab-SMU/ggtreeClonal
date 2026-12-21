## Acceptance figures for ggtreeClonal: every exported layer in use.
##
## Run from the workspace root:
##   Rscript ggtreeClonal/figures/make-examples.R
##
## The script only uses the package API; helpers below build plot-ready
## columns (MRCA of a set of tips, descendant tips of a node).

suppressPackageStartupMessages({
    library(ggplot2)
    library(ape)
})
pkgload::load_all("tidytree", quiet = TRUE)
pkgload::load_all("treeio", quiet = TRUE)
pkgload::load_all("ggtree", quiet = TRUE)
pkgload::load_all("ggtreeExtra", quiet = TRUE)
pkgload::load_all("ggtreeClonal", quiet = TRUE)

## ---- helpers -------------------------------------------------------------

## tips descending from `node`
desc_tips <- function(node, d) {
    pm <- setNames(d$parent, d$node)
    kids <- split(d$node, pm)
    stack <- node
    out <- integer(0)
    while (length(stack)) {
        cur <- stack[1]
        stack <- stack[-1]
        ks <- setdiff(kids[[as.character(cur)]], cur)
        if (!length(ks)) {
            out <- c(out, cur)
        } else {
            stack <- c(stack, ks)
        }
    }
    d$label[d$node %in% out & d$isTip]
}

## attach one column per modality to the tree data
put <- function(p, name, tip_values) {
    labs <- names(tip_values)
    idx <- match(p$data$label, labs)
    p$data[[name]] <- ifelse(p$data$isTip, tip_values[idx], NA)
    p
}

## ---- figure 1: single-cell clone tree with CNV events --------------------

tr1 <- read.tree(text = paste0(
    "((((T1:1.4,T2:1.0):0.6,T3:1.2):0.8,(T4:1.1,T5:0.9):0.7):0.9,",
    "(((T6:1.3,T7:1.0):0.6,T8:1.1):0.8,(T9:1.2,T10:0.9):0.7):0.9);"
))
subclone <- c("A", "A", "A", "B", "B", "C", "C", "C", "D", "D")
p1 <- ggtree(tr1)
p1 <- put(p1, "clone", setNames(paste0("Clone ", subclone), tr1$tip.label))
p1 <- put(p1, "abundance", setNames(c(14, 9, 22, 11, 18, 16, 8, 26, 30, 20),
                                    tr1$tip.label))

## one CNV event per subclone (placed on its MRCA) plus private events on tips
d1 <- p1$data
d1$event <- NA_character_
for (cl in unique(d1$clone[!is.na(d1$clone)])) {
    tips <- d1$node[d1$isTip & d1$clone %in% cl & !is.na(d1$clone)]
    nd <- ggtreeClonal:::.mrca(tips, d1)
    lab <- c("Clone A" = "-3p", "Clone B" = "+1q",
             "Clone C" = "+7q", "Clone D" = "-6q")[[cl]]
    d1$event[d1$node == nd] <- lab
}
d1$event[d1$label %in% "T3"] <- "TP53 del"
d1$event[d1$label %in% "T5"] <- "PTEN del"
d1$event[d1$label %in% "T8"] <- "MYC amp"
p1$data <- d1

fig1 <- p1 +
    geom_clone_highlight(alpha = 0.14) +
    geom_branch_event("event",
                      label_args = list(size = 2.7, colour = "grey25")) +
    geom_clone_root(label = "Ancestral clone", size = 3.4,
                    label_args = list(size = 2.9, colour = "grey20",
                                      hjust = 0)) +
    geom_tiplab(size = 3.1) +
    geom_clone_label(size = TRUE, offset = 0.6) +
    geom_tip_metric("abundance", offset = 0.6, pwidth = 0.22,
                    axis.params = list(axis = "x", title = "Cells",
                                       text.size = 0.7, title.size = 3,
                                       nbreak = 3)) +
    labs(title = "Single-cell clone tree with CNV events",
         fill = "Subclone") +
    theme_tree() +
    theme(legend.position = "right",
          plot.title = element_text(size = 12, face = "bold", hjust = 0))
ggsave("ggtreeClonal/figures/example-clone-tree.png", fig1,
       width = 10.5, height = 5.4, dpi = 200, bg = "white")

## ---- figure 2: clone assignment, uncertainty and multi-modal tracks ------

set.seed(7)
tr2 <- rtree(16)
p2 <- ggtree(tr2)
labs2 <- tr2$tip.label
sub2 <- rep(paste0("C", 1:4), each = 4)
p2 <- put(p2, "clone", setNames(sub2, labs2))
p2 <- put(p2, "state", setNames(rep(c("S1", "S2"), 8), labs2))
p2 <- put(p2, "expression", setNames(round(runif(16, 1, 10), 1), labs2))

## caller-supplied posterior: the tree tips are ambiguous between clones
post2 <- matrix(runif(16 * 4), nrow = 16,
                dimnames = list(labs2, paste0("C", 1:4)))
post2 <- post2 / rowSums(post2)

fig2 <- p2 +
    geom_clone_highlight(alpha = 0.12, name = "Clone") +
    geom_clone_assignment(mode = "both", posterior = post2,
                          offset = 0.03, pwidth = 0.14,
                          palette = c(C1 = "#E69F00", C2 = "#56B4E9",
                                      C3 = "#009E73", C4 = "#CC79A7")) +
    geom_clone_multiome(columns = c("expression", "state"),
                        offset = 0.40, pwidth = 0.12, gap = 0.03) +
    geom_tiplab(size = 2.6, offset = 0.02) +
    labs(title = "Clone assignment with posterior uncertainty and multi-modal tracks") +
    theme_tree() +
    theme(legend.position = "right",
          plot.title = element_text(size = 11.5, face = "bold", hjust = 0))
ggsave("ggtreeClonal/figures/example-assignment-multiome.png", fig2,
       width = 11, height = 6.2, dpi = 200, bg = "white")

## ---- figure 3: shared clones, prevalence over time and tip events --------

## two patients, three clones; C1 is present in both patients
tr3 <- read.tree(text = paste0(
    "((((P1a:1,P1b:1):0.6,P1c:1):0.8,(P1d:1,P1e:1):0.7):0.9,",
    "(((P2a:1,P2b:1):0.6,P2c:1):0.8,(P2d:1,P2e:1):0.7):0.9);"
))
p3 <- ggtree(tr3)
labs3 <- tr3$tip.label
p3 <- put(p3, "clone", setNames(
    c("C1", "C1", "C2", "C2", "C2", "C1", "C1", "C3", "C3", "C3"), labs3))
p3 <- put(p3, "patient", setNames(rep(c("P1", "P2"), each = 5), labs3))

shared3 <- clone_shared(p3, clone = "clone", groups = "patient")
prev3 <- data.frame(
    clone = rep(c("C1", "C2", "C3"), each = 3),
    timepoint = rep(c(1, 2, 3), 3),
    prev = c(0.5, 0.7, 0.6, 0.4, 0.2, 0.1, 0.1, 0.1, 0.3)
)
events3 <- data.frame(
    label = rep(labs3, each = 2),
    time = rep(c(1, 3), length(labs3)),
    event = rep(c("diagnosis", "relapse"), length(labs3))
)

q3 <- p3 + geom_clone_shared(clone = "clone", groups = "patient",
                             min_groups = 2, connect = TRUE,
                             label = FALSE, offset = 0.03, pwidth = 0.10)
fig3 <- q3 +
    ## `facet = TRUE` draws one bar per timepoint beside the tips (a line
    ## track cannot be offset by ggtreeExtra, see ?geom_clone_prevalence)
    geom_clone_prevalence(prev3, geom = "stack", facet = TRUE,
                          offset = 0.16, pwidth = 0.10, gap = 0.02,
                          palette = c(C1 = "#8C6BB1", C2 = "#41B6C4",
                                      C3 = "#FDAE6B")) +
    geom_tip_event(events3, offset = 0.34, pwidth = 0.10,
                   label_event = FALSE) +
    geom_tiplab(size = 2.7) +
    labs(title = "Clones shared across patients, prevalence and sample events") +
    theme_tree() +
    theme(legend.position = "right",
          plot.title = element_text(size = 11.5, face = "bold", hjust = 0))
ggsave("ggtreeClonal/figures/example-shared-prevalence.png", fig3,
       width = 11, height = 5.6, dpi = 200, bg = "white")

## ---- figure 4: the same layers on a circular tree -----------------------

pc <- ggtree(tr2, layout = "circular")
labs4 <- tr2$tip.label
pc <- put(pc, "clone", setNames(rep(paste0("C", 1:4), each = 4), labs4))
pc <- put(pc, "state", setNames(rep(c("S1", "S2"), 8), labs4))
pc <- put(pc, "expression", setNames(round(runif(16, 1, 10), 1), labs4))

## ancestral-state posterior at the internal nodes (caller-supplied)
nodes <- pc$data$node[!pc$data$isTip]
prob4 <- data.frame(node = nodes,
                    S1 = round(runif(length(nodes), 0.2, 0.95), 2))
prob4$S2 <- 1 - prob4$S1

fig4 <- pc +
    geom_clone_highlight(alpha = 0.12, name = "Clone") +
    geom_clone_assignment(mode = "stack", posterior = post2,
                          offset = 0.02, pwidth = 0.10,
                          palette = c(C1 = "#E69F00", C2 = "#56B4E9",
                                      C3 = "#009E73", C4 = "#CC79A7")) +
    geom_tip_metric("expression", offset = 0.24, pwidth = 0.10) +
    geom_state_uncertainty(prob4, width = 0.055, height = 0.055,
                           palette = c("S1" = "#7B3294", "S2" = "#D8B365")) +
    labs(title = "Circular layout: assignment, tip metric and ancestral-state uncertainty",
         fill = "Clone") +
    theme(legend.position = "right",
          plot.title = element_text(size = 11.5, face = "bold", hjust = 0))
ggsave("ggtreeClonal/figures/example-circular.png", fig4,
       width = 8, height = 7.6, dpi = 200, bg = "white")

cat("figures written\n")
