suppressPackageStartupMessages({
  library(ggplot2)
  library(ape)
})
pkgload::load_all("tidytree", quiet = TRUE)
pkgload::load_all("treeio", quiet = TRUE)
pkgload::load_all("ggtree", quiet = TRUE)
pkgload::load_all("ggtreeClonal", quiet = TRUE)

mrca_node <- function(nodes, d) {
  nodes <- unique(nodes[!is.na(nodes)])
  pm <- setNames(d$parent, d$node)
  path <- function(n) {
    p <- n; cur <- n
    repeat {
      par <- pm[[as.character(cur)]]
      if (is.null(par) || is.na(par) || par == cur) break
      p <- c(p, par); cur <- par
      if (length(p) > length(pm) + 1) break
    }
    p
  }
  paths <- lapply(nodes, path)
  for (cand in paths[[1]]) {
    if (all(vapply(paths, function(p) cand %in% p, logical(1)))) return(cand)
  }
  NA
}

desc_tips <- function(node, d) {
  pm <- setNames(d$parent, d$node)
  kids <- split(d$node, pm)
  stack <- node; out <- character(0)
  while (length(stack)) {
    cur <- stack[1]; stack <- stack[-1]
    ks <- kids[[as.character(cur)]]
    ks <- setdiff(ks, cur)
    if (!length(ks)) {
      out <- c(out, d$label[d$node == cur])
    } else {
      stack <- c(stack, ks)
    }
  }
  out[!is.na(out)]
}

## ---------------------------------------------------------------------------
## Example 1: single-cell tumour clone phylogeny with CNV events
## ---------------------------------------------------------------------------
tr1 <- read.tree(text = paste0(
  "((((", "T1:1.4,T2:1.0):0.6,T3:1.2):0.8,(T4:1.1,T5:0.9):0.7):0.9,",
  "(((T6:1.3,T7:1.0):0.6,T8:1.1):0.8,(T9:1.2,T10:0.9):0.7):0.9);"
))
meta1 <- data.frame(
  label = tr1$tip.label,
  clone = c(rep("Clone A", 3), rep("Clone B", 2), rep("Clone C", 3), rep("Clone D", 2)),
  abundance = c(14, 9, 22, 11, 18, 16, 8, 26, 30, 20)
)
p1 <- ggtree(tr1) %<+% meta1
d1 <- p1$data
d1$cnv_event <- NA_character_
clone_ids <- unique(meta1$clone)
for (cl in clone_ids) {
  tipnodes <- d1$node[d1$isTip & d1$label %in% meta1$label[meta1$clone == cl]]
  nd <- mrca_node(tipnodes, d1)
  lab <- c("Clone A" = "-3p", "Clone B" = "+1q", "Clone C" = "+7q", "Clone D" = "-6q")[[cl]]
  d1$cnv_event[d1$node == nd] <- lab
}
for (tp in c("T3", "T5", "T8")) {
  lab <- c(T3 = "TP53 del", T5 = "PTEN del", T8 = "MYC amp")[[tp]]
  d1$cnv_event[d1$node == d1$node[match(tp, d1$label)]] <- lab
}
p1$data <- d1

fig1 <- p1 +
  geom_clone_highlight(alpha = 0.14) +
  geom_branch_event("cnv_event", label_args = list(size = 2.7, colour = "grey25")) +
  geom_clone_root(label = "Ancestral clone", size = 3.4,
                  label_args = list(size = 2.9, colour = "grey20", hjust = 0)) +
  geom_tiplab(size = 3.1) +
  geom_clone_label(size = TRUE, offset = 0.6) +
  geom_tip_metric("abundance", offset = 0.6, pwidth = 0.22,
                  axis.params = list(axis = "x", title = "Cells",
                                     text.size = 0.7, title.size = 3,
                                     nbreak = 3)) +
  labs(title = "Single-cell tumour clone phylogeny with CNV events",
       fill = "Subclone") +
  theme_tree() +
  theme(legend.position = "right",
        plot.title = element_text(size = 12, face = "bold", hjust = 0))
ggsave("ggtreeClonal/figures/example-tumor-cnv.png", fig1,
       width = 10.5, height = 5.4, dpi = 200, bg = "white")

## ---------------------------------------------------------------------------
## Example 2: lineage tracing with fate transitions and clonal expansion
## ---------------------------------------------------------------------------
tr2 <- read.tree(text = paste0(
  "((((L1:1,L2:1):0.5,L3:1):1,((L4:1,L5:1):0.5,L6:1):1):1,",
  "((L7:1,L8:1):1,L9:2):1);"
))
tr2$node.label <- rep(NA_character_, Nnode(tr2))
tr2$node.label[1] <- "Founder"
meta2 <- data.frame(
  label = tr2$tip.label,
  clone = c(rep("Clone 1", 3), rep("Clone 2", 3), rep("Clone 3", 3)),
  abundance = c(5, 7, 12, 4, 6, 8, 20, 15, 25)
)
p2 <- ggtree(tr2) %<+% meta2
d2 <- p2$data
root <- d2$node[d2$parent == d2$node]
d2$fate <- "Stem"
for (i in seq_len(nrow(d2))) {
  nd <- d2$node[i]
  if (nd == root) next
  tp <- desc_tips(nd, d2)
  if (!length(tp)) next
  if (all(tp %in% paste0("L", 1:3))) d2$fate[i] <- "Progenitor"
  else if (all(tp %in% paste0("L", 4:6))) d2$fate[i] <- "Effector"
  else if (all(tp %in% paste0("L", 7:9))) d2$fate[i] <- "Effector"
  else if (all(tp %in% paste0("L", 1:6))) d2$fate[i] <- "Progenitor"
}
d2$edit <- vector("list", nrow(d2))
for (tp in c("L3", "L6", "L9")) {
  d2$edit[[match(d2$node[match(tp, d2$label)], d2$node)]] <-
    switch(tp, L3 = c("edit-2"), L6 = c("edit-3"), L9 = c("edit-1", "edit-4"))
}
p2$data <- d2

fig2 <- p2 +
  geom_clone_highlight(alpha = 0.14) +
  geom_branch_event("edit", label_args = list(size = 2.7, colour = "grey25")) +
  geom_clone_root(label = "Founder", size = 3.4,
                  label_args = list(size = 2.9, colour = "grey20", hjust = 0)) +
  geom_tiplab(size = 3.1) +
  ggtree::geom_transition("fate", label = FALSE,
                          label_args = list(size = 2.6)) +
  geom_root_distance(offset = 0.04, pwidth = 0.22,
                     axis.params = list(axis = "x", title = "Edits",
                                        text.size = 0.7, title.size = 3,
                                        nbreak = 3)) +
  geom_clone_size(weight = "abundance", offset = 0.04, pwidth = 0.22,
                  axis.params = list(axis = "x", title = "Clone size",
                                     text.size = 0.7, title.size = 3,
                                     nbreak = 3)) +
  labs(title = "Lineage tracing: founder, fate transitions and clonal expansion",
       fill = "Clone", colour = "New fate") +
  theme_tree() +
  theme(legend.position = "right",
        plot.title = element_text(size = 12, face = "bold", hjust = 0)) +
  scale_color_manual(values = c(Progenitor = "#009E73",
                                Effector = "#D55E00"))
ggsave("ggtreeClonal/figures/example-lineage-tracing.png", fig2,
       width = 11, height = 5.4, dpi = 200, bg = "white")
cat("done\n")
