#!/usr/bin/env Rscript
# Reporting only: the topology and branch lengths come from TREE, and no root
# or cluster membership is inferred here.
suppressPackageStartupMessages({library(data.table); library(ape)})

a <- commandArgs(TRUE)
if (length(a) != 4L)
  stop("Usage: tree_report.R tree.treefile metadata.csv assignments-or-NONE report_helpers.R")
source(a[4])
tree <- ape::read.tree(a[1])
if (!inherits(tree, "phylo") || inherits(tree, "multiPhylo"))
  stop("Expected exactly one Newick tree")
vista_validate_sample_ids(tree$tip.label, "Tree tip sample IDs")
if (length(tree$tip.label) < 3L) stop("Tree reporting requires at least three tips")
metadata <- vista_read_metadata(a[2], samples = tree$tip.label)
assignments <- vista_read_assignments(a[3], samples = tree$tip.label)
has_lengths <- !is.null(tree$edge.length)
if (has_lengths && (length(tree$edge.length) != nrow(tree$edge) ||
                    any(!is.finite(tree$edge.length) | tree$edge.length < 0)))
  stop("Tree contains invalid branch lengths")
annotations <- metadata[, .(sample, population)]
if (is.null(assignments)) {
  annotations[, `:=`(K = NA_integer_, dominant_cluster = NA_integer_,
                     assigned_cluster = NA_character_, max_ancestry = NA_real_,
                     assignment_threshold = NA_real_)]
} else {
  for (column in setdiff(names(assignments), "sample"))
    annotations[, (column) := assignments[[column]]]
}
annotations[, `:=`(tree_tip_index = seq_len(.N), tree_display = "unrooted",
                   branch_lengths_available = has_lengths)]
fwrite(annotations, "tree_tip_annotations.csv", na = "NA")

draw_tree <- function(filename, groups = NULL, colours = NULL, legend_title = NULL) {
  n <- length(tree$tip.label)
  # Vector pages grow with the tip count; never replace individual labels.
  tree_size <- max(9, min(40, 5 + sqrt(n) / 1.5 + max(nchar(tree$tip.label)) * 0.04))
  levels <- if (is.null(groups)) character() else names(colours)[names(colours) %in% groups]
  legend_rows <- if (length(levels)) ceiling(length(levels) / 6L) else 0L
  header_height <- 0.8
  legend_height <- if (legend_rows) 0.35 + legend_rows * 0.3 else 0
  pdf(filename, width = tree_size, height = tree_size + header_height + legend_height, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  heights <- if (legend_rows) c(header_height, legend_height, tree_size) else c(header_height, tree_size)
  layout(matrix(seq_along(heights), ncol = 1L), heights = heights)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(0.5, 0.72, "IQ-TREE maximum-likelihood SNP tree", font = 2, cex = 1.05)
  subtitle <- if (has_lengths) "Unrooted display; branch lengths in substitutions per site" else
    "Unrooted topology-only display; branch lengths unavailable"
  if (!is.null(tree$node.label) && any(!is.na(tree$node.label) & nzchar(tree$node.label)))
    subtitle <- paste0(subtitle, "; internal labels retain IQ-TREE support")
  text(0.5, 0.32, subtitle, cex = 0.75)
  if (legend_rows) {
    plot.new()
    labels <- if (identical(legend_title, "sNMF cluster"))
      ifelse(levels == "Admixed", "Admixed (<60%)", paste("Cluster", levels)) else levels
    legend("center", legend = labels, col = colours[levels], pch = 19,
           ncol = min(6L, length(levels)), title = legend_title,
           bty = "n", cex = 0.8, pt.cex = 1.1, y.intersp = 1.1)
  }
  tip_colours <- if (is.null(groups)) rep("#55645E", n) else unname(colours[groups])
  if (anyNA(tip_colours)) stop("No colour defined for a tree annotation")
  par(mar = c(1, 1, 1, 1))
  ape::plot.phylo(tree, type = "unrooted", use.edge.length = has_lengths,
                  tip.color = tip_colours, edge.color = "#858585", edge.width = 0.8,
                  cex = max(0.3, min(0.85, 14 / sqrt(n))), font = 1,
                  no.margin = TRUE, root.edge = FALSE, lab4ut = "axial", underscore = TRUE)
  ape::tiplabels(pch = 19, col = tip_colours, cex = 0.55)
  if (!is.null(tree$node.label)) {
    keep <- !is.na(tree$node.label) & nzchar(tree$node.label)
    if (any(keep)) ape::nodelabels(text = tree$node.label[keep],
                                 node = n + which(keep), frame = "none",
                                 cex = 0.5, col = "#555555")
  }
}

draw_tree("tree_raw.pdf")
draw_tree("tree_population.pdf", annotations$population,
          vista_population_colours(annotations$population), "Population")
if (!is.null(assignments))
  draw_tree("tree_snmf.pdf", annotations$assigned_cluster,
            vista_cluster_colours(unique(assignments$K)), "sNMF cluster")
message("Wrote unrooted tree reports and exact tip annotations",
        if (is.null(assignments)) " without sNMF" else " with 60% categorical sNMF assignments")
