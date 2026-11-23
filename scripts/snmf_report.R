#!/usr/bin/env Rscript
# Reporting only: reads completed LEA fits; never runs LEA::snmf().
suppressPackageStartupMessages({library(data.table); library(LEA); library(ggplot2)})

main <- function(a) {
  if (length(a) != 6L)
    stop("Usage: snmf_report.R project.snmfProject sample_order.tsv cross_entropy.csv metadata.csv alpha.txt report_helpers.R")
  source(a[6])
  ids <- readLines(a[2], warn = FALSE)
  vista_validate_sample_ids(ids, "sample_order IDs")
  ce <- fread(a[3])
  # Q rows follow genotype columns; metadata are matched by exact IDs.
  metadata <- vista_read_metadata(a[4], samples = ids)
  alpha <- suppressWarnings(as.numeric(readLines(a[5], warn = FALSE)[1]))
  if (!is.finite(alpha)) stop("alpha file must contain a finite number")
  if (!all(c("K", "run", "cross_entropy") %in% names(ce)))
    stop("cross-entropy table must have columns K, run, cross_entropy")
  if (!nrow(ce) || !is.numeric(ce$K) || !is.numeric(ce$run) ||
      !is.numeric(ce$cross_entropy) || any(!is.finite(as.matrix(ce[, .(K, run, cross_entropy)]))) ||
      any(ce$K != as.integer(ce$K) | ce$K < 1) ||
      any(ce$run != as.integer(ce$run) | ce$run < 1) || anyDuplicated(ce[, .(K, run)]))
    stop("cross-entropy table requires finite values and unique positive integer K/run pairs (K >= 1)")
  proj <- LEA::load.snmfProject(a[1])
  ks <- sort(unique(as.integer(ce$K)))
  if (!identical(ks, sort(unique(as.integer(proj@K)))))
    stop("cross-entropy table and sNMF project disagree on the K values")
  if (length(proj@n) != 1L || proj@n != length(ids))
    stop("sNMF project has ", proj@n, " individuals; sample_order has ", length(ids))
  cluster_colours <- vista_cluster_colours(max(ks))

  # LEA cross-entropy measures prediction of masked genotypes: smaller is
  # better. Choose each K's minimum, then the global minimum across tested K.
  # Exact ties resolve to smaller K, then smaller run. Evanno's likelihood
  # delta-K statistic does not apply to these cross-entropy values.
  setorder(ce, K, run)
  best <- ce[order(cross_entropy, K, run)][1]
  method <- "minimum_masked_genotype_cross_entropy"
  message(sprintf("Selected K=%d, run=%d by %s (cross-entropy %.12g; exact ties: smaller K, then run)",
                  best$K, best$run, method, best$cross_entropy))
  best_per_k <- ce[, .SD[which.min(cross_entropy)], by = K]
  q_by_k <- list()
  for (k in ks) {
    source_ce <- as.numeric(LEA::cross.entropy(proj, K = k))
    ce_k <- ce[K == k]
    if (!identical(as.integer(ce_k$run), seq_along(source_ce)) ||
        any(!is.finite(source_ce)) ||
        !isTRUE(all.equal(ce_k$cross_entropy, source_ce, tolerance = 1e-10, check.attributes = FALSE)))
      stop("cross-entropy table does not reproduce every project run for K = ", k)
    r <- best_per_k[K == k, run]
    if (r != which.min(source_ce))
      stop("Cross-entropy table and project disagree on the best run for K=", k,
           "; regenerate the table from the saved project (CSV rounding can change near-ties)")
    raw_q <- LEA::Q(proj, K = k, run = r)
    if (!is.matrix(raw_q) || !is.numeric(raw_q) ||
        !identical(dim(raw_q), c(length(ids), as.integer(k))))
      stop("Invalid Q dimensions for K=", k, ", run=", r, ": expected ",
           length(ids), " rows x ", k, " columns, got ", paste(dim(raw_q), collapse = " x "))
    invalid <- which(!is.finite(raw_q) | raw_q < 0 | raw_q > 1, arr.ind = TRUE)
    if (nrow(invalid)) {
      i <- invalid[1, 1]; j <- invalid[1, 2]
      stop("Invalid Q value for K=", k, ", run=", r, ", sample=", ids[i],
           ", cluster=", j, ": ", raw_q[i, j], "; Q must be finite and in [0,1]")
    }
    sums <- rowSums(raw_q)
    # LEA text output rounds coefficients. Accept only rounding-sized error;
    # never replace NA, lost samples, or genuinely invalid ancestry with zero.
    invalid_sums <- which(abs(sums - 1) > 1e-4)
    if (length(invalid_sums))
      stop("Q row sums differ from 1 by > 1e-4 for K=", k, ", run=", r, ": ",
           paste(sprintf("%s=%.9g", ids[invalid_sums], sums[invalid_sums]), collapse = ", "))
    message(sprintf("K=%d run=%d: validated %d x %d Q; max |row sum - 1| = %.3g",
                    k, r, nrow(raw_q), ncol(raw_q), max(abs(sums - 1))))
    q <- as.data.table(raw_q)
    ancestry_columns <- paste0("ancestry_", seq_len(k))
    setnames(q, ancestry_columns)
    q[, `:=`(sample = ids, population = metadata$population)]
    # Preserve the source coefficients and input sample order in existing CSVs.
    fwrite(q, sprintf("sNMF_K%02d_Q.csv", k))
    fwrite(q[, lapply(.SD, mean), by = population, .SDcols = ancestry_columns],
           sprintf("sNMF_K%02d_population_Q.csv", k))
    assigned <- max.col(raw_q, ties.method = "first")
    membership <- raw_q[cbind(seq_along(ids), assigned)]
    if (k == best$K)
      fwrite(data.table(sample = ids, K = k, dominant_cluster = assigned,
                        assigned_cluster = ifelse(membership >= vista_assignment_threshold,
                                                   as.character(assigned), "Admixed"),
                        max_ancestry = membership, assignment_threshold = vista_assignment_threshold, run = r),
             "sNMF_best_assignment.tsv", sep = "\t")
    q[, `:=`(assigned_cluster = assigned, max_ancestry = membership)]
    setorderv(q, c("assigned_cluster", "max_ancestry", "sample"), c(1L, -1L, 1L))
    q[, x := seq_len(.N)]
    z <- melt(q, id.vars = c("sample", "population", "assigned_cluster", "max_ancestry", "x"),
              measure.vars = ancestry_columns, variable.name = "cluster", value.name = "Q")
    z[, cluster := factor(sub("^ancestry_", "", cluster), levels = as.character(seq_len(k)))]
    if (nrow(z) != length(ids) * k || anyNA(z$cluster) ||
        !identical(z[, .N, by = sample]$N, rep(as.integer(k), length(ids))))
      stop("Ancestry reshaping lost or duplicated a sample for K = ", k)
    q_by_k[[as.character(k)]] <- list(data = z, labels = q$sample, run = r)
  }
  fwrite(data.table(K = best$K, run = best$run, cross_entropy = best$cross_entropy,
                    selection_method = method,
                    tie_break = "smaller_K_then_smaller_run", tested_K_min = min(ks), tested_K_max = max(ks),
                    assignment_threshold = vista_assignment_threshold),
         "sNMF_best_k.tsv", sep = "\t")

  pdf("sNMF_ancestry.pdf", width = max(16, length(ids) * 0.16),
      height = max(7, 5.5 + max(nchar(ids)) * 0.06) +
        max(0, ceiling(max(ks) / 8) - 2) * 0.25, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  for (k in ks) {
    d <- q_by_k[[as.character(k)]]
    # Old ylim(0,1) scale limits censored entire stacked segments when rounded
    # Q sums slightly exceeded 1. position_fill makes only the display of
    # already validated near-unit rows exactly 0..1; exported Q is unchanged.
    print(ggplot(d$data, aes(x, Q, fill = cluster, group = cluster)) +
      geom_col(width = 1, position = "fill", colour = NA) +
      scale_fill_manual(values = cluster_colours, breaks = as.character(seq_len(k))) +
      scale_x_continuous(breaks = seq_along(d$labels), labels = d$labels, expand = c(0, 0)) +
      scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
      coord_cartesian(ylim = c(0, 1)) +
      theme_bw(base_size = 11) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7),
            axis.ticks.x = element_blank(), panel.grid = element_blank(),
            legend.position = "top") +
      guides(fill = guide_legend(nrow = ceiling(k / 8), byrow = TRUE)) +
      labs(title = sprintf("sNMF K=%d (selected run %d, alpha=%g)", k, d$run, alpha),
           subtitle = "Ordered by dominant cluster, decreasing membership, then sample ID",
           x = "Sample", y = "Ancestry proportion", fill = "Cluster"))
  }
  print(ggplot(ce, aes(K, cross_entropy)) +
    geom_point(alpha = .3, colour = "#759BA5") +
    geom_line(data = best_per_k, aes(group = 1), colour = "#687C72") +
    geom_point(data = best, shape = 21, size = 3, fill = "#C49A5A") +
    scale_x_continuous(breaks = ks) + theme_bw(base_size = 11) +
    labs(title = sprintf("sNMF cross-entropy (selected K=%d, run=%d)", best$K, best$run),
         subtitle = "Minimum masked-genotype cross-entropy; ties: smaller K, then run",
         x = "K", y = "Cross-entropy"))
}

main(commandArgs(TRUE))
