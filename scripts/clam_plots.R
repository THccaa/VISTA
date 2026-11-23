#!/usr/bin/env Rscript
# Reporting only; no clam calculations are rerun here. Schema verified against
# clam's pi.tsv / heterozygosity.tsv and upstream output-format documentation:
# https://cademirch.github.io/clam/reference/output-formats/
# pi is POPULATION diversity, differences/comparisons. Heterozygosity is
# het_total/callable_total, per sample only with --per-sample callable masks.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
# This reporting task is allocated two CPUs; avoid using every host core when
# running outside a container or scheduler cpuset.
setDTthreads(2L)

args <- commandArgs(TRUE)
if (length(args) != 7L)
  stop("Usage: clam_plots.R results metadata.csv assignments-or-NONE smooth_windows sizes-or-NONE chromosome_regex report_helpers.R")
source(args[7])
results <- args[1]; smooth_windows <- suppressWarnings(as.numeric(args[4]))
if (length(smooth_windows) != 1L || !is.finite(smooth_windows) ||
    smooth_windows < 1 || smooth_windows != floor(smooth_windows))
  stop("clam_smooth_windows must be a positive integer")
smooth_windows <- as.integer(smooth_windows)
chromosome_regex <- args[6]
invisible(tryCatch(grepl(chromosome_regex, "chr1", perl = TRUE),
         error = function(e) stop("Invalid clam_chromosome_regex: ", conditionMessage(e))))
missing_input <- function(x) x %in% c("NONE", "-", "")
read_table <- function(path, required) {
  if (!file.exists(path)) stop("Missing input: ", path)
  header <- names(fread(path, nrows = 0L))
  x <- fread(path, na.strings = c("", "NA", "NaN", "nan"), integer64 = "double",
             colClasses = list(character = intersect(c("sample", "population", "chrom"), header)))
  if (!all(required %in% names(x)))
    stop(basename(path), " must contain: ", paste(required, collapse = ", "))
  if (!nrow(x)) stop("Empty input: ", path)
  x
}
same_ids <- function(actual, expected, what) {
  missing <- setdiff(expected, actual); extra <- setdiff(actual, expected)
  if (length(missing) || length(extra))
    stop(what, " mismatch; missing: ", paste(missing, collapse = ", "),
         "; unexpected: ", paste(extra, collapse = ", "))
}
metadata <- vista_read_metadata(args[2])

pi <- read_table(file.path(results, "pi.tsv"),
                 c("chrom", "start", "end", "population", "pi", "comparisons", "differences"))
het <- read_table(file.path(results, "heterozygosity.tsv"),
                  c("chrom", "start", "end", "population", "het_total", "callable_total", "heterozygosity"))
if (!"sample" %in% names(het)) het[, sample := NA_character_]
het[, sample := as.character(sample)]
individual_het <- all(!is.na(het$sample) & nzchar(het$sample))
if (!individual_het && any(!is.na(het$sample) & nzchar(het$sample)))
  stop("heterozygosity.tsv mixes individual and population records")
same_ids(unique(pi$population), unique(metadata$population), "clam pi population IDs versus metadata")
same_ids(unique(het$population), unique(metadata$population), "clam heterozygosity population IDs versus metadata")
if (individual_het) {
  same_ids(unique(het$sample), metadata$sample, "clam sample IDs versus metadata")
  if (any(het$population != metadata$population[match(het$sample, metadata$sample)]))
    stop("clam sample populations disagree with metadata")
} else {
  message("clam supplies population-level heterozygosity (sample masks were not retained); ",
          "showing population summaries, without inventing individual estimates or clusters.")
}
message("clam pi.tsv contains population-level pi; upper summary panel shows one mean per population, not per individual.")

assignments <- vista_read_assignments(args[3], metadata$sample)
cluster_palette <- vista_cluster_colours(if (is.null(assignments)) 1L else assignments$K[1])

validate_windows <- function(x, numerator, denominator, rate, keys, label) {
  for (column in c("start", "end", numerator, denominator, rate)) {
    if (is.logical(x[[column]]) && all(is.na(x[[column]])))
      x[, (column) := as.numeric(get(column))]
    if (!is.numeric(x[[column]])) stop(label, ": ", column, " must be numeric")
  }
  if (anyNA(x$chrom) || any(!nzchar(x$chrom)) || anyNA(x$population))
    stop(label, ": missing chromosome or population")
  if (any(!is.finite(x$start) | !is.finite(x$end) | x$start < 1 |
          x$end < x$start | x$start != floor(x$start) | x$end != floor(x$end)))
    stop(label, ": invalid 1-based inclusive genomic windows")
  if (anyDuplicated(x[, ..keys])) stop(label, ": duplicate entity/window records")
  x[, c(numerator, denominator) := lapply(.SD, as.numeric), .SDcols = c(numerator, denominator)]
  n <- x[[numerator]]; d <- x[[denominator]]; v <- x[[rate]]
  if (any(!is.finite(n) | !is.finite(d) | n < 0 | d < 0 | n > d))
    stop(label, ": invalid numerator/denominator counts")
  if (any(n > 2^53 | d > 2^53))
    stop(label, ": counts exceed exact integer precision in R doubles")
  if (any(d == 0 & (n != 0 | (!is.na(v) & v != 0))))
    stop(label, ": nonzero result with zero denominator")
  expected <- n / pmax(d, 1)
  if (any(d > 0 & (!is.finite(v) | abs(v - expected) > 1e-10 + 1e-6 * abs(expected))))
    stop(label, ": rate disagrees with its numerator/denominator")
  # A single entity must not count a genomic base twice.
  order_columns <- c(setdiff(keys, c("start", "end")), "start", "end")
  setorderv(x, order_columns)
  entity <- setdiff(keys, c("start", "end"))
  overlap <- x[, .(overlap = any(start[-1L] <= head(end, -1L))), by = entity]
  if (any(overlap$overlap)) stop(label, ": overlapping windows for the same entity")
}
validate_windows(pi, "differences", "comparisons", "pi",
                 c("chrom", "population", "start", "end"), "pi.tsv")
validate_windows(het, "het_total", "callable_total", "heterozygosity",
                 c("chrom", if (individual_het) "sample" else "population", "start", "end"),
                 "heterozygosity.tsv")
all_zero_het <- all(het$het_total == 0) && any(het$callable_total > 0) && any(pi$differences > 0)
if (all_zero_het)
  warning("All reported heterozygous-site counts are zero despite population polymorphism. ",
          "Raw zeros are preserved; verify VCF genotypes and the clam version/callable mode ",
          "before interpreting this as biological absence of heterozygosity.")
ratio <- function(n, d) ifelse(d > 0, n / d, NA_real_)

# Totals of counts, never unweighted averages of window rates. Include all
# contigs in overall summaries; the main genomic panel selects chromosomes.
pop_summary <- pi[, .(pi_differences = sum(differences), pi_comparisons = sum(comparisons)), by = population]
pop_summary[, `:=`(level = "population", sample = NA_character_,
                   mean_pi = ratio(pi_differences, pi_comparisons),
                   pi_scope = "within_population")]
het_keys <- if (individual_het) c("sample", "population") else "population"
het_summary <- het[, .(het_total = sum(het_total), callable_total = sum(callable_total)), by = het_keys]
het_summary[, mean_heterozygosity := ratio(het_total, callable_total)]
if (individual_het) {
  het_summary[, `:=`(level = "individual", mean_pi = NA_real_,
                     pi_scope = "individual_pi_unavailable")]
  if (!is.null(assignments)) {
    idx <- match(het_summary$sample, assignments$sample)
    het_summary[, `:=`(K = assignments$K[idx], dominant_cluster = assignments$dominant_cluster[idx],
                       assigned_cluster = assignments$assigned_cluster[idx],
                       max_ancestry = assignments$max_ancestry[idx],
                       assignment_threshold = assignments$assignment_threshold[idx])]
  }
  summary_data <- rbindlist(list(pop_summary, het_summary), use.names = TRUE, fill = TRUE)
} else {
  summary_data <- merge(pop_summary, het_summary, by = "population", all = TRUE, sort = TRUE)
}
for (column in c("K", "dominant_cluster", "max_ancestry", "assignment_threshold"))
  if (!column %in% names(summary_data)) summary_data[, (column) := NA_real_]
if (!"assigned_cluster" %in% names(summary_data)) summary_data[, assigned_cluster := NA_character_]
summary_data[, summary_scope := "all_clam_contigs"]
summary_data[, heterozygosity_diagnostic := ifelse(all_zero_het & !is.na(het_total),
                  "all_reported_het_counts_zero_verify_source", NA_character_)]
setorderv(summary_data, c("level", "population", "sample"), na.last = TRUE)
fwrite(summary_data, "clam_individual_summary.csv", na = "NA")

plot_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "top", plot.title = element_text(face = "bold", size = 12))
summary_panel <- function(x, column, title, y_label, colour_individuals = FALSE) {
  d <- copy(x)
  d[, value := get(column)]
  invalid <- sum(!is.finite(d$value))
  d <- d[is.finite(value)]
  p <- ggplot(d, aes(x = "", y = value))
  if (nrow(d) >= 3L && uniqueN(d$value) > 1L)
    p <- p + geom_violin(fill = "#EBE7E1", colour = "#AAA49C", width = 0.7, trim = TRUE)
  if (colour_individuals && !is.null(assignments)) {
    d[, cluster := factor(as.character(assigned_cluster), levels = names(cluster_palette))]
    p <- p + geom_point(data = d, aes(colour = cluster),
                        position = position_jitter(width = 0.12, height = 0, seed = 42), size = 2.1) +
      scale_colour_manual(values = cluster_palette, name = "sNMF cluster (60% threshold)", drop = TRUE) +
      guides(colour = guide_legend(nrow = max(1L, ceiling(uniqueN(d$assigned_cluster) / 6)), byrow = TRUE))
  } else {
    p <- p + geom_point(position = position_jitter(width = 0.12, height = 0, seed = 42),
                        colour = "#687C72", size = 2.1)
  }
  subtitle <- paste0("One point per ", if (colour_individuals) "individual" else "population",
                     "; totals weighted by ", if (column == "mean_pi") "pairwise comparisons" else "callable sites")
  if (invalid) subtitle <- paste0(subtitle, "; ", invalid, " with no callable denominator omitted")
  p + plot_theme + labs(title = title, subtitle = subtitle, x = NULL, y = y_label) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}
pi_panel <- summary_panel(summary_data[level == "population"], "mean_pi",
                          "Nucleotide diversity: population estimates",
                          expression("Mean within-population " * pi * " (differences / comparison)"))
if (individual_het) {
  het_panel <- summary_panel(summary_data[level == "individual"], "mean_heterozygosity",
                             "Individual heterozygosity", "Heterozygous sites / callable site", TRUE)
} else {
  het_panel <- summary_panel(summary_data[level == "population"], "mean_heterozygosity",
                             "Heterozygosity: population estimates", "Heterozygous sites / callable sample-site")
}
if (all_zero_het) het_panel <- het_panel +
  labs(caption = "All reported heterozygous-site counts are zero;\nverify source VCF and clam mode.")
draw_panels <- function(upper, lower, filename, width, height) {
  # Align plot regions with base grid; no extra container packages required.
  pdf(filename, width = width, height = height, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  grid::grid.newpage()
  # A shared cluster legend belongs above the entire two-panel figure.
  lower_grob <- ggplotGrob(lower)
  legend_idx <- which(grepl("^guide-box", lower_grob$layout$name) &
                        vapply(lower_grob$grobs, inherits, logical(1), what = "gtable"))
  legend <- if (length(legend_idx)) lower_grob$grobs[[legend_idx[1]]] else NULL
  if (!is.null(legend)) {
    upper <- upper + theme(legend.position = "none")
    lower <- lower + theme(legend.position = "none")
  }
  g1 <- ggplotGrob(upper); g2 <- ggplotGrob(lower)
  widths <- grid::unit.pmax(g1$widths, g2$widths)
  g1$widths <- widths; g2$widths <- widths
  rows <- if (is.null(legend)) 2L else 3L
  heights <- if (is.null(legend)) grid::unit(c(1, 1), "null") else
    grid::unit.c(grid::grobHeight(legend) + grid::unit(0.1, "in"), grid::unit(c(1, 1), "null"))
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(rows, 1, heights = heights)))
  if (!is.null(legend)) {
    grid::pushViewport(grid::viewport(layout.pos.row = 1)); grid::grid.draw(legend); grid::upViewport()
  }
  grid::pushViewport(grid::viewport(layout.pos.row = rows - 1L)); grid::grid.draw(g1); grid::upViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = rows)); grid::grid.draw(g2); grid::upViewport(2)
}
draw_panels(pi_panel, het_panel, "clam_individual_summary.pdf", 8, 9)

# Retain source records as well as the pooled estimates in one long CSV.
original <- rbindlist(list(
  pi[, .(chrom, start, end, statistic = "pi", row_type = "original", level = "population",
         population, sample = NA_character_, numerator = differences, denominator = comparisons,
         value = pi)],
  het[, .(chrom, start, end, statistic = "heterozygosity", row_type = "original",
          level = if (individual_het) "individual" else "population", population, sample,
          numerator = het_total, denominator = callable_total, value = heterozygosity)]))
pooled <- original[, .(numerator = sum(numerator), denominator = sum(denominator)),
                   by = .(chrom, start, end, statistic)]
pooled[, `:=`(value = ratio(numerator, denominator), row_type = "pooled",
              level = ifelse(statistic == "pi", "pooled_within_population", "pooled_sample_sites"),
              population = NA_character_, sample = NA_character_)]

# Natural order uses digit runs rather than lexicographic chr1/chr10/chr2.
natural_key <- function(x) vapply(x, function(s) {
  tokens <- regmatches(tolower(s), gregexpr("[0-9]+|[^0-9]+", tolower(s), perl = TRUE))[[1L]]
  paste(vapply(tokens, function(t) if (grepl("^[0-9]+$", t)) sprintf("%020.0f", as.numeric(t)) else t,
               character(1)), collapse = "")
}, character(1))
sizes <- data.table(chrom = character(), chromosome_length = numeric())
if (!missing_input(args[5]) && file.exists(args[5]) && file.info(args[5])$size > 0) {
  sizes_input <- fread(args[5], header = FALSE, colClasses = list(character = 1L), select = 1:2)
  setnames(sizes_input, c("chrom", "chromosome_length"))
  if (nrow(sizes_input) && identical(sizes_input$chrom[1], "chrom")) sizes_input <- sizes_input[-1]
  sizes_input[, chromosome_length := suppressWarnings(as.numeric(chromosome_length))]
  if (anyNA(sizes_input$chrom) || anyDuplicated(sizes_input$chrom) ||
      any(!is.finite(sizes_input$chromosome_length) | sizes_input$chromosome_length < 1))
    stop("Chromosome sizes must contain unique chromosome IDs and positive lengths")
  sizes <- sizes_input
}
observed <- pooled[, .(observed_end = max(end)), by = chrom]
chromosomes <- merge(observed, sizes, by = "chrom", all = TRUE)
chromosomes[, included_main := grepl(chromosome_regex, chrom, perl = TRUE)]
chromosomes[, length_source := ifelse(is.finite(chromosome_length), "provided_length", "observed_maximum_window_end")]
chromosomes[!is.finite(chromosome_length), chromosome_length := observed_end]
if (any(chromosomes$length_source == "observed_maximum_window_end" & chromosomes$included_main))
  warning("Chromosome lengths absent for some chromosomes; using observed maximum window end (not known full chromosome length)")
setorderv(chromosomes, "chrom")
chromosomes <- chromosomes[order(natural_key(chrom))]
chromosomes[, offset := NA_real_]
chromosomes[included_main == TRUE, offset := c(0, head(cumsum(chromosome_length), -1L))]
if (!any(chromosomes$included_main))
  warning("No chromosomes match clam_chromosome_regex; genomic PDF will explain this; CSV retains all windows")

genome_data <- rbindlist(list(original, pooled), use.names = TRUE, fill = TRUE)
genome_data <- merge(genome_data, chromosomes[, .(chrom, chromosome_length, included_main, length_source, offset)],
                     by = "chrom", all.x = TRUE, sort = FALSE)
# Preserve original start/end while clipping only display positions for a final
# window that extends beyond a known chromosome end.
genome_data[, `:=`(display_start = pmin(start, chromosome_length), display_end = pmin(end, chromosome_length))]
genome_data[, cumulative_position := offset + (display_start + display_end) / 2]
if (any(genome_data$start > genome_data$chromosome_length))
  stop("A clam window starts beyond the supplied chromosome length; verify assembly/VCF/FAI agreement")
genome_data[, `:=`(smoothed_value = NA_real_, smoothing_segment = NA_integer_,
                   smooth_windows = smooth_windows, smoothed_numerator = NA_real_, smoothed_denominator = NA_real_)]
idx <- which(genome_data$row_type == "pooled")
p <- copy(genome_data[idx])
setorder(p, statistic, chrom, start, end)
if (any(p[, .(overlap = any(start[-1L] <= head(end, -1L))), by = .(statistic, chrom)]$overlap))
  stop("Window grids differ between entities and overlap after pooling; cannot aggregate incompatible windows")
# Missing/zero-denominator windows and EVERY uncovered gap break segments.
# Centered rolling totals use up to n contiguous windows, truncated at ends.
p[, smoothing_segment := cumsum(c(TRUE, start[-1L] > head(end, -1L) + 1 |
                                       !is.finite(value[-1L]) | !is.finite(head(value, -1L)))),
  by = .(statistic, chrom)]
p[is.finite(value), c("smoothed_numerator", "smoothed_denominator") := {
  n <- .N; left <- floor((smooth_windows - 1L) / 2L); right <- smooth_windows - 1L - left
  lo <- pmax(1L, seq_len(n) - left); hi <- pmin(n, seq_len(n) + right)
  cn <- c(0, cumsum(numerator)); cd <- c(0, cumsum(denominator))
  list(cn[hi + 1L] - cn[lo], cd[hi + 1L] - cd[lo])
}, by = .(statistic, chrom, smoothing_segment)]
p[, smoothed_value := ratio(smoothed_numerator, smoothed_denominator)]
chromosome_rows <- chromosomes[, .(chrom, row_type = "chromosome", chromosome_length,
                                    included_main, length_source, offset)]
genome_data <- rbindlist(list(genome_data[row_type == "original"], p, chromosome_rows),
                         use.names = TRUE, fill = TRUE)
genome_data[, heterozygosity_diagnostic := ifelse(all_zero_het & statistic == "heterozygosity",
                  "all_reported_het_counts_zero_verify_source", NA_character_)]
setorderv(genome_data, c("chrom", "statistic", "start", "end", "row_type", "population", "sample"), na.last = TRUE)
fwrite(genome_data, "clam_genomewide_pi_het.csv", na = "NA")

chrom_plot <- chromosomes[included_main == TRUE]
genome_panel <- function(stat, title, ylabel) {
  if (!nrow(chrom_plot)) return(ggplot() + theme_void() +
    annotate("text", x = 0, y = 0, label = "No chromosome IDs match clam_chromosome_regex.\nOriginal windows remain in the CSV.") +
    labs(title = title))
  raw <- genome_data[row_type == "original" & included_main == TRUE & statistic == stat &
                       denominator > 0 & is.finite(value)]
  avg <- p[included_main == TRUE & statistic == stat & is.finite(smoothed_value)]
  ggplot() +
    geom_vline(xintercept = chrom_plot$offset[-1L], colour = "#D7D3CD", linewidth = 0.35) +
    geom_point(data = raw, aes(cumulative_position, value), colour = "#909A98", alpha = 0.2, size = 0.5) +
    geom_line(data = avg, aes(cumulative_position, smoothed_value,
                            group = interaction(chrom, smoothing_segment)), colour = "#695B72", linewidth = 0.7) +
    geom_point(data = avg, aes(cumulative_position, smoothed_value), colour = "#695B72", size = 0.55) +
    scale_x_continuous(breaks = chrom_plot$offset + chrom_plot$chromosome_length / 2,
                       labels = chrom_plot$chrom, limits = c(0, sum(chrom_plot$chromosome_length)),
                       expand = expansion(mult = c(0, 0))) +
    plot_theme + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                       panel.grid.major.y = element_line(colour = "#ECEAE6")) +
    labs(title = title, subtitle = sprintf("Background: original estimates; line: pooled rolling totals of up to %d windows", smooth_windows),
         x = "Chromosomes (cumulative genomic position; spacing in bp)", y = ylabel)
}
gp <- genome_panel("pi", "Genome-wide nucleotide diversity", expression("Within-population " * pi * " (differences / comparison)"))
gh <- genome_panel("heterozygosity", "Genome-wide heterozygosity", "Heterozygous sites / callable sample-site")
if (all_zero_het) gh <- gh +
  labs(caption = "All reported heterozygous-site counts are zero;\nverify source VCF and clam mode.")
draw_panels(gp, gh, "clam_genomewide_pi_het.pdf", max(11, nrow(chrom_plot) * 0.45), 8)
message("Wrote clam summary and genome-wide PDFs/CSVs; all original windows retained. ",
        "pi pools within-population comparisons only (not total-population diversity).")
