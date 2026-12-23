#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
  library(plotly)
})

################################################################################
# 1. Load fastp and mapping QC
################################################################################

input_dir <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "."
fps <- list.files(input_dir, pattern = "\\.fastp\\.json$", full.names = TRUE)
cts <- list.files(input_dir, pattern = "\\.map_counts\\.csv$", full.names = TRUE)
chs <- list.files(input_dir, pattern = "\\.per_chr\\.csv$", full.names = TRUE)
if (!length(fps) || !length(cts) || !length(chs)) stop("Missing fastp or mapping QC files")

get_num <- function(x, name) if (is.null(x) || is.null(x[[name]])) NA_real_ else as.numeric(x[[name]])
read_fastp <- function(f) {
  j <- fromJSON(f)
  a <- sub("\\.fastp\\.json$", "", basename(f))
  b <- j$summary$before_filtering
  t <- j$summary$after_filtering
  s <- data.table(
    sample = a, raw_reads = get_num(b, "total_reads"), filtered_reads = get_num(t, "total_reads"),
    raw_bases = get_num(b, "total_bases"), filtered_bases = get_num(t, "total_bases"),
    raw_q20_pct = 100 * get_num(b, "q20_rate"), filtered_q20_pct = 100 * get_num(t, "q20_rate"),
    raw_q30_pct = 100 * get_num(b, "q30_rate"), filtered_q30_pct = 100 * get_num(t, "q30_rate"),
    raw_gc_pct = 100 * get_num(b, "gc_content"), filtered_gc_pct = 100 * get_num(t, "gc_content"),
    duplication_pct = 100 * get_num(j$duplication, "rate"),
    adapter_trimmed_reads = get_num(j$adapter_cutting, "adapter_trimmed_reads")
  )
  fr <- unlist(j$filtering_result)
  ftab <- data.table(sample = a, filtering_metric = names(fr), read_count = as.numeric(fr))
  list(stats = s, filtering = ftab)
}

fp <- lapply(fps, read_fastp)
raw <- rbindlist(lapply(fp, `[[`, "stats"))
filtering <- rbindlist(lapply(fp, `[[`, "filtering"), fill = TRUE)
map <- rbindlist(lapply(cts, fread), fill = TRUE)
chr <- rbindlist(lapply(chs, fread), fill = TRUE)
if (anyDuplicated(raw$sample) || anyDuplicated(map$sample)) stop("Duplicate sample IDs")
d <- merge(raw, map, by = "sample")
if (nrow(d) != nrow(raw) || nrow(d) != nrow(map)) stop("Fastp and mapping samples do not match")

################################################################################
# 2. Summary tables
################################################################################

# Natural chromosome ordering (chr1, chr2, ..., chr10, ..., chrX, chrY, ...),
# shared by the mapping and variant plots.
order_chromosomes <- function(chromosomes) {
  chr_index <- suppressWarnings(as.integer(sub("^chr([0-9]+).*", "\\1", chromosomes)))
  chromosomes[order(chr_index, chromosomes, na.last = TRUE)]
}

d[, `:=`(
  retained_pct = 100 * filtered_reads / raw_reads,
  mapped_pct_filtered = 100 * primary_mapped_mapq30 / filtered_reads,
  mapped_pct_raw = 100 * primary_mapped_mapq30 / raw_reads,
  chromosome_pct_raw = 100 * chromosome_mapped_mapq30 / raw_reads,
  adapter_trimmed_pct = 100 * adapter_trimmed_reads / raw_reads
)]
filtering <- merge(filtering, d[, .(sample, raw_reads)], by = "sample")
filtering[, percent_raw := 100 * read_count / raw_reads]
filter_wide <- dcast(filtering, sample ~ filtering_metric, value.var = "read_count")
d <- merge(d, filter_wide, by = "sample", all.x = TRUE)
setorder(d, sample)
setorder(filtering, sample, filtering_metric)
fwrite(d, "QC_summary.csv")
fwrite(filtering, "QC_fastp_filtering.csv")

chr <- chr[grepl("^chr", chromosome)]
if (nrow(chr)) {
  # Account for chromosomes with zero mapped reads in some samples
  chr <- merge(CJ(sample = d$sample, chromosome = unique(chr$chromosome)), chr,
               by = c("sample", "chromosome"), all.x = TRUE)
  chr[is.na(reads_mapq30), reads_mapq30 := 0]
  chr <- merge(chr, d[, .(sample, raw_reads, chromosome_mapped_mapq30)], by = "sample")
  chr[, pct_all_raw := 100 * reads_mapq30 / raw_reads]
  chr[, pct_chr_mapped := fifelse(chromosome_mapped_mapq30 > 0,
                                  100 * reads_mapq30 / chromosome_mapped_mapq30, NA_real_)]
  chr[, chromosome := factor(chromosome, levels = order_chromosomes(unique(chr$chromosome)))]
}
fwrite(chr, "QC_per_chromosome.csv")

################################################################################
# 3. PDF plots (violin distributions with individual sample dots)
################################################################################

theme_qc <- theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold", size = 14))
jitter <- position_jitter(width = 0.10, height = 0, seed = 42)

reads <- melt(d[, .(sample, raw_reads, filtered_reads, primary_mapped_mapq30)],
              id.vars = "sample", variable.name = "stage", value.name = "reads")
reads[, stage := factor(stage, levels = c("raw_reads", "filtered_reads", "primary_mapped_mapq30"),
                        labels = c("Raw", "Filtered", "Mapped (MAPQ >= 30)"))]
reads[, hover := sprintf("Accession: %s<br>%s: %s reads", sample, stage,
                         format(reads, big.mark = ",", scientific = FALSE, trim = TRUE))]
p1 <- ggplot(reads, aes(stage, reads / 1e6, fill = stage)) +
  geom_violin(alpha = 0.8, trim = TRUE) +
  geom_point(aes(text = hover), position = jitter, alpha = 0.35, size = 1.3) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.5) +
  scale_fill_manual(values = c("#8FB3CC", "#5681A3", "#315B7D")) +
  labs(title = "Read counts", x = NULL,
       y = "Reads (millions)") + theme_qc + theme(legend.position = "none")

rates <- melt(d[, .(sample, retained_pct, mapped_pct_filtered, mapped_pct_raw, chromosome_pct_raw)],
              id.vars = "sample", variable.name = "metric", value.name = "percentage")
rates[, metric := factor(metric, levels = c("retained_pct", "mapped_pct_filtered",
                                           "mapped_pct_raw", "chromosome_pct_raw"),
                        labels = c("Retained after fastp", "Mapped / filtered",
                                   "Mapped / raw", "Chromosome mapped / raw"))]
rates[, hover := sprintf("Accession: %s<br>%s: %.2f%%", sample, metric, percentage)]
p2 <- ggplot(rates, aes(metric, percentage, fill = metric)) +
  geom_violin(alpha = 0.8, trim = TRUE) +
  geom_point(aes(text = hover), position = jitter, alpha = 0.35, size = 1.3) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.5) +
  scale_fill_manual(values = c("#5681A3", "#315B7D", "#8FB3CC", "#287A62")) +
  labs(title = "Read retention and mapping rates", x = NULL, y = "Reads (%)") +
  theme_qc + theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

metric_order <- c("passed_filter_reads", "low_quality_reads", "too_many_N_reads",
                  "too_short_reads", "low_complexity_reads", "too_long_reads")
metric_order <- c(intersect(metric_order, unique(filtering$filtering_metric)),
                  setdiff(sort(unique(filtering$filtering_metric)), metric_order))
filtering[, filtering_metric := factor(filtering_metric, levels = metric_order)]
filtering[, filter_label := factor(gsub("_", " ", as.character(filtering_metric)),
                                  levels = gsub("_", " ", metric_order))]
filtering[, filter_group := fifelse(as.character(filtering_metric) == "passed_filter_reads",
                                    "Retained", "Filtered out")]
filtering[, hover := sprintf("Accession: %s<br>%s: %s reads (%.2f%%)", sample,
                             filter_label, format(read_count, big.mark = ",", trim = TRUE), percent_raw)]
p3 <- ggplot(filtering, aes(filter_label, percent_raw)) +
  geom_violin(fill = "#5681A3", alpha = 0.8, trim = TRUE) +
  geom_point(aes(text = hover), position = jitter, alpha = 0.35, size = 1.2) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.5) +
  facet_wrap(~filter_group, ncol = 1, scales = "free_y") +
  labs(title = "fastp filtering results", x = NULL, y = "Raw reads (%)") +
  theme_qc + theme(axis.text.x = element_text(angle = 20, hjust = 1))

quality <- melt(d[, .(sample, raw_q20_pct, filtered_q20_pct, raw_q30_pct,
                      filtered_q30_pct, raw_gc_pct, filtered_gc_pct)],
                id.vars = "sample", variable.name = "variable", value.name = "percentage")
quality[, stage := factor(fifelse(grepl("^raw_", variable), "Raw", "Filtered"),
                          levels = c("Raw", "Filtered"))]
quality[, metric := sub("_pct$", "", sub("^(raw|filtered)_", "", variable))]
quality[, metric := factor(metric, levels = c("q20", "q30", "gc"),
                           labels = c("Q20 bases", "Q30 bases", "GC content"))]
quality[, hover := sprintf("Accession: %s<br>%s (%s): %.2f%%", sample, metric, stage, percentage)]
p4 <- ggplot(quality, aes(stage, percentage, fill = stage)) +
  geom_violin(alpha = 0.8, trim = TRUE) +
  geom_point(aes(text = hover), position = jitter, alpha = 0.35, size = 1.2) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.5) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(Raw = "#8FB3CC", Filtered = "#315B7D")) +
  labs(title = "Sequence quality", x = NULL, y = "Bases (%)") +
  theme_qc + theme(legend.position = "none")

if (nrow(chr)) {
  chr[, hover := sprintf("Accession: %s<br>Chromosome: %s<br>Mapped: %s reads<br>Chromosome fraction: %.2f%%",
                          sample, chromosome, format(reads_mapq30, big.mark = ",", trim = TRUE),
                          pct_chr_mapped)]
  p5 <- ggplot(chr, aes(chromosome, pct_chr_mapped)) +
    geom_violin(fill = "#315B7D", alpha = 0.8, trim = TRUE) +
    geom_point(aes(text = hover), position = jitter, alpha = 0.3, size = 1.1) +
    stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2) +
    labs(title = "Chromosome-specific mapping",
         x = "Chromosome", y = "Chromosome-mapped reads (%)") +
    theme_qc + theme(axis.text.x = element_text(angle = 60, hjust = 1))
} else {
  p5 <- ggplot() + annotate("text", x = 0, y = 0, label = "No chromosome data") +
    theme_void() + labs(title = "Chromosome-specific mapping")
}

################################################################################
# 3b. Variant/LD-pruning QC (source: VARIANT_QC tables staged by R_QC_REPORT)
################################################################################

# All report sections live in this one ordered, named list. Both the PDF and
# the HTML are generated from it, and plots are referenced by name (never by
# numeric position), so a missing or extra plot can never shift another plot
# under the wrong heading.
sections <- list(
  read_counts           = list(heading = "Read counts",                 plot = p1),
  read_retention        = list(heading = "Read retention and mapping",  plot = p2),
  fastp_filtering       = list(heading = "fastp filtering results",    plot = p3),
  sequence_quality      = list(heading = "Sequence quality",          plot = p4),
  mapping_by_chromosome = list(heading = "Mapping by chromosome",       plot = p5)
)

# Read a VARIANT_QC table when present and usable; NULL when absent/empty/malformed.
read_variant_table <- function(file, required_cols) {
  if (!file.exists(file) || file.size(file) == 0) return(NULL)
  dt <- tryCatch(fread(file), error = function(e) NULL)
  if (is.null(dt) || !nrow(dt) || !all(required_cols %in% names(dt))) return(NULL)
  dt
}

# Explicit placeholder for a section whose data are absent: the section is
# reported as unavailable instead of being silently omitted or filled with an
# unrelated plot.
placeholder_plot <- function(title, message) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = message, size = 4.5) +
    labs(title = title) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 14))
}

# SNP counts per chromosome: full filtered VCF vs LD-pruned VCF, exactly as
# counted by VARIANT_QC (QC_variant_chr.csv: full_snps / ld_pruned_snps).
snp_section <- list(heading = "SNP counts by chromosome (full and LD-pruned)")
var_chr <- read_variant_table("QC_variant_chr.csv",
                              c("chromosome", "full_snps", "ld_pruned_snps"))
if (!is.null(var_chr)) {
  var_chr[, chromosome := factor(chromosome, levels = order_chromosomes(unique(chromosome)))]
  var_long <- melt(var_chr, id.vars = "chromosome",
                   measure.vars = c("full_snps", "ld_pruned_snps"),
                   variable.name = "dataset", value.name = "snps")
  var_long[, dataset := factor(dataset, levels = c("full_snps", "ld_pruned_snps"),
                               labels = c("Full filtered", "LD pruned"))]
  var_long[, hover := sprintf("Chromosome: %s<br>%s: %s SNPs", chromosome, dataset,
                              format(snps, big.mark = ",", scientific = FALSE, trim = TRUE))]
  snp_section$plot <- ggplot(var_long, aes(chromosome, snps, fill = dataset)) +
    geom_col(aes(text = hover), position = "dodge") +
    scale_fill_manual(values = c("Full filtered" = "#8FB3CC", "LD pruned" = "#315B7D")) +
    labs(title = "SNP counts before and after LD pruning", x = "Chromosome",
         y = "Number of SNPs", fill = NULL) +
    theme_qc + theme(axis.text.x = element_text(angle = 65, hjust = 1))
} else {
  snp_section$plot <- placeholder_plot(
    "SNP counts before and after LD pruning",
    "SNP-count data not available:\nQC_variant_chr.csv (per-chromosome SNP counts from VARIANT_QC) is missing or empty for this run.")
}

# Native Plotly version of the genotype QC plot with an explicit secondary
# y-axis (ggplotly does not reliably convert a ggplot2 sec_axis). `dt` is the
# long table carrying both the original percentages and the scaled plotting
# values; hover text uses the original percentages.
genotype_plotly <- function(dt, scale_factor, col_missing, col_het) {
  set.seed(42)
  dt[, xcen := as.numeric(metric)]
  dt[, xpos := xcen + runif(.N, -0.10, 0.10)]
  ymax <- max(dt$percentage_plot, na.rm = TRUE)
  if (!is.finite(ymax) || ymax <= 0) ymax <- 1
  ymax <- ymax * 1.05
  med <- dt[, .(y = median(percentage_plot, na.rm = TRUE)), by = metric]
  p <- plotly::plot_ly(height = 600)
  for (m in levels(dt$metric)) {
    d <- dt[metric == m]
    col <- if (m == "Missing genotypes") col_missing else col_het
    ax <- if (m == "Missing genotypes") "y" else "y2"
    p <- plotly::add_trace(p, type = "violin", data = d, x = ~xcen, y = ~percentage_plot, name = m,
                           fillcolor = col, line = list(color = col), opacity = .8,
                           points = FALSE, spanmode = "hard",
                           box = list(visible = FALSE), meanline = list(visible = FALSE),
                           hoverinfo = "skip", showlegend = FALSE, legendgroup = m, yaxis = ax)
    p <- plotly::add_markers(p, data = d, x = ~xpos, y = ~percentage_plot, text = ~hover,
                             hoverinfo = "text",
                             marker = list(color = "#333333", opacity = .35, size = 6),
                             showlegend = FALSE, legendgroup = m, yaxis = ax)
    p <- plotly::add_markers(p, data = med[metric == m], x = ~as.numeric(metric), y = ~y,
                             marker = list(symbol = "circle", size = 10, color = "white",
                                           line = list(color = "#333333", width = 1)),
                             hoverinfo = "skip", showlegend = FALSE, legendgroup = m, yaxis = ax)
  }
  plotly::layout(p,
                 xaxis = list(title = "", range = c(0.4, 2.6), tickvals = c(1, 2),
                              ticktext = c("Missing genotypes", "Heterozygous among called")),
                 yaxis = list(title = list(text = "Missing genotypes (%)",
                                          font = list(color = col_missing)),
                              tickfont = list(color = col_missing), range = c(0, ymax)),
                 yaxis2 = list(title = list(text = "Heterozygous among called (%)",
                                           font = list(color = col_het)),
                               tickfont = list(color = col_het), range = c(0, ymax / scale_factor),
                               overlaying = "y", side = "right"),
                 margin = list(r = 70, t = 50))
}

# Per-sample genotype missingness / heterozygosity on the full filtered SNPs
# (QC_variant_samples.csv from VARIANT_QC). Missingness is usually much higher
# than heterozygosity, so each metric gets its own y-axis: heterozygosity is
# scaled by a dynamic factor for plotting only, while the underlying data,
# hover text and exported tables keep the original percentages.
geno_section <- list(heading = "Genotype missingness and heterozygosity")
var_samples <- read_variant_table("QC_variant_samples.csv",
                                  c("sample", "missing_pct", "heterozygous_pct_called"))
if (!is.null(var_samples)) {
  col_missing <- "#0072B2"  # Okabe-Ito blue
  col_het <- "#E69F00"      # Okabe-Ito orange
  max_missing <- max(var_samples$missing_pct, na.rm = TRUE)
  max_het <- max(var_samples$heterozygous_pct_called, na.rm = TRUE)
  if (!is.finite(max_missing)) max_missing <- 0
  if (!is.finite(max_het)) max_het <- 0
  # Scaling factor from the observed maxima; 1 when either maximum is zero,
  # so the axes never divide by zero.
  scale_factor <- if (max_missing > 0 && max_het > 0) max_missing / max_het else 1
  sample_long <- melt(var_samples[, .(sample, missing_pct, heterozygous_pct_called)],
                      id.vars = "sample", variable.name = "metric", value.name = "percentage")
  sample_long[, metric := factor(metric, levels = c("missing_pct", "heterozygous_pct_called"),
                                 labels = c("Missing genotypes", "Heterozygous among called"))]
  sample_long[, percentage_plot := fifelse(as.character(metric) == "Heterozygous among called",
                                           percentage * scale_factor, percentage)]
  sample_long[, hover := sprintf("Accession: %s<br>%s: %.2f%%", sample, metric, percentage)]
  # PDF: ggplot2 secondary axis; heterozygosity is plotted scaled and the
  # right axis applies the inverse transformation back to original values.
  geno_section$plot <- ggplot(sample_long, aes(metric, percentage_plot, fill = metric)) +
    geom_violin(alpha = .8, trim = TRUE) +
    geom_point(aes(text = hover), position = jitter, alpha = .35, size = 1.1) +
    stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.5) +
    scale_fill_manual(values = c("Missing genotypes" = col_missing,
                                 "Heterozygous among called" = col_het)) +
    ggplot2::scale_y_continuous(limits = c(0, NA),
                                sec.axis = sec_axis(~ . / scale_factor,
                                                    name = "Heterozygous among called (%)")) +
    labs(title = "Genotype missingness and heterozygosity (full filtered SNPs)",
         x = NULL, y = "Missing genotypes (%)") +
    theme_qc + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 15, hjust = 1),
                     axis.title.y.left = element_text(color = col_missing),
                     axis.title.y.right = element_text(color = col_het),
                     axis.text.y.left = element_text(color = col_missing),
                     axis.text.y.right = element_text(color = col_het))
  # HTML: native Plotly figure with an explicit secondary y-axis.
  geno_section$html_plot <- genotype_plotly(sample_long, scale_factor, col_missing, col_het)
} else {
  geno_section$plot <- placeholder_plot(
    "Genotype missingness and heterozygosity (full filtered SNPs)",
    "Genotype QC data not available:\nQC_variant_samples.csv (per-sample genotype counts from VARIANT_QC) is missing or empty for this run.")
}

sections$snp_counts <- snp_section
sections$genotype_missingness <- geno_section

################################################################################
# 3c. PDF report: one page per section, in section order
################################################################################

pdf("QC_summary.pdf", width = 11, height = 7.5, onefile = TRUE)
for (nm in names(sections)) print(sections[[nm]]$plot)
dev.off()

################################################################################
# 4. Interactive self-contained HTML (hover or click a dot)
################################################################################

# Named plot list; the generated Rmd below references each plot by name.
# A section may provide html_plot (a native Plotly widget) for the HTML,
# while s$plot (ggplot) remains the PDF version.
plots <- setNames(lapply(sections, function(s) if (is.null(s$html_plot)) s$plot else s$html_plot),
                  names(sections))
saveRDS(plots, ".qc_plots.rds")

rmd_head <- r"---(---
title: "Illumina QC summary"
output:
  html_document:
    self_contained: true
    toc: true
    toc_float: true
---

```{r setup, include=FALSE}
library(plotly)
library(htmlwidgets)
plots <- readRDS(".qc_plots.rds")
interactive_plot <- function(g) {
  w <- if (inherits(g, "ggplot")) plotly::ggplotly(g, tooltip = "text", height = 600) else g
  htmlwidgets::onRender(w, '
    function(el, x) {
      el.on("plotly_click", function(e) {
        if (!e.points || !e.points.length) return;
        var p = e.points[0];
        var txt = p.text || (p.data.text && p.data.text[p.pointNumber]) || "";
        var parent = el.parentNode;
        var box = parent.querySelector(".qc-click-detail");
        if (!box) {
          box = document.createElement("div");
          box.className = "qc-click-detail";
          box.style.cssText = "padding:8px 12px;border:1px solid #ddd;margin:8px 0;white-space:pre-line;";
          parent.appendChild(box);
        }
        box.textContent = String(txt).replace(/<br\\s*\\/?\\s*>/gi, "\\n");
      });
    }
  ')
}
```

Hover over a dot to see the accession and statistic. Click a dot to retain its details underneath the plot.
)---"

# One heading + one named-plot chunk per section, generated from the same
# ordered `sections` list used for the PDF, so HTML and PDF always agree and
# every heading immediately precedes its own plot.
section_md <- vapply(names(sections), function(nm) {
  sprintf("\n## %s\n\n```{r, echo=FALSE, warning=FALSE, message=FALSE}\ninteractive_plot(plots$%s)\n```\n",
          sections[[nm]]$heading, nm)
}, character(1))

writeLines(c(rmd_head, section_md), ".qc_summary.Rmd")
rmarkdown::render(".qc_summary.Rmd", output_file = "QC_summary.html",
                  output_dir = getwd(), knit_root_dir = getwd(), quiet = TRUE)
unlink(c(".qc_plots.rds", ".qc_summary.Rmd"))
