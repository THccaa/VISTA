#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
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
  chromosomes <- unique(chr$chromosome)
  chr_index <- suppressWarnings(as.integer(sub("^chr([0-9]+).*", "\\1", chromosomes)))
  chromosomes <- chromosomes[order(chr_index, chromosomes, na.last = TRUE)]
  chr[, chromosome := factor(chromosome, levels = chromosomes)]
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
  labs(title = "Read counts", subtitle = paste(nrow(d), "accessions"), x = NULL,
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
         subtitle = "All chromosomes treated equally; contigs excluded",
         x = "Chromosome", y = "Chromosome-mapped reads (%)") +
    theme_qc + theme(axis.text.x = element_text(angle = 60, hjust = 1))
} else {
  p5 <- ggplot() + annotate("text", x = 0, y = 0, label = "No chromosome data") +
    theme_void() + labs(title = "Chromosome-specific mapping")
}

################################################################################
# 3b. Variant/LD-pruning QC (source: VARIANT_QC)
################################################################################

plots <- list(p1, p2, p3, p4, p5)
if (file.exists("QC_variant_chr.csv") && file.exists("QC_variant_samples.csv")) {
  var_chr <- fread("QC_variant_chr.csv")
  var_samples <- fread("QC_variant_samples.csv")
  if (nrow(var_chr)) {
    var_long <- melt(var_chr, id.vars="chromosome",
                     measure.vars=c("full_snps", "ld_pruned_snps"),
                     variable.name="dataset",value.name="snps")
    var_long[, dataset := factor(dataset,levels=c("full_snps","ld_pruned_snps"),
                                 labels=c("Full filtered","LD pruned"))]
    var_long[, hover := sprintf("Chromosome: %s<br>%s: %s SNPs",chromosome,dataset,
                                 format(snps,big.mark=",",scientific=FALSE,trim=TRUE))]
    p6 <- ggplot(var_long,aes(chromosome,snps,fill=dataset)) +
      geom_col(position="dodge") +
      scale_fill_manual(values=c("Full filtered"="#8FB3CC","LD pruned"="#315B7D")) +
      labs(title="SNP counts before and after LD pruning",x="Chromosome",y="Number of SNPs",fill=NULL) +
      theme_qc + theme(axis.text.x=element_text(angle=65,hjust=1))
    plots[[length(plots)+1L]] <- p6
  }
  if (nrow(var_samples)) {
    sample_long <- melt(var_samples[,.(sample,missing_pct,heterozygous_pct_called)],
                        id.vars="sample",variable.name="metric",value.name="percentage")
    sample_long[, metric := factor(metric,levels=c("missing_pct","heterozygous_pct_called"),
                                   labels=c("Missing genotypes","Heterozygous among called"))]
    sample_long[, hover := sprintf("Accession: %s<br>%s: %.2f%%",sample,metric,percentage)]
    p7 <- ggplot(sample_long,aes(metric,percentage)) +
      geom_violin(fill="#5681A3",alpha=.8,trim=TRUE) +
      geom_point(aes(text=hover),position=jitter,alpha=.35,size=1.1) +
      stat_summary(fun=median,geom="point",shape=21,fill="white",size=2.5) +
      labs(title="Genotype missingness and heterozygosity (full filtered SNPs)",
           x=NULL,y="Percentage of SNP genotypes") + theme_qc +
      theme(axis.text.x=element_text(angle=15,hjust=1))
    plots[[length(plots)+1L]] <- p7
  }
}

pdf("QC_summary.pdf", width = 11, height = 7.5, onefile = TRUE)
for (p in plots) print(p)
dev.off()

################################################################################
# 4. Interactive self-contained HTML (hover or click a dot)
################################################################################

saveRDS(plots, ".qc_plots.rds")
rmd <- r"---(---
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
  w <- plotly::ggplotly(g, tooltip = "text", height = 600)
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

## Read counts

```{r, echo=FALSE, warning=FALSE, message=FALSE}
interactive_plot(plots[[1]])
```

## Read retention and mapping

```{r, echo=FALSE, warning=FALSE, message=FALSE}
interactive_plot(plots[[2]])
```

## fastp filtering results

```{r, echo=FALSE, warning=FALSE, message=FALSE}
interactive_plot(plots[[3]])
```

## Sequence quality

```{r, echo=FALSE, warning=FALSE, message=FALSE}
interactive_plot(plots[[4]])
```

## Mapping by chromosome

```{r, echo=FALSE, warning=FALSE, message=FALSE}
interactive_plot(plots[[5]])
```

## SNP counts by chromosome (full and LD-pruned)

```{r, echo=FALSE, warning=FALSE, message=FALSE}
if (length(plots) >= 6) interactive_plot(plots[[6]])
```

## Genotype missingness and heterozygosity

```{r, echo=FALSE, warning=FALSE, message=FALSE}
if (length(plots) >= 7) interactive_plot(plots[[7]])
```
)---"
writeLines(rmd, ".qc_summary.Rmd")
rmarkdown::render(".qc_summary.Rmd", output_file = "QC_summary.html",
                  output_dir = getwd(), knit_root_dir = getwd(), quiet = TRUE)
unlink(c(".qc_plots.rds", ".qc_summary.Rmd"))
