# Shared rendering for PCA_REPORT and PCOA_REPORT. Source report_helpers.R first.
# Calculation outputs are read-only; all annotations and display-only zero axes
# are written to separately declared reporting outputs.
vista_ordination_report <- function(scores, eigenvalues, samples, metadata_file,
                                    assignment_file, prefix, axis_columns,
                                    axis_labels, subtitle = "") {
  vista_validate_sample_ids(samples, paste0(prefix, " sample order"))
  vista_validate_sample_ids(scores$sample, paste0(prefix, " coordinates"))
  if (!setequal(scores$sample, samples))
    stop(prefix, " coordinate sample IDs disagree with its calculation sample order")
  scores <- data.table::copy(scores[match(samples, sample)])
  metadata <- vista_read_metadata(metadata_file, samples)
  assignments <- vista_read_assignments(assignment_file, samples)
  annotation_columns <- c("K", "dominant_cluster", "assigned_cluster", "max_ancestry", "assignment_threshold")
  for (column in setdiff(names(metadata), "sample")) {
    target <- column
    if (column != "population" && column %in% c(names(scores), annotation_columns))
      target <- paste0("metadata_", column)
    while (target %in% names(scores)) target <- paste0("metadata_", target)
    data.table::set(scores, j = target, value = metadata[[column]])
  }
  if (is.null(assignments)) {
    scores[, `:=`(K = NA_integer_, dominant_cluster = NA_integer_, assigned_cluster = NA_character_,
                   max_ancestry = NA_real_, assignment_threshold = NA_real_)]
  } else {
    for (column in annotation_columns) data.table::set(scores, j = column, value = assignments[[column]])
  }
  data.table::fwrite(scores, paste0(prefix, "_coordinates.csv"), na = "NA")
  data.table::fwrite(eigenvalues, paste0(prefix, "_eigenvalues.csv"), na = "NA")

  escape <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
  tooltip <- paste0("Sample: ", escape(scores$sample), "<br>Population: ", escape(scores$population))
  if (!is.null(assignments))
    tooltip <- paste0(tooltip, "<br>sNMF K: ", scores$K,
                      "<br>Assignment: ", escape(scores$assigned_cluster),
                      "<br>Dominant cluster: ", scores$dominant_cluster,
                      "<br>Maximum ancestry: ", sprintf("%.4f", scores$max_ancestry),
                      "<br>Categorical threshold: 0.60")
  x_varies <- diff(range(scores[[axis_columns[1L]]])) > 0
  y_varies <- diff(range(scores[[axis_columns[2L]]])) > 0
  two_dimensional <- x_varies && y_varies
  modes <- c("raw", "population", if (!is.null(assignments)) "snmf")
  for (mode in modes) {
    d <- data.table::copy(scores)
    data.table::set(d, j = "tooltip_text", value = tooltip)
    colour_name <- if (mode == "population") "Population" else "sNMF assignment"
    if (mode == "raw") {
      palette <- c(Samples = "#687C72")
      data.table::set(d, j = "colour_group", value = factor(rep("Samples", nrow(d)), levels = "Samples"))
    } else if (mode == "population") {
      palette <- vista_population_colours(d$population)
      data.table::set(d, j = "colour_group", value = factor(d$population, levels = names(palette)))
    } else {
      palette <- vista_cluster_colours(assignments$K[1L])
      data.table::set(d, j = "colour_group", value = factor(d$assigned_cluster, levels = names(palette)))
    }
    if (anyNA(d$colour_group)) stop("Missing colour category in ", prefix, " ", mode)
    groups <- levels(d$colour_group)[levels(d$colour_group) %in% as.character(d$colour_group)]
    title <- paste0(if (prefix == "PCoA") "GENPOFAD PCoA" else "PCA", ": ",
                    switch(mode, raw = "raw", population = "population", snmf = "sNMF categorical assignment (60% threshold)"))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[axis_columns[1L]]], y = .data[[axis_columns[2L]]]))
    if (mode == "raw") {
      p <- p + ggplot2::geom_point(colour = palette[[1L]], size = 2, alpha = 0.85)
    } else {
      p <- p + ggplot2::geom_point(ggplot2::aes(colour = colour_group), size = 2, alpha = 0.85) +
        ggplot2::scale_colour_manual(values = palette, name = colour_name) +
        ggplot2::guides(colour = ggplot2::guide_legend(ncol = min(4L, length(groups)), byrow = TRUE))
    }
    # Equal coordinate units preserve two-dimensional ordination geometry.
    # A one-dimensional cohort needs an ordinary panel, not a collapsed strip.
    p <- p + (if (two_dimensional) ggplot2::coord_equal() else ggplot2::coord_cartesian()) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank()) +
      ggplot2::labs(title = title, subtitle = subtitle, x = axis_labels[1L], y = axis_labels[2L])
    if (!x_varies) p <- p + ggplot2::scale_x_continuous(breaks = 0)
    if (!y_varies) p <- p + ggplot2::scale_y_continuous(breaks = 0)
    filename <- paste0(prefix, "_", mode)
    ggplot2::ggsave(paste0(filename, ".pdf"), p, width = 9,
                    height = 7 + if (mode == "raw") 0 else 0.2 * ceiling(length(groups) / 4L))

    # Explicit traces avoid ggplotly's dependence on unused factor-level order
    # and keep the palette/hover identities identical to the static figure.
    widget <- plotly::plot_ly()
    for (group in groups) {
      selected <- which(as.character(d$colour_group) == group)
      z <- d[selected]
      widget <- plotly::add_trace(widget, x = z[[axis_columns[1L]]], y = z[[axis_columns[2L]]],
                                  type = "scatter", mode = "markers", name = group,
                                  text = z$tooltip_text, hoverinfo = "text", showlegend = mode != "raw",
                                  marker = list(color = unname(palette[group]), size = 8, opacity = 0.85,
                                                line = list(width = 0)))
    }
    x_options <- list(title = axis_labels[1L]); y_options <- list(title = axis_labels[2L])
    if (two_dimensional) y_options <- c(y_options, list(scaleanchor = "x", scaleratio = 1))
    if (!x_varies) x_options <- c(x_options, list(tickvals = 0))
    if (!y_varies) y_options <- c(y_options, list(tickvals = 0))
    widget <- plotly::layout(widget, title = list(text = escape(title)),
                             xaxis = x_options, yaxis = y_options,
                             legend = list(orientation = "h", x = 0, y = 1.12), margin = list(t = 95))
    htmlwidgets::saveWidget(widget, paste0(filename, ".html"), selfcontained = TRUE)
  }
  for (suffix in c("pdf", "html")) {
    destination <- if (suffix == "pdf") paste0(prefix, "_plot.pdf") else paste0(prefix, "_interactive.html")
    if (!file.copy(paste0(prefix, "_population.", suffix), destination, overwrite = TRUE))
      stop("Cannot write compatibility report: ", destination)
  }
  invisible(scores)
}
