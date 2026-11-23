# Shared reporting conventions. This file is a tracked Nextflow input to
# reporting tasks only; changing a palette must not repeat genotype analyses.
vista_assignment_threshold <- 0.60

vista_validate_sample_ids <- function(ids, what = "Sample IDs") {
  if (!is.character(ids) || !length(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || any(trimws(ids) != ids) || anyDuplicated(ids))
    stop(what, " must be unique, nonempty character IDs without surrounding whitespace")
  invisible(ids)
}

vista_match_samples <- function(actual, expected, what) {
  vista_validate_sample_ids(actual, what)
  vista_validate_sample_ids(expected, "Expected sample IDs")
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)
  if (length(missing) || length(extra))
    stop(what, " mismatch; missing: ", paste(missing, collapse = ", "),
         "; unexpected: ", paste(extra, collapse = ", "))
  match(expected, actual)
}

vista_take_rows <- function(table, index) {
  # Row indices are ordinary R values, not data.table expressions: annotation
  # columns named metadata/index/samples must not change identity matching.
  data.table::as.data.table(lapply(table, function(column) column[index]))
}

vista_read_metadata <- function(path, samples = NULL) {
  if (!file.exists(path)) stop("Missing metadata: ", path)
  header <- names(data.table::fread(path, nrows = 0L))
  if (anyDuplicated(header)) stop("Metadata column names must be unique")
  if (!"sample" %in% header) stop("metadata must contain a 'sample' column")
  metadata <- data.table::fread(path, na.strings = c("", "NA"),
    colClasses = list(character = intersect(c("sample", "population"), header)))
  vista_validate_sample_ids(metadata$sample, "Metadata sample IDs")
  if (!"population" %in% names(metadata)) metadata[, population := "default"]
  metadata[, population := trimws(as.character(population))]
  metadata[is.na(population) | population == "", population := "default"]
  if (!is.null(samples)) {
    index <- vista_match_samples(metadata$sample, samples, "Metadata sample IDs")
    metadata <- vista_take_rows(metadata, index)
  }
  metadata
}

vista_read_assignments <- function(path, samples) {
  vista_validate_sample_ids(samples, "Expected assignment sample IDs")
  if (length(path) != 1L || is.na(path)) stop("Supply an assignment path or NONE")
  if (path %in% c("NONE", "-", "")) return(NULL)
  if (!file.exists(path)) stop("Missing sNMF assignment table: ", path)
  x <- data.table::fread(path, na.strings = c("", "NA"),
    colClasses = c(sample = "character", assigned_cluster = "character"))
  if (anyDuplicated(names(x))) stop("sNMF assignment column names must be unique")
  required <- c("sample", "K", "dominant_cluster", "assigned_cluster", "max_ancestry", "assignment_threshold")
  if (!all(required %in% names(x)))
    stop("sNMF assignments must contain: ", paste(required, collapse = ", "))
  index <- vista_match_samples(x$sample, samples, "sNMF assignment sample IDs")
  numeric_columns <- c("K", "dominant_cluster", "max_ancestry", "assignment_threshold")
  if (any(!vapply(x[, ..numeric_columns], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(x[, ..numeric_columns]))))
    stop("sNMF assignment K, dominant cluster, ancestry and threshold must be finite numeric values")
  if (data.table::uniqueN(x$K) != 1L || any(x$K < 1 | x$K != floor(x$K) | x$K > .Machine$integer.max) ||
      any(x$dominant_cluster < 1 | x$dominant_cluster > x$K | x$dominant_cluster != floor(x$dominant_cluster)) ||
      any(x$max_ancestry < 0 | x$max_ancestry > 1) ||
      any(abs(x$assignment_threshold - vista_assignment_threshold) > 1e-12) || anyNA(x$assigned_cluster))
    stop("Invalid sNMF assignment values; categorical assignments require a 60% ancestry threshold")
  expected <- ifelse(x$max_ancestry >= vista_assignment_threshold,
                     as.character(x$dominant_cluster), "Admixed")
  if (!identical(x$assigned_cluster, expected))
    stop("sNMF assigned_cluster disagrees with dominant_cluster and the 60% ancestry threshold")
  vista_take_rows(x, index)
}

vista_cluster_colours <- function(k) {
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k < 1 || k != floor(k) ||
      k > .Machine$integer.max)
    stop("Palette K must be a positive integer")
  # At fifteen simultaneous colours this is a practical colour-vision
  # compromise; cluster numbers do not align independent fits biologically.
  base <- c("#B66A6C", "#6E8F82", "#C49A5A", "#7D83A6", "#B681A2",
            "#8C9D62", "#CF9273", "#759BA5", "#A67859", "#A5A0BF",
            "#B6AB6E", "#7F6D8F", "#D0ADB5", "#687C72", "#AAA49C")
  if (k > length(base)) {
    index <- seq_len(k - length(base))
    base <- c(base, grDevices::hcl(h = (23 + (index - 1) * 137.507764) %% 360,
                                  c = 38, l = 62 + ((index - 1) %% 3) * 5, fixup = TRUE))
  }
  c(stats::setNames(base[seq_len(k)], as.character(seq_len(k))), Admixed = "#777777")
}

vista_population_colours <- function(populations) {
  populations <- sort(unique(as.character(populations)), method = "radix")
  if (!length(populations) || anyNA(populations) || any(!nzchar(populations)))
    stop("Population palette requires nonempty population labels")
  stats::setNames(unname(vista_cluster_colours(length(populations))[seq_along(populations)]), populations)
}
