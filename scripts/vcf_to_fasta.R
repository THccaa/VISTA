
#!/usr/bin/env Rscript

################################################################################
# VISTA: VCF to FASTA alignment for IQ-TREE
# Uses ALL biallelic SNPs, without subsampling.
# Diploid genotypes: homozygotes = A/C/G/T, heterozygotes = IUPAC,
# missing genotypes = N.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript vcf_to_fasta.R input.vcf.gz output.fasta")

vcf <- args[1]
out <- args[2]

main <- function() {

  input <- if (grepl("\\.gz$", vcf)) gzfile(vcf, "rt") else file(vcf, "rt")
  on.exit(close(input), add = TRUE)

  # Read sample names
  repeat {
    line <- readLines(input, n = 1L)
    if (!length(line)) stop("VCF header not found")
    if (startsWith(line, "#CHROM")) break
  }

  ids <- strsplit(line, "\t", fixed = TRUE)[[1]][-(1:9)]
  if (length(ids) < 4L) stop("At least four samples are required")

  # Temporary sequence files: one per accession
  tmpdir <- tempfile("vista_tree_")
  dir.create(tmpdir)
  on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

  tmpfiles <- file.path(tmpdir, sprintf("%05d.seq", seq_along(ids)))
  if (!all(file.create(tmpfiles))) stop("Cannot create temporary files")

  iupac <- c(AG = "R", CT = "Y", CG = "S",
             AT = "W", GT = "K", AC = "M")

  total <- 0L
  retained <- 0L

  ################################################################################
  # Convert all variants in chunks
  ################################################################################

  repeat {

    lines <- readLines(input, n = 4000L)
    if (!length(lines)) break

    mat <- matrix("N", nrow = length(ids), ncol = length(lines))
    kept <- 0L

    for (line in lines) {

      if (startsWith(line, "#")) next
      total <- total + 1L

      f <- strsplit(line, "\t", fixed = TRUE)[[1]]
      if (length(f) != 9L + length(ids))
        stop("VCF genotype count mismatch at record ", total)

      ref <- toupper(f[4])
      alt <- toupper(f[5])

      # Only biallelic A/C/G/T SNPs
      if (!(ref %in% c("A", "C", "G", "T")) ||
          !(alt %in% c("A", "C", "G", "T")) ||
          ref == alt) next

      gtidx <- match("GT", strsplit(f[9], ":", fixed = TRUE)[[1]])
      if (is.na(gtidx)) stop("VCF FORMAT lacks GT")

      gt <- vapply(
        strsplit(f[10:(9 + length(ids))], ":", fixed = TRUE),
        function(x) if (length(x) >= gtidx) x[gtidx] else ".",
        character(1)
      )

      calls <- rep("N", length(ids))

      calls[gt %in% c("0/0", "0|0")] <- ref
      calls[gt %in% c("1/1", "1|1")] <- alt

      het <- gt %in% c("0/1", "1/0", "0|1", "1|0")
      pair <- paste(sort(c(ref, alt)), collapse = "")
      calls[het] <- unname(iupac[[pair]])

      # Exclude invariant columns (required for GTR+ASC)
      if (length(unique(calls[calls != "N"])) < 2L) next

      kept <- kept + 1L
      mat[, kept] <- calls
    }

    if (kept > 0L) {
      for (i in seq_along(ids)) {
        cat(paste0(mat[i, seq_len(kept)], collapse = ""),
            file = tmpfiles[i], append = TRUE)
      }
      retained <- retained + kept
    }
  }

  if (retained < 10L)
    stop("Fewer than 10 variable SNPs available for phylogeny")

  ################################################################################
  # Assemble FASTA without loading the full alignment into memory
  ################################################################################

  output <- file(out, "wt")
  on.exit(close(output), add = TRUE)

  for (i in seq_along(ids)) {

    writeLines(paste0(">", ids[i]), output)

    con <- file(tmpfiles[i], "rb")

    repeat {
      block <- readBin(con, what = "raw", n = 65536L)
      if (!length(block)) break
      writeLines(rawToChar(block), output)
    }

    close(con)
  }

  message("Samples: ", length(ids))
  message("VCF records examined: ", total)
  message("SNP sites retained: ", retained)
  message("Alignment: ", out)
}

main()
