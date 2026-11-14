#!/usr/bin/env Rscript
# Reservoir-sample SNP records, then export an IUPAC-coded alignment for IQ-TREE.
# Only intended for diploid, biallelic SNP VCFs.
a <- commandArgs(TRUE)
vcf <- a[1]; out <- a[2]; max_sites <- as.integer(a[3]); seed <- as.integer(a[4])
if (max_sites < 1L) stop("--tree_max_sites must be > 0")
set.seed(seed)
con <- if (grepl("\\.gz$",vcf)) gzfile(vcf,"rt") else file(vcf,"rt")
on.exit(close(con))
ids <- NULL
sites <- character(max_sites); seen <- 0L
repeat {
  buf <- readLines(con, n=1000L)
  if (!length(buf)) break
  for (line in buf) {
    if (startsWith(line,"##")) next
    if (startsWith(line,"#CHROM")) {
      ids <- strsplit(line,"\t",fixed=TRUE)[[1]][-seq_len(9L)]
      next
    }
    if (startsWith(line,"#")) next
    seen <- seen + 1L
    if (seen <= max_sites) sites[seen] <- line
    else {
      j <- sample.int(seen,1L)
      if (j <= max_sites) sites[j] <- line
    }
  }
}
if (is.null(ids) || length(ids) < 4L) stop("Need at least four individuals for tree inference")
if (!seen) stop("No SNPs in VCF")
sites <- sites[seq_len(min(seen,max_sites))]
mat <- matrix("N",nrow=length(ids),ncol=length(sites))
iupac <- c(AG="R",CT="Y",CG="S",AT="W",GT="K",AC="M")
for (j in seq_along(sites)) {
  f <- strsplit(sites[j],"\t",fixed=TRUE)[[1]]
  if (length(f) < 9L + length(ids)) stop("VCF genotype count mismatch")
  ref <- toupper(f[4]); alt <- toupper(f[5])
  if (nchar(ref)!=1L || nchar(alt)!=1L || !(ref %in% c("A","C","G","T")) ||
      !(alt %in% c("A","C","G","T"))) next
  gtidx <- match("GT", strsplit(f[9],":",fixed=TRUE)[[1]])
  if (is.na(gtidx)) stop("VCF FORMAT does not include GT")
  g <- vapply(strsplit(f[10:(9+length(ids))],":",fixed=TRUE),
              function(x) if(length(x)>=gtidx) x[gtidx] else ".", character(1))
  mat[,j] <- vapply(g,function(x) {
    if (grepl("\\.",x)) return("N")
    if (x %in% c("0/0","0|0")) return(ref)
    if (x %in% c("1/1","1|1")) return(alt)
    if (x %in% c("0/1","1/0","0|1","1|0"))
      return(unname(iupac[paste(sort(c(ref,alt)),collapse="")]))
    "N"
  },character(1))
}
# Exclude sites that are invariant among observed genotypes, as +ASC requires.
keep <- apply(mat,2, function(x) length(unique(x[x!="N"]))>1L)
mat <- mat[,keep,drop=FALSE]
if (ncol(mat) < 10L) stop("Too few informative SNPs for phylogeny")
conout <- file(out,"wt")
for (i in seq_along(ids)) writeLines(c(paste0(">",ids[i]),paste(mat[i,],collapse="")),conout)
close(conout)
cat("Wrote",nrow(mat),"accessions and",ncol(mat),"SNPs to",out,"\n")
