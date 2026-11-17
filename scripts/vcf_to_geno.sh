#!/usr/bin/env bash
# Stream diploid, biallelic SNPs into LEA format: one SNP per line.
set -euo pipefail
export LC_ALL=C

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 input.vcf.gz output.geno sample_order.tsv" >&2
    exit 1
fi
input=$1
output=$2
sample_order=$3

command -v bcftools >/dev/null || { echo 'ERROR: bcftools is required' >&2; exit 1; }
if [[ "$output" == "$sample_order" || "$output" -ef "$sample_order" ||
      "$input" == "$output" || "$input" -ef "$output" ||
      "$input" == "$sample_order" || "$input" -ef "$sample_order" ]]; then
    echo 'ERROR: input, GENO output and sample-order output must be distinct files' >&2
    exit 1
fi

# Write beside the destinations so failed queries never leave partial outputs.
geno_tmp=''
samples_tmp=''
count_tmp=''
query_log=''
trap 'rm -f -- "$geno_tmp" "$samples_tmp" "$count_tmp" "$query_log"' EXIT
geno_tmp=$(mktemp -- "${output}.tmp.XXXXXX")
samples_tmp=$(mktemp -- "${sample_order}.tmp.XXXXXX")
count_tmp=$(mktemp -- "${output}.count.XXXXXX")
query_log=$(mktemp -- "${output}.query.XXXXXX")

# Some bcftools versions return zero after a VCF parsing error. Check their
# diagnostics as well as the exit status so truncated input cannot pass.
check_query_log() {
    cat "$query_log" >&2
    if grep -Eq '^\[E::|^Error:' "$query_log"; then
        echo 'ERROR: bcftools reported an input error' >&2
        return 1
    fi
}
if ! bcftools query -l "$input" > "$samples_tmp" 2> "$query_log"; then
    cat "$query_log" >&2
    exit 1
fi
check_query_log
n_samples=$(wc -l < "$samples_tmp")
if (( n_samples == 0 )); then
    echo 'ERROR: VCF has no samples' >&2
    exit 1
fi

# No sample filters: query emits GTs in exactly the header order above.
# Including REF/ALT rejects multiallelic sites even when only 0/1 are called.
if ! bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$input" 2> "$query_log" |
    awk -F '\t' -v n="$n_samples" -v count_file="$count_tmp" '
    function fail(message) {
        print "ERROR: " $1 ":" $2 ": " message > "/dev/stderr"
        failed = 1
        exit 1
    }
    BEGIN {
        encoding["0/0"] = encoding["0|0"] = "2"
        encoding["0/1"] = encoding["1/0"] = "1"
        encoding["0|1"] = encoding["1|0"] = "1"
        encoding["1/1"] = encoding["1|1"] = "0"
    }
    {
        if (NF != n + 4)
            fail("expected " n " genotypes, found " (NF - 4))
        if ($3 !~ /^[ACGTNacgtn]$/ || $4 !~ /^[ACGTNacgtn]$/ || toupper($3) == toupper($4))
            fail("expected a biallelic SNP, found REF=" $3 " ALT=" $4)

        row = ""
        for (i = 5; i <= NF; i++) {
            gt = $i
            # A lone dot is unspecified missing GT. Otherwise require two
            # alleles, each 0, 1 or missing; partial missing calls become 9.
            if (gt != "." && gt !~ /^[01.][\/|][01.]$/)
                fail("unsupported genotype " gt " for sample " (i - 4) "; expected diploid 0/1 alleles or missing")
            code = index(gt, ".") ? "9" : encoding[gt]
            row = row code
        }
        if (length(row) != n)
            fail("GENO row length differs from sample count " n)
        print row
    }
    END {
        if (!failed) {
            if (NR == 0) {
                print "ERROR: VCF has no SNPs" > "/dev/stderr"
                exit 1
            }
            print NR > count_file
            if (close(count_file) != 0) exit 1
        }
    }
    ' > "$geno_tmp"; then
    cat "$query_log" >&2
    exit 1
fi
check_query_log

# Only publish and report success after both query and AWK have succeeded.
read -r n_snps < "$count_tmp"
mv -f -- "$geno_tmp" "$output"
mv -f -- "$samples_tmp" "$sample_order"
printf 'Converted %s SNPs for %s samples\n' "$n_snps" "$n_samples" >&2
