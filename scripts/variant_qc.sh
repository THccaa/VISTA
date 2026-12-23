#!/usr/bin/env bash
set -euo pipefail
# CSV fields must always use '.' as decimal separator, whatever the locale.
export LC_ALL=C
full="$1"
pruned="$2"

printf 'chromosome,full_snps,ld_pruned_snps,retained_pct\n' > QC_variant_chr.csv
for entry in "full:$full" "pruned:$pruned"; do
    label="${entry%%:*}"; vcf="${entry#*:}"
    bcftools query -f '%CHROM\n' "$vcf" | sort | uniq -c | \
        awk -v type="$label" '{print $2 "\t" type "\t" $1}'
done > all_chrom.tsv
# The retained_pct conditional must stay parenthesised: an unparenthesised
# 'cond ? a : b' containing '>' in a printf argument list is parsed as a
# redirection by mawk (and rejected by gawk), which silently yielded a
# header-only QC_variant_chr.csv.
awk -F '\t' 'BEGIN{OFS=","}
    { if ($2=="full") f[$1]=$3; else p[$1]=$3; chr[$1]=1 }
    END {for (k in chr) printf "%s,%d,%d,%.6f\n",k,f[k]+0,p[k]+0,(f[k]>0 ? 100*p[k]/f[k] : 0)}
' all_chrom.tsv | sort -t, -k1,1V >> QC_variant_chr.csv

# QC_variant_chr.csv is a required output: fail when the full VCF held no
# variants or the table ended up without chromosome rows.
if ! awk '$2=="full"{n++} END{exit n>0 ? 0 : 1}' all_chrom.tsv; then
    echo "ERROR: no variants found in full VCF '$full'" >&2
    exit 1
fi
if ! awk -F, 'NR==1{ok = ($0=="chromosome,full_snps,ld_pruned_snps,retained_pct"); next} {n++} END{exit (ok && n>0) ? 0 : 1}' QC_variant_chr.csv; then
    echo "ERROR: QC_variant_chr.csv has no chromosome rows" >&2
    exit 1
fi

bcftools query -l "$full" > samples_order.txt
# Single-pass genotype counters. Valid for diploid biallelic SNPs.
bcftools query -f '[%GT\t]\n' "$full" | awk -F '\t' -v OFS=',' -v samplefile=samples_order.txt '
    BEGIN { while ((getline id < samplefile)>0) names[++n]=id }
    {
      for(i=1;i<=n;i++) {
        g=$i
        if (g ~ /\./ || g == "") miss[i]++
        else { called[i]++; if (g=="0/1" || g=="1/0" || g=="0|1" || g=="1|0") het[i]++ }
      }
    }
    END {
      print "sample,called_snps,missing_snps,heterozygous_snps,missing_pct,heterozygous_pct_called"
      for(i=1;i<=n;i++) {
        tot=called[i]+miss[i]
        printf "%s,%d,%d,%d,%.6f,%.6f\n",names[i],called[i],miss[i],het[i],tot?100*miss[i]/tot:0,called[i]?100*het[i]/called[i]:0
      }
    }
' > QC_variant_samples.csv
