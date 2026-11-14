#!/usr/bin/env bash
set -euo pipefail
vcf="$1"; groups="$2"
printf 'sample,population,observed_homozygous,expected_homozygous,n_sites,FIS\n' > FIS_individuals.csv
mkdir -p groups
cut -f2 "$groups" | tail -n +2 | sort -u | while read -r group; do
    [[ "$group" != default ]] || { echo 'FIS needs population information in metadata.csv' >&2; exit 1; }
    awk -F '\t' -v g="$group" 'NR>1 && $2==g {print $1}' "$groups" > "groups/${group}.txt"
    [[ $(wc -l < "groups/${group}.txt") -ge 2 ]] || continue
    vcftools --gzvcf "$vcf" --keep "groups/${group}.txt" --het --out "groups/$group" >/dev/null
    awk -v g="$group" 'NR>1 {printf "%s,%s,%s,%s,%s,%s\n",$1,g,$2,$3,$4,$5}' "groups/$group.het" >> FIS_individuals.csv
done
awk -F, 'NR>1 {n[$2]++; s[$2]+=$6} END {print "population,n,mean_FIS";for(p in n) printf "%s,%d,%.6f\n",p,n[p],s[p]/n[p]}' FIS_individuals.csv > FIS_populations.csv
