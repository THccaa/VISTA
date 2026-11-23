#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Generic paired-end Illumina workflow:
 * FastQC + fastp -> BWA-MEM2 / STAR -> sorted BAM + read/mapping QC.
 * RNA additionally produces STAR gene counts and merged matrices.
 * Optional: joint bcftools calling -> filtering -> LD pruning -> population genomics.
 *
 * Assumptions: one paired FASTQ set per distinct sample, one reference per run.
 * Reference FASTA and its .fai (and mapper index) exist on the shared filesystem.
 */

process FASTQC_RAW {
    tag "$sample"
    publishDir "${params.outdir}/QC/fastqc_raw", mode: 'copy', overwrite: true

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}.R*_fastqc.zip"), path("${sample}.R*_fastqc.html"), emit: reports

    script:
    """
    ln -s '${r1}' '${sample}.R1.fastq.gz'
    ln -s '${r2}' '${sample}.R2.fastq.gz'
    ${params.fastqc_bin} --threads ${task.cpus} '${sample}.R1.fastq.gz' '${sample}.R2.fastq.gz'
    """
}

process FASTP {
    tag "$sample"
    publishDir "${params.outdir}/reads_filtered", mode: 'copy', overwrite: true, pattern: '*.trimmed.fastq.gz'
    publishDir "${params.outdir}/QC/fastp", mode: 'copy', overwrite: true, pattern: '*.fastp.*'

    input:
    tuple val(sample), path(r1, name: 'R1.fastq.gz'), path(r2, name: 'R2.fastq.gz')

    output:
    tuple val(sample), path("${sample}.R1.trimmed.fastq.gz"), path("${sample}.R2.trimmed.fastq.gz"), emit: reads
    tuple val(sample), path("${sample}.fastp.json"), path("${sample}.fastp.html"), emit: qc

    script:
    """
    ${params.fastp_bin} \\
        -i R1.fastq.gz -I R2.fastq.gz \\
        -o ${sample}.R1.trimmed.fastq.gz -O ${sample}.R2.trimmed.fastq.gz \\
        --detect_adapter_for_pe --thread ${task.cpus} \\
        -h ${sample}.fastp.html -j ${sample}.fastp.json
    """
}

process MAP_DNA {
    tag "$sample"
    publishDir "${params.outdir}/reads_mapped", mode: 'copy', overwrite: true

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.csi"), emit: bam

    script:
    """
    ${params.bwa_bin} mem -t ${task.cpus} \\
        -R '@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA' \\
        '${params.reference}' '${r1}' '${r2}' | \\
    ${params.samtools_bin} view -@ 2 -u -q ${params.min_mq} - | \\
    ${params.samtools_bin} sort -@ ${task.cpus} -m 1G -o ${sample}.bam -
    ${params.samtools_bin} index -c ${sample}.bam
    """
}

process MAP_RNA {
    tag "$sample"
    publishDir "${params.outdir}/reads_mapped", mode: 'copy', overwrite: true, pattern: '*.bam*'
    publishDir "${params.outdir}/QC/mapping", mode: 'copy', overwrite: true, pattern: '*.Log.final.out'
    publishDir "${params.outdir}/expression/star_counts", mode: 'copy', overwrite: true, pattern: '*.ReadsPerGene.out.tab'

    input:
    tuple val(sample), path(r1), path(r2)
    path annotation_file  // GTF if provided, otherwise an index annotation marker

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.csi"), emit: bam
    tuple val(sample), path("${sample}.Log.final.out"), emit: starqc
    tuple val(sample), path("${sample}.ReadsPerGene.out.tab"), emit: counts

    script:
    def gtf_option = params.gtf ? "--sjdbGTFfile '${annotation_file}'" : ''
    """
    ${params.star_bin} --genomeDir '${params.star_index}' \\
        --readFilesIn '${r1}' '${r2}' --readFilesCommand zcat \\
        --runThreadN ${task.cpus} --outSAMtype BAM Unsorted \\
        --quantMode GeneCounts ${gtf_option} \\
        --outSAMmapqUnique 60 \\
        --outSAMattrRGline ID:${sample} SM:${sample} PL:ILLUMINA \\
        --outFileNamePrefix ${sample}.
    ${params.samtools_bin} view -@ 2 -u -q ${params.min_mq} ${sample}.Aligned.out.bam | \\
    ${params.samtools_bin} sort -@ ${task.cpus} -m 1G -o ${sample}.bam -
    ${params.samtools_bin} index -c ${sample}.bam
    rm ${sample}.Aligned.out.bam
    """
}

// Combine STAR's per-sample GeneCounts into matrices for each strandedness.
// This runs independently of variant calling.
process STAR_COUNT_MATRIX {
    publishDir "${params.outdir}/expression", mode: 'copy', overwrite: true

    input:
    path count_files
    path merge_script

    output:
    path('gene_counts_*.tsv'), emit: tables

    script:
    """
    ${params.rscript_bin} '${merge_script}' .
    """
}

process MAPPING_QC {
    tag "$sample"
    publishDir "${params.outdir}/QC/mapping", mode: 'copy', overwrite: true

    input:
    tuple val(sample), path(bam), path(csi)

    output:
    tuple val(sample), path("${sample}.map_counts.csv"), path("${sample}.per_chr.csv"), path("${sample}.flagstat.txt"), path("${sample}.idxstats.tsv"), emit: metrics

    script:
    """
    ${params.samtools_bin} flagstat -@ ${task.cpus} '${bam}' > ${sample}.flagstat.txt
    ${params.samtools_bin} idxstats '${bam}' > ${sample}.idxstats.tsv
    # One scan, counting primary mapped reads (not secondary/supplementary).
    # The stored BAM already contains only MAPQ >= ${params.min_mq} alignments.
    ${params.samtools_bin} view -@ ${task.cpus} -F 0x904 '${bam}' | \\
    awk -v s='${sample}' -v bychr='${sample}.per_chr.csv' -v totals='${sample}.map_counts.csv' '
    BEGIN {
        print "sample,chromosome,reads_mapq30" > bychr
        print "sample,primary_mapped_mapq30,chromosome_mapped_mapq30,contig_mapped_mapq30" > totals
    }
    {
        n++
        if (\$3 ~ /^chr/) { count[\$3]++; chr++ }
        else { contig++ }
    }
    END {
        for (c in count) print s "," c "," count[c] >> bychr
        print s "," n+0 "," chr+0 "," contig+0 >> totals
    }'
    """
}

process MAKE_REGIONS {
    publishDir "${params.outdir}/QC/reference", mode: 'copy', overwrite: true, pattern: 'regions.tsv'

    input:
    path fai

    output:
    path('regions/*.regions'), emit: region_files
    path('regions.tsv'), emit: region_table

    script:
    """
    mkdir -p regions
    awk -F '\\t' '
    BEGIN { n=0; seen_contig=0; problem=0; print "region,kind,sequence" > "regions.tsv" }
    {
        name=\$1
        if (name ~ /^chr/) {
            if (seen_contig) problem=1
            safe=name; gsub(/[^A-Za-z0-9_.-]/, "_", safe)
            fname=sprintf("regions/%05d_%s.regions", ++n, safe)
            print name "\t1\t" \$2 > fname
            close(fname)
            print sprintf("%05d_%s,chromosome,%s", n, safe, name) >> "regions.tsv"
        } else {
            seen_contig=1
            print name "\t1\t" \$2 >> "regions/99999_contigs.regions"
            print "99999_contigs,contig," name >> "regions.tsv"
        }
    }
    END {
        if (n==0) { print "ERROR: no sequences begin with chr" > "/dev/stderr"; exit 1 }
        if (problem) { print "ERROR: chr sequences occur after contigs in FASTA index; reorder reference" > "/dev/stderr"; exit 1 }
        if (n>=99999) { print "ERROR: too many chromosome references" > "/dev/stderr"; exit 1 }
    }' '${fai}'
    """
}

process CALL_REGION {
    tag "$region"

    input:
    tuple val(region), path(region_file)
    path bam_bundle

    output:
    tuple val(region), path("${region}.bcf"), path("${region}.bcf.csi"), emit: calls

    script:
    """
    ls -1 *.bam | sort -V > bams.txt
    ${params.bcftools_bin} mpileup \\
        --fasta-ref '${params.reference}' --bam-list bams.txt \\
        --regions-file '${region_file}' \\
        --min-MQ ${params.min_mq} --min-BQ ${params.min_bq} \\
        --max-depth ${params.max_depth} \\
        --skip-any-set UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY \\
        --annotate FORMAT/DP,FORMAT/AD --threads ${task.cpus} -Ou | \\
    ${params.bcftools_bin} call -m -v --ploidy 2 ${params.independent_calling ? '--group-samples -' : ''} \\
        --annotate GQ --threads ${task.cpus} -Ob -o ${region}.bcf
    ${params.bcftools_bin} index --csi ${region}.bcf
    """
}

process CONCAT_REGIONS {
    input:
    path region_bcfs

    output:
    tuple path('calls.raw.bcf'), path('calls.raw.bcf.csi'), emit: raw

    script:
    """
    ls -1 *.bcf | sort -V > region_bcf_order.txt
    ${params.bcftools_bin} concat -f region_bcf_order.txt -Ob -o calls.raw.bcf --threads ${task.cpus}
    ${params.bcftools_bin} index --csi calls.raw.bcf
    """
}



process FILTER_VARIANTS {
    publishDir "${params.outdir}/variants", mode: 'copy', overwrite: true, pattern: 'calls.filtered.vcf.gz*'
    publishDir "${params.outdir}/variants", mode: 'copy', overwrite: true, pattern: 'calls.norm.bcf*'
    publishDir "${params.outdir}/QC/variants", mode: 'copy', overwrite: true, pattern: '*.stats.txt'

    input:
    tuple path(raw_bcf), path(raw_index)

    output:
    tuple path('calls.filtered.vcf.gz'), path('calls.filtered.vcf.gz.csi'), emit: vcf
    tuple path('calls.norm.bcf'), path('calls.norm.bcf.csi'), emit: normalized
    path('calls.filtered.stats.txt'), emit: stats

    script:
    """
    # Normalize variants and retain the complete unfiltered dataset
    ${params.bcftools_bin} norm -f '${params.reference}' --check-ref e \\
        -Ob -o calls.norm.bcf '${raw_bcf}'
    ${params.bcftools_bin} index --csi calls.norm.bcf

    # Mask low-quality genotypes
    ${params.bcftools_bin} +setGT calls.norm.bcf -Ob -o calls.gtmasked.bcf -- \\
        -t q -n . -i 'FMT/DP<${params.min_dp} | FMT/GQ<${params.min_gq} | (GT="het" & (FMT/AD[:0]<${params.min_het_ad} | FMT/AD[:1]<${params.min_het_ad}))'

    # Recalculate missingness after genotype masking and retain biallelic SNPs
    # with at most the configured fraction of missing genotypes
    set -o pipefail

    ${params.bcftools_bin} +fill-tags calls.gtmasked.bcf -Ou -- -t F_MISSING,AC,AN | \\
        ${params.bcftools_bin} view \\
        -i 'QUAL>=${params.min_site_qual} && GT="alt" && INFO/F_MISSING<=${params.max_missing}' \\
        --min-alleles 2 --max-alleles 2 --types snps \\
        -Oz -o calls.filtered.vcf.gz

    ${params.bcftools_bin} index --csi calls.filtered.vcf.gz
    ${params.bcftools_bin} stats calls.filtered.vcf.gz > calls.filtered.stats.txt

    rm calls.gtmasked.bcf
    """
}


process R_QC_REPORT {
    publishDir "${params.outdir}/QC/summary", mode: 'copy', overwrite: true

    input:
    path fastp_jsons
    path mapping_metrics
    path variant_tables
    path report_script

    output:
    path('QC_*.csv'), emit: tables
    path('QC_*.pdf'), emit: plots
    path('QC_*.html'), emit: interactive

    script:
    """
    ${params.rscript_bin} '${report_script}' .
    """
}

process MULTIQC {
    publishDir "${params.outdir}/QC/multiqc", mode: 'copy', overwrite: true

    input:
    path qc_reports

    output:
    path('multiqc_report.html'), emit: html
    path('multiqc_data'), emit: data

    script:
    """
    ${params.multiqc_bin} --force --outdir . .
    """
}


// Shared SNP preparation (default, on full filtered SNP set).
process LD_PRUNE {
    publishDir "${params.outdir}/variants/ld_pruned", mode: 'copy', overwrite: true, pattern: 'calls.LDpruned.vcf.gz*'
    publishDir "${params.outdir}/QC/variants", mode: 'copy', overwrite: true, pattern: 'ld_prune.*'

    input:
    tuple path(vcf), path(vcf_idx)

    output:
    tuple path('calls.LDpruned.vcf.gz'), path('calls.LDpruned.vcf.gz.csi'), emit: vcf
    path('ld_prune.prune.in'), emit: selected
    path('ld_prune.log'), emit: log

    script:
    """
    plink2 --vcf '${vcf}' --double-id --allow-extra-chr \\
        --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 200 truncate \\
        --maf ${params.prune_maf} --geno ${params.prune_geno} \\
        --indep-pairwise ${params.prune_window} ${params.prune_step} ${params.prune_r2} \\
        --out ld_prune
    test -s ld_prune.prune.in || { echo 'ERROR: no SNPs survived LD-pruning filters' >&2; exit 1; }
    plink2 --vcf '${vcf}' --double-id --allow-extra-chr \\
        --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 200 truncate \\
        --extract ld_prune.prune.in --export vcf bgz id-paste=iid \\
        --out calls.LDpruned
    bcftools index --csi calls.LDpruned.vcf.gz
    """
}

process VARIANT_QC {
    publishDir "${params.outdir}/QC/variants", mode: 'copy', overwrite: true

    input:
    tuple path(full), path(full_idx)
    tuple path(pruned), path(pruned_idx)
    path qc_script

    output:
    path('QC_variant_*.csv'), emit: tables

    script:
    """
    bash '${qc_script}' '${full}' '${pruned}'
    """
}

process POPGEN_METADATA {
    input:
    path metadata
    path prep_script
    val require_groups

    output:
    path('sample_population.tsv'), emit: samples

    script:
    """
    Rscript '${prep_script}' '${metadata}' sample_population.tsv '${require_groups}'
    """
}

process PCA {
    publishDir "${params.outdir}/population_genomics/pca", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    path metadata
    path plot_script
    output:
    path('PCA_*'), emit: outputs
    script:
    """
    n=\$(bcftools query -l '${vcf}' | wc -l)
    k=${params.pca_components}
    if (( k >= n )); then k=\$((n-1)); fi
    if (( k < 2 )); then echo 'PCA requires >=3 samples' >&2; exit 1; fi
    plink2 --vcf '${vcf}' --double-id --allow-extra-chr \\
        --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 200 truncate \\
        --pca \$k --out PCA_plink
    Rscript '${plot_script}' PCA_plink.eigenvec PCA_plink.eigenval '${metadata}'
    """
}

process PCOA {
    publishDir "${params.outdir}/population_genomics/pcoa", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    path metadata
    path script_file
    output:
    path('PCoA_*'), emit: outputs
    script:
    """
    Rscript '${script_file}' '${vcf}' '${metadata}'
    """
}

process GENO_PREP {
    input:
    tuple path(vcf), path(idx)
    path script_file
    output:
    tuple path('genotypes.geno'), path('sample_order.tsv'), emit: geno
    script:
    """
    bash '${script_file}' '${vcf}' genotypes.geno sample_order.tsv
    """
}

process GENO_PREP_FULL {
    input:
    tuple path(vcf), path(idx)
    path script_file
    output:
    tuple path('genotypes.geno'), path('sample_order.tsv'), emit: geno
    script:
    """
    bash '${script_file}' '${vcf}' genotypes.geno sample_order.tsv
    """
}


process SNMF_ALPHA {
    publishDir "${params.outdir}/population_genomics/snmf", mode: 'copy', overwrite: true, pattern: 'alpha_*'
    input:
    tuple path(geno), path(sample_order)
    path script_file
    output:
    path('alpha_selected.txt'), emit: alpha
    path('alpha_optimization.csv'), emit: trials
    path('alpha_optimization.pdf'), emit: plot
    script:
    """
    Rscript '${script_file}' '${geno}' '${params.snmf_alpha}' '${params.snmf_alpha_grid}' \\
        ${params.snmf_alpha_reps} ${task.cpus} ${params.seed}
    """
}

process SNMF_ALPHA_FULL {
    publishDir "${params.outdir}/population_genomics/imputation", mode: 'copy', overwrite: true, pattern: 'alpha_*'
    input:
    tuple path(geno), path(sample_order)
    path script_file
    output:
    path('alpha_selected.txt'), emit: alpha
    path('alpha_optimization.csv'), emit: trials
    path('alpha_optimization.pdf'), emit: plot
    script:
    """
    Rscript '${script_file}' '${geno}' '${params.snmf_alpha}' '${params.snmf_alpha_grid}' \\
        ${params.snmf_alpha_reps} ${task.cpus} ${params.seed}
    """
}


// Computation only: run all sNMF repetitions, save the complete LEA project
// (location-independent, so it loads from any work directory) and export the
// cross-entropy table. Plotting lives in SNMF_REPORT, so a plotting error no
// longer forces the expensive sNMF fits to be repeated.
process SNMF_FINAL {
    publishDir "${params.outdir}/population_genomics/snmf", mode: 'copy', overwrite: true, pattern: 'sNMF_*'
    input:
    tuple path(geno), path(sample_order)
    path alpha_file
    path script_file
    output:
    tuple path('genotypes.snmfProject'), path('genotypes.snmf'), emit: project
    path('sNMF_sample_order.tsv'), emit: sample_order
    path('sNMF_cross_entropy.csv'), emit: cross_entropy
    script:
    """
    Rscript '${script_file}' '${geno}' '${sample_order}' '${alpha_file}' \\
        ${params.snmf_kmin} ${params.snmf_kmax} ${params.snmf_reps} ${task.cpus} ${params.seed}
    """
}

// Reporting only: load the completed project (LEA::load.snmfProject, never
// LEA::snmf), pick the best repetition per K, export Q matrices and plots.
// Depends on SNMF_FINAL outputs and on the tracked report script, so editing
// scripts/snmf_report.R only re-runs this process under -resume.
process SNMF_REPORT {
    publishDir "${params.outdir}/population_genomics/snmf", mode: 'copy', overwrite: true
    input:
    tuple path(project_file), path(snmf_dir)
    path sample_order
    path cross_entropy
    path metadata
    path alpha_file
    path script_file
    output:
    path('sNMF_K*_Q.csv'), emit: q_matrices
    path('sNMF_ancestry.pdf'), emit: plots
    script:
    """
    Rscript '${script_file}' '${project_file}' '${sample_order}' '${cross_entropy}' '${metadata}' '${alpha_file}'
    """
}

process IMPUTE {
    publishDir "${params.outdir}/population_genomics/imputation", mode: 'copy', overwrite: true
    input:
    tuple path(geno), path(sample_order)
    path alpha_file
    path script_file
    output:
    path('imputed_*'), emit: results
    script:
    """
    Rscript '${script_file}' '${geno}' '${sample_order}' '${alpha_file}' \\
        ${params.impute_k} ${params.impute_reps} ${task.cpus} ${params.seed} '${params.impute_method}'
    """
}



process TREE {
    publishDir "${params.outdir}/population_genomics/phylogeny", mode: 'copy', overwrite: true

    input:
    tuple path(vcf), path(idx)
    path conversion_script

    output:
    path('tree.*'), emit: outputs
    path('tree_alignment.fasta'), emit: alignment

    script:
    """
    Rscript '${conversion_script}' '${vcf}' tree_alignment.fasta

    # First attempt: complete alignment
    if iqtree2 -s tree_alignment.fasta -m GTR+ASC -B ${params.tree_bootstrap} \\
        -T ${task.cpus} --seed ${params.seed} --prefix tree > iqtree_attempt.log 2>&1; then

        echo "IQ-TREE completed using the full alignment."

    # Fallback: IQ-TREE detected invariant sites
    elif grep -Fq 'Invalid use of +ASC because of' iqtree_attempt.log && \\
         [ -s tree.varsites.phy ]; then

        echo "IQ-TREE detected invariant sites. Retrying with tree.varsites.phy."

        iqtree2 -s tree.varsites.phy -m GTR+ASC -B ${params.tree_bootstrap} \\
            -T ${task.cpus} --seed ${params.seed} --prefix tree_retry

        # Preserve standard VISTA output filenames
        for f in tree_retry.*; do
            mv "\$f" "tree.\${f#tree_retry.}"
        done

    else
        cat iqtree_attempt.log >&2
        exit 1
    fi
    """
}

process MOSDEPTH_D4 {
    tag "$sample"
    publishDir "${params.outdir}/population_genomics/clam/depth", mode: 'copy', overwrite: true, pattern: '*.d4'
    input:
    tuple val(sample), path(bam), path(bai)
    output:
    tuple val(sample), path("${sample}.d4"), emit: depth
    script:
    """
    mosdepth --d4 -t ${task.cpus} -Q ${params.min_mq} -F 3844 '${sample}' '${bam}'
    mv '${sample}.per-base.d4' '${sample}.d4'
    """
}

process CLAM_LOCI {
    publishDir "${params.outdir}/population_genomics/clam", mode: 'copy', overwrite: true, pattern: 'callable.zarr'
    input:
    path depths
    path sample_population
    output:
    path('callable.zarr'), emit: loci
    script:
    """
    awk -F '\t' 'BEGIN {OFS="\t"; print "sample_name", "file_path", "population"} \\
        NR>1 {print \$1, \$1 ".d4", \$2}' '${sample_population}' > clam_samples.tsv
    clam loci -o callable.zarr -m ${params.clam_min_dp} -M ${params.clam_max_dp} \\
        -t ${task.cpus} --samples clam_samples.tsv
    """
}

process CLAM_STATS {
    publishDir "${params.outdir}/population_genomics/clam/statistics", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    path loci
    path sample_population
    output:
    path('clam_results'), emit: results
    script:
    """
    mkdir -p clam_results
    clam stat -o clam_results/ -w ${params.clam_window} -t ${task.cpus} \\
        -c '${loci}' --samples '${sample_population}' '${vcf}'
    """
}

process FIS {
    publishDir "${params.outdir}/population_genomics/fis", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    path sample_population
    path script_file
    output:
    path('FIS_*'), emit: result
    script:
    """
    bash '${script_file}' '${vcf}' '${sample_population}'
    """
}

process LD_DECAY {
    publishDir "${params.outdir}/population_genomics/ld_decay", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    output:
    path('LDdecay*'), emit: result
    script:
    """
    PopLDdecay -InVCF '${vcf}' -OutStat LDdecay -MaxDist ${params.ld_max_kb} \\
        -MAF ${params.ld_maf} -Miss ${params.ld_miss}
    """
}

process TAJIMA {
    publishDir "${params.outdir}/population_genomics/tajima", mode: 'copy', overwrite: true
    input:
    tuple path(vcf), path(idx)
    output:
    path('tajima.Tajima.D'), emit: table
    script:
    """
    vcftools --gzvcf '${vcf}' --TajimaD ${params.tajima_window} --out tajima
    """
}

workflow {
    def allowed = ['pca', 'pcoa', 'snmf', 'tree', 'pi', 'fst', 'dxy', 'het', 'fis', 'ld_decay', 'tajima', 'impute', 'basic'] as Set
    def requested = (params.analyses ?: 'basic').split(',').collect { it.trim().toLowerCase() }.findAll { it } as Set
    if (!(requested - allowed).isEmpty()) error "Unknown analyses: ${(requested - allowed).join(', ')}"
    def needs_clam = !(['pi','fst','dxy','het'].toSet().intersect(requested).isEmpty())
    def run_reads = !params.vcf
    // If unspecified, use variants for DNA only. CLI accepts --call_variants true/false.
    def variant_option = params.call_variants == null ? null : params.call_variants.toString().toLowerCase()
    if (variant_option != null && !(variant_option in ['true', 'false']))
        error '--call_variants must be true or false'
    def do_calling = run_reads && (variant_option == null ? params.mode == 'dna' : variant_option == 'true')
    def has_vcf = !run_reads || do_calling

    if (run_reads && !(params.mode in ['dna', 'rna'])) error '--mode must be dna or rna'
    if (run_reads && !params.reference) error 'Specify --reference /absolute/path/ref.fasta.gz'
    if (run_reads && !file(params.reference).exists()) error "Reference not found: ${params.reference}"
    if (run_reads && !file("${params.reference}.fai").exists()) error "Missing FASTA index: ${params.reference}.fai"
    if (run_reads && params.mode == 'rna') {
        if (!params.star_index || !file(params.star_index).exists())
            error 'RNA mode requires --star_index pointing to the STAR genome index'
        if (params.gtf && !file(params.gtf).exists()) error "GTF annotation not found: ${params.gtf}"
        if (!params.gtf && !file("${params.star_index}/geneInfo.tab").exists())
            error 'STAR GeneCounts requires gene annotation: supply --gtf /path/annotation.gtf or a STAR index built with a GTF (geneInfo.tab)'
    }
    if (!has_vcf && requested.any { it != 'basic' })
        error "Requested SNP analyses (${(requested - ['basic']).join(', ')}) require a VCF. Set --call_variants true or provide --vcf."

    def meta = file(params.metadata, checkIfExists: true)
    def meta_ch = channel.value(meta)
    def filtered_ch
    def bams_ch
    def fastp_json_ch
    def map_qc_files_ch

    if (run_reads) {
        def samples_ch = channel.fromPath(params.metadata, checkIfExists: true)
            .splitCsv(header: true).map { row ->
                def sample = (row.sample ?: '').trim()
                if (!(sample ==~ /[A-Za-z0-9_.-]+/)) error "Invalid sample name: ${sample}"
                if (!row.fastq_1 || !row.fastq_2) error "Missing fastq_1/fastq_2 for ${sample}"
                tuple(sample, file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true))
            }
        FASTQC_RAW(samples_ch)
        FASTP(samples_ch)
        if (params.mode == 'dna') {
            MAP_DNA(FASTP.out.reads)
            bams_ch = MAP_DNA.out.bam
            star_reports_ch = channel.empty()
        } else {
            // Stage the GTF as a tracked input (or an index annotation marker).
            def annotation_path = params.gtf ?: "${params.star_index}/geneInfo.tab"
            MAP_RNA(FASTP.out.reads, channel.value(file(annotation_path, checkIfExists: true)))
            bams_ch = MAP_RNA.out.bam
            star_reports_ch = MAP_RNA.out.starqc.map { sample, log -> log }
            STAR_COUNT_MATRIX(MAP_RNA.out.counts.map { sample, counts -> counts }.collect(),
                channel.value(file("${projectDir}/scripts/star_count_matrix.R")))
        }
        MAPPING_QC(bams_ch)
        fastp_json_ch = FASTP.out.qc.map { sample, json, html -> json }
        map_qc_files_ch = MAPPING_QC.out.metrics.flatMap { sample, counts, bychr, flagstat, idxstats -> [counts, bychr] }
        def multiqc_inputs_ch = FASTQC_RAW.out.reports.flatMap { sample, zip, html -> zip }
            .mix(fastp_json_ch)
            .mix(MAPPING_QC.out.metrics.map { sample, counts, bychr, flagstat, idxstats -> flagstat })
            .mix(star_reports_ch)
        MULTIQC(multiqc_inputs_ch.collect())

        if (do_calling) {
            MAKE_REGIONS(channel.value(file("${params.reference}.fai", checkIfExists: true)))
            def region_ch = MAKE_REGIONS.out.region_files.flatten().map { f -> tuple(f.baseName, f) }
            def all_bams_ch = bams_ch.map { sample, bam, csi -> [bam, csi] }.collect().map { it.flatten() }
            CALL_REGION(region_ch, all_bams_ch)
            def region_bcfs_ch = CALL_REGION.out.calls.map { region, bcf, csi -> [bcf, csi] }.collect().map { it.flatten() }
            CONCAT_REGIONS(region_bcfs_ch)
            FILTER_VARIANTS(CONCAT_REGIONS.out.raw)
            filtered_ch = FILTER_VARIANTS.out.vcf
        }
    } else {
        if (!file(params.vcf).exists()) error "VCF not found: ${params.vcf}"
        def ix = file("${params.vcf}.csi").exists() ? "${params.vcf}.csi" : "${params.vcf}.tbi"
        filtered_ch = channel.value(tuple(file(params.vcf, checkIfExists: true), file(ix, checkIfExists: true)))
        if (needs_clam) {
            if (!params.bam_dir) error 'clam in --vcf mode requires --bam_dir (sample.bam + sample.bam.csi)'
            bams_ch = channel.fromPath(params.metadata, checkIfExists: true).splitCsv(header: true).map { row ->
            def sample = (row.sample ?: '').trim()
            def bam = "${params.bam_dir}/${sample}.bam"
            def bam_index = file("${bam}.csi").exists() ? "${bam}.csi" : "${bam}.bai"
            tuple(sample, file(bam, checkIfExists: true), file(bam_index, checkIfExists: true))
            }
        }
    }

    if (has_vcf) {
        LD_PRUNE(filtered_ch)
        VARIANT_QC(filtered_ch, LD_PRUNE.out.vcf, channel.value(file("${projectDir}/scripts/variant_qc.sh")))
    }
    if (run_reads) {
        // A harmless marker file fulfils the QC process's path input when
        // variant calling is disabled; the R report then produces read/mapping QC only.
        // Collect the VARIANT_QC tables so one R_QC_REPORT execution stages every
        // QC_variant_*.csv at once (an uncollected queue channel would run the
        // process once per file, each time staging only one of the tables).
        def variant_qc_inputs_ch = (has_vcf ? VARIANT_QC.out.tables
                                            : channel.value(file("${projectDir}/scripts/no_variants.txt"))).collect()
        R_QC_REPORT(fastp_json_ch.collect(), map_qc_files_ch.collect(), variant_qc_inputs_ch,
            channel.value(file("${projectDir}/scripts/qc_report.R")))
    }

    if (has_vcf) {
        // Population assignments are needed for clam, sNMF plots and FIS.
        if (needs_clam || 'snmf' in requested || 'pca' in requested || 'pcoa' in requested || 'fis' in requested) {
            POPGEN_METADATA(meta_ch, channel.value(file("${projectDir}/scripts/metadata_population.R")),
                (['fst','dxy','fis'].any { it in requested }).toString())
        }
        if ('pca' in requested) {
            PCA(LD_PRUNE.out.vcf, meta_ch, channel.value(file("${projectDir}/scripts/pca_plot.R")))
        }
        if ('pcoa' in requested) {
            PCOA(LD_PRUNE.out.vcf, meta_ch, channel.value(file("${projectDir}/scripts/pcoa.R")))
        }
        if ('tree' in requested) {
            TREE(LD_PRUNE.out.vcf, channel.value(file("${projectDir}/scripts/vcf_to_fasta.R")))
        }
        if ('snmf' in requested || ('impute' in requested && params.impute_dataset == 'pruned')) {
            GENO_PREP(LD_PRUNE.out.vcf, channel.value(file("${projectDir}/scripts/vcf_to_geno.sh")))
            SNMF_ALPHA(GENO_PREP.out.geno, channel.value(file("${projectDir}/scripts/snmf_alpha.R")))
            if ('snmf' in requested) {
                SNMF_FINAL(GENO_PREP.out.geno, SNMF_ALPHA.out.alpha,
                    channel.value(file("${projectDir}/scripts/snmf_final.R")))
                SNMF_REPORT(SNMF_FINAL.out.project, SNMF_FINAL.out.sample_order,
                    SNMF_FINAL.out.cross_entropy, meta_ch, SNMF_ALPHA.out.alpha,
                    channel.value(file("${projectDir}/scripts/snmf_report.R")))
            }
        }
        if ('impute' in requested) {
            if (!(params.impute_dataset in ['full', 'pruned'])) error '--impute_dataset must be full or pruned'
            if (params.impute_dataset == 'pruned') {
                IMPUTE(GENO_PREP.out.geno, SNMF_ALPHA.out.alpha,
                    channel.value(file("${projectDir}/scripts/snmf_impute.R")))
            } else {
                GENO_PREP_FULL(filtered_ch, channel.value(file("${projectDir}/scripts/vcf_to_geno.sh")))
                SNMF_ALPHA_FULL(GENO_PREP_FULL.out.geno, channel.value(file("${projectDir}/scripts/snmf_alpha.R")))
                IMPUTE(GENO_PREP_FULL.out.geno, SNMF_ALPHA_FULL.out.alpha,
                    channel.value(file("${projectDir}/scripts/snmf_impute.R")))
            }
        }
        if (needs_clam) {
            MOSDEPTH_D4(bams_ch)
            def depth_files_ch = MOSDEPTH_D4.out.depth.map { sample, d4 -> d4 }.collect()
            CLAM_LOCI(depth_files_ch, POPGEN_METADATA.out.samples)
            CLAM_STATS(filtered_ch, CLAM_LOCI.out.loci, POPGEN_METADATA.out.samples)
        }
        if ('fis' in requested) FIS(filtered_ch, POPGEN_METADATA.out.samples,
            channel.value(file("${projectDir}/scripts/fis.sh")))
        if ('ld_decay' in requested) LD_DECAY(filtered_ch)
        if ('tajima' in requested) TAJIMA(filtered_ch)
    }
}
