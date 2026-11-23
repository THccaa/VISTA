# VISTA

**Variant Identification, Structure, Trees and Allelic diversity**  
*A modular Nextflow pipeline for Illumina read processing, variant discovery and population genomics.*

VISTA processes paired-end DNA- or RNA-seq reads through quality control and alignment. DNA runs can call/filter SNPs and perform LD pruning; RNA runs quantify gene expression during STAR alignment, with optional variant calling. It can also start directly from an existing VCF and run selected population-genomic analyses. Tasks are submitted to PBS Pro and run in Apptainer containers.

> **Development status:** The original read-processing/variant-calling workflow was tested on HHU Hilbert. The population-genomic extensions are implemented but have **not** yet been validated end-to-end on Hilbert; test them with a small dataset before production use.

## Features

- **One entry point:** `run.sh`, invoked from each analysis directory.
- **Core workflow:** FastQC → fastp → BWA-MEM2 (DNA) or STAR (RNA) → read/mapping QC. DNA includes bcftools SNP calling/filtering and PLINK2 LD pruning by default; RNA includes STAR gene counting and skips variants by default.
- **Optional analyses:** PCA, GENPOFAD PCoA, sNMF (automatic alpha tuning), IQ-TREE2 phylogeny, clam diversity/differentiation (π, FST, dXY, heterozygosity), FIS, LD decay, Tajima's D and sNMF-based imputation.
- **QC deliverables:** MultiQC and PDF + interactive HTML summaries; when a VCF is produced, these also report full versus LD-pruned SNP counts per chromosome.
- **Reproducible project settings:** project-specific `project.config` overrides without modifying VISTA's installed defaults.
- **Resume:** Nextflow caches successful steps; add analyses or adjust parameters with `-resume`.

## Requirements

VISTA is currently configured for **HHU Hilbert (PBS Pro)**. It requires Java, Nextflow, `qsub`, Apptainer and access to a shared filesystem. The launcher loads `Java/20.0.2` and a Hilbert-specific Conda environment; adapt `run.sh` and the PBS account/bind paths in `nextflow.config` on another cluster.

VISTA uses seven Apptainer images, stored under `containers/`:

| Image | Main tools |
|---|---|
| `qc.sif` | FastQC, fastp, MultiQC |
| `map_dna.sif` | BWA-MEM2, samtools |
| `map_rna.sif` | STAR, samtools |
| `variants.sif` | bcftools, samtools |
| `r_qc.sif` | R, ggplot2, Plotly, interactive reporting |
| `popgen.sif` | PLINK2, LEA, IQ-TREE2, GENPOFAD, PopLDdecay, VCFtools |
| `clam.sif` | clam, mosdepth/D4 |

Build images on a host supporting Apptainer builds:

```bash
cd vista/containers
./build.sh all
# Or build only the two new images if you already have the original five:
./build.sh popgen
./build.sh clam
```

The ZIP/repository provides `.def` recipes, **not** prebuilt `.sif` images. See [`containers/README.md`](containers/README.md) for details.

## Quick start

### 1. Set up an analysis directory

Keep VISTA's installed code separate from your data and results:

```bash
vista=/gpfs/project/projects/PlantGen/timo/software/vista  # change to your installation
mkdir -p /gpfs/scratch/hellwit/my_analysis
cd /gpfs/scratch/hellwit/my_analysis

cp "$vista/examples/metadata.csv" metadata.csv
cp "$vista/examples/project.config" project.config
```

Edit `metadata.csv` to list your actual samples/FASTQs. Optionally uncomment parameters in `project.config` to override defaults. `run.sh` detects this file **automatically** when invoked from the analysis directory.

### 2. Run the basic pipeline

```bash
"$vista/run.sh" -profile apptainer --mode dna --reference /absolute/path/reference.fasta.gz
```

For RNA-seq, STAR also counts reads per gene *during alignment* (`--quantMode GeneCounts`). Supply a **GTF gene annotation** at mapping time or use a STAR index built with that annotation:

```bash
"$vista/run.sh" -profile apptainer \
    --mode rna --reference /absolute/path/reference.fasta.gz \
    --star_index /absolute/path/STAR_index \
    --gtf /absolute/path/annotation.gtf
```

This produces per-sample STAR counts and three merged count matrices (unstranded, forward-stranded, reverse-stranded). **Variant calling is skipped by default for RNA-seq.** If the index already contains GTF-derived annotation (`geneInfo.tab`), `--gtf` is optional.

### 3. Request optional analyses

```bash
"$vista/run.sh" -profile apptainer \
    --mode dna --reference /absolute/path/reference.fasta.gz \
    --analyses 'pca,pcoa,snmf,tree,pi,fst,dxy,het' -resume
```

Read QC, trimming, mapping and QC run for all read-based analyses. SNP analysis modules require a VCF: DNA enables calling by default, whereas RNA needs `--call_variants true` to enable it. Successfully cached tasks are reused with `-resume`.

### 4. Start from an existing VCF (no read processing)

```bash
"$vista/run.sh" -profile apptainer \
    --vcf /absolute/path/calls.filtered.vcf.gz \
    --analyses 'pca,pcoa,snmf,tree'
```

The input must be a bgzipped, indexed VCF (`.csi` or `.tbi`), with sample IDs matching `metadata.csv`. VISTA still runs LD pruning and variant QC. For **clam** analyses in this mode, supply `--bam_dir /absolute/path/bams` (containing indexed `sample.bam` files).

### Control variant calling

`call_variants` defaults to `null` (automatic): **DNA → true, RNA → false**. You can override it per project in `project.config` or on the command line:

```bash
# RNA: quantify expression and also call SNPs
"$vista/run.sh" -profile apptainer --mode rna \
    --reference /absolute/path/reference.fasta.gz \
    --star_index /absolute/path/STAR_index --gtf /absolute/path/annotation.gtf \
    --call_variants true -resume

# DNA: trimming, mapping and read/mapping QC, without SNP calling
"$vista/run.sh" -profile apptainer --mode dna \
    --reference /absolute/path/reference.fasta.gz --call_variants false
```

When variant calling is disabled, VISTA skips `MAKE_REGIONS`, bcftools calling/filtering, LD pruning and variant QC. The read/mapping QC PDF and HTML are still generated. Requesting SNP-based analyses without a VCF triggers a clear error. VCF-only runs (`--vcf`) bypass read processing and use that VCF for the selected downstream analyses.

## Input: `metadata.csv`

One table replaces a FASTQ sample sheet plus a separate population metadata file:

```csv
sample,fastq_1,fastq_2,population,region,cytotype
Acc1,raw_reads/Acc1.1.fq.gz,raw_reads/Acc1.2.fq.gz,PopA,Europe,4n
Acc2,raw_reads/Acc2.1.fq.gz,raw_reads/Acc2.2.fq.gz,PopA,Europe,4n
Acc3,raw_reads/Acc3.1.fq.gz,raw_reads/Acc3.2.fq.gz,PopB,Asia,4n
```

- `sample` is always required and must be unique (letters, numbers, `.`, `_`, `-`).
- `fastq_1`, `fastq_2` are required for read processing; paths can be absolute or relative to the analysis directory.
- `population` is required for population comparisons (e.g., FST, dXY, FIS); other columns are optional and available for plot annotation.
- For VCF-only runs, the metadata file only needs a `sample` column (plus any grouping columns needed by the chosen analyses).

## Project-specific configuration

**Do not edit the installed `nextflow.config` for each dataset.** That file defines VISTA's defaults and cluster resources. Make a small `project.config` in each analysis directory instead.

```bash
cp "$vista/examples/project.config" ./project.config
```

Uncomment only the desired overrides, for example:

```groovy
params {
    min_dp = 5
    min_het_ad = 3
    prune_maf = 0.05
    prune_geno = 0.2
    prune_r2 = 0.1
    snmf_kmax = 10
    // call_variants = false  // disable SNP calling for this project
    // gtf = "/absolute/path/to/annotation.gtf"  // RNA gene counting
    clam_min_dp = 5
}
```

The launcher automatically loads `./project.config` when it exists; no additional command-line option is needed. You can also supply another config explicitly, e.g. `-c /path/to/extra.config`, or override individual values with `--min_dp 5`.

**Precedence, lowest to highest:** installed `nextflow.config` → auto-loaded `project.config` → additional `-c` config(s) → command-line `--parameter` values. Relative `metadata`/`outdir` settings use the analysis directory. Full parameter explanations, units and default values are in [`nextflow.config`](nextflow.config). Nextflow configuration precedence: [Seqera documentation](https://docs.seqera.io/nextflow/config/).

The template also shows how to override a specific process's CPU/memory/time settings if a dataset needs more resources.
Resources and container images are defined together per process; the
`apptainer` profile enables the runtime while retaining those resource requests.

## Available analyses

| Select with `--analyses` | Input | Method / output |
|---|---|---|
| `basic` (default) | FASTQ pairs | QC, alignment; RNA gene counts; DNA SNP calling/filtering/LD pruning by default |
| `pca` | LD-pruned VCF | PLINK2 principal components (`PCA`); tables, PDF/HTML variants (`PCA_REPORT`) |
| `pcoa` | LD-pruned VCF | GENPOFAD distances + PCoA (`PCOA`); tables, PDF/HTML variants (`PCOA_REPORT`) |
| `snmf` | LD-pruned VCF | LEA; optimize alpha by cross-entropy, run the K range (`SNMF_FINAL`), then export Q matrices and plots (`SNMF_REPORT`) |
| `tree` | LD-pruned VCF | IQ-TREE2 SNP tree (`GTR+ASC`), ultrafast bootstrap; annotated PDFs (`TREE_REPORT`) |
| `pi,fst,dxy,het` | Full filtered VCF + BAM-derived callable sites | clam; selecting any one requests the combined clam calculation |
| `fis` | Full filtered VCF + populations | Within-population heterozygosity/inbreeding statistics |
| `ld_decay` | Full filtered VCF | PopLDdecay; distance/pair-count table and PDF (`LD_DECAY_REPORT`) |
| `tajima` | Full filtered VCF | Windowed Tajima's D (VCFtools; caveat below) |
| `impute` | Full filtered or LD-pruned VCF | LEA/sNMF imputation; LFMM genotype matrix, not an imputed VCF |

Useful controls include `prune_maf`, `prune_geno`, `prune_window`, `prune_step`, `prune_r2`, `pca_components`, `snmf_alpha`, `snmf_kmin`, `snmf_kmax`, `snmf_reps`, `impute_dataset`, `impute_k`, `clam_min_dp`, `clam_max_dp`, `clam_window`, `clam_per_sample` and `clam_smooth_windows`. See the annotated config rather than relying on fixed settings across projects.

### Calculation and reporting dependencies

These are normal dependencies for a new run, from FASTQs or a supplied VCF.
`POPGEN_METADATA` first checks that the filtered VCF and metadata contain
exactly the same unique sample IDs; leading zeros are preserved. Independent
branches retain their own recorded sample order and reports join by exact ID.
Sample/population names use letters, digits, dots, underscores and hyphens;
missing population labels become `default`.

| Calculation | Reporting | Additional inputs |
|---|---|---|
| `PCA` | `PCA_REPORT` | Metadata; sNMF assignments only when `snmf` is selected |
| `PCOA` | `PCOA_REPORT` | Metadata; optional sNMF assignments |
| `SNMF_FINAL` | `SNMF_REPORT` | Metadata; completed LEA project and cross-entropy |
| `TREE` | `TREE_REPORT` | Metadata; optional sNMF assignments |
| `CLAM_STATS` | `CLAM_PLOTS` | Metadata; optional sNMF assignments; chromosome lengths |
| `LD_DECAY` | `LD_DECAY_REPORT` | PopLDdecay's distance-bin statistics |

Calculations never wait for sNMF colouring. When `snmf` is requested,
Nextflow holds the relevant reporting tasks until `SNMF_REPORT` emits its
assignment table. Otherwise reports run without that input; no analysis
automatically enables sNMF. For example, `--analyses pca,pcoa,snmf` produces
raw, population-coloured and sNMF-coloured ordinations; `--analyses pca,pcoa`
produces the first two. Tree and diversity analyses remain independently
selectable. Reporting scripts and shared helpers are tracked `path` inputs
only to reports, so palette/report edits do not rerun the calculations.

### Ordination, tree and LD-decay reports

Under `population_genomics/pca/` and `population_genomics/pcoa/`, the prefixes
`PCA` and `PCoA` each have `_raw`, `_population` and, when requested, `_snmf`
variants in both `.pdf` and interactive `.html` formats. Existing `_plot.pdf`
and `_interactive.html` names are retained as population-coloured aliases.
Coordinate/eigenvalue CSVs retain the original sample IDs and include the
annotations used in the figures. Only categorical sNMF colouring uses the
60% rule below; raw ordination coordinates are unchanged.

PCA axes show PLINK eigenvalues, since a requested subset of eigenvalues
does not establish total variance. The eigenvalue table distinguishes the
fraction of reported positive eigenvalues from a total-variance fraction.
PCoA uses matched Lingoes-corrected coordinates and eigenvalues when a
correction is required, otherwise ordinary coordinates/eigenvalues. A
missing second axis is displayed at zero and labelled as unavailable rather
than interpreted as an inferred biological dimension.
Missing or partially missing genotypes are excluded pairwise for GENPOFAD;
pairs with no overlapping called SNPs fail explicitly instead of receiving
an invented distance.

PLINK normally rejects frequency/LD estimation with fewer than 50 founders.
For an intentionally small exploratory cohort, `plink_allow_small_samples = true`
explicitly enables its `--bad-freqs`/`--bad-ld` overrides for PCA and pruning;
the default retains PLINK's safeguards. Small-cohort frequencies and LD have
limited precision ([PLINK documentation](https://www.cog-genomics.org/plink/2.0/input)).

`population_genomics/phylogeny/` contains `tree_raw.pdf`,
`tree_population.pdf`, optional `tree_snmf.pdf` and
`tree_tip_annotations.csv`, alongside the IQ-TREE outputs. Trees are shown
without assigning an ancestral root. `population_genomics/ld_decay/` contains
`LDdecay.stat.gz`, `LDdecay_summary.csv` and `LDdecay_plot.pdf`. LD distances
are in bp in the table and kb on the plot; mean r² is reconstructed from
each distance bin's summed r² and pair count, retaining the reported values.

LEA input preparation streams the LD-pruned VCF for sNMF and pruned imputation,
or the full filtered VCF for full imputation, using `bcftools query` and AWK.
`scripts/vcf_to_geno.sh input.vcf.gz genotypes.geno sample_order.tsv` writes one
SNP per row and preserves VCF header sample order. Diploid reference, heterozygous
and alternate calls become `2`, `1` and `0`; fully or partially missing calls
become `9` (including a lone `.` with unspecified ploidy). Multiallelic sites,
non-SNP alleles and other ploidies are rejected. Memory use is proportional to
one variant record, and no PED intermediate is created. The converter is a
tracked Nextflow input: rerun with `-resume` to refresh preparation and affected
downstream tasks while retaining completed upstream tasks.

Converter regression tests use `python3 -m unittest discover -s tests -v` with
`bcftools` on `PATH`; the LEA acceptance test also requires `Rscript` and LEA.

### sNMF: computation and reporting are separate processes

The final sNMF step is split so that a plotting error never forces the
expensive sNMF fits to be repeated:

- **`SNMF_FINAL`** (computation only) runs `LEA::snmf()` for the configured K
  range and repetitions, saves the complete LEA project
  (`genotypes.snmfProject` + the `genotypes.snmf/` directory) in its Nextflow
  work directory, and exports `sNMF_cross_entropy.csv` (columns `K`, `run`,
  `cross_entropy`) and `sNMF_sample_order.tsv`. The project file is written
  with an empty `projDir`, so the `.snmfProject` + `.snmf/` pair can be loaded
  with `LEA::load.snmfProject()` from any directory, including a different
  Nextflow work directory.
- **`SNMF_REPORT`** (reporting only) depends on the `SNMF_FINAL` outputs and
  loads the completed project — it never calls `LEA::snmf()`. It selects the
  best repetition per K by minimum cross-entropy and writes `sNMF_K*_Q.csv`,
  `sNMF_K*_population_Q.csv` (population means from `metadata.csv`) and
  `sNMF_ancestry.pdf` (one ancestry barplot per K plus a cross-entropy page).
  For each K, individuals are sorted by their largest ancestry component,
  decreasing membership in that component, then sample ID; actual IDs are
  printed vertically. A shared muted palette retains its first 15 colours
  and extends deterministically for larger K; the same cluster colours are
  used by ordination, tree and clam reports. Colours identify component
  numbers; independent fits at different K are not aligned ancestral
  populations. Many simultaneous colours cannot be fully distinguishable
  for every colour-vision deficiency. The final K range supports
  `1 <= K < number of samples`.
  Automatic alpha tuning requires at least three samples; for two samples,
  use an explicit positive `snmf_alpha` and `snmf_kmin = snmf_kmax = 1`.
  Q dimensions, finite nonnegative values, sample identities and row sums
  are checked before plotting. Invalid Q data fail with a diagnostic. Valid
  rows within text-rounding tolerance are scaled to unit height only for
  display, preventing hard y-axis limits from dropping stacked segments;
  exported coefficients retain their original values.

`sNMF_best_k.tsv` records the K/run with the **lowest masked-genotype
cross-entropy across all evaluated runs**, its score and selection method.
Exact ties choose smaller K, then smaller run number. This is LEA's predictive
criterion ([LEA manual](https://bioconductor.org/packages/release/bioc/manuals/LEA/man/LEA.pdf)),
not Evanno's ΔK, which is not defined for these cross-entropy scores. Selection
is restricted to the configured K range; a minimum at its boundary warrants
examining a wider range. `sNMF_best_assignment.tsv` contains `sample`, `K`,
`dominant_cluster`, `assigned_cluster`, `max_ancestry`, `assignment_threshold`
and `run` from that K's best-run Q matrix (component ties choose the lowest
component number). `assigned_cluster` is the dominant cluster only when
`max_ancestry >= 0.60`; lower memberships are labelled **`Admixed`**, shown
in neutral grey consistently in every categorical report. The threshold
does not alter Q values, ancestry stacks or dominant-cluster ordering.

Both R scripts are tracked Nextflow `path` inputs. With `-resume`, editing
`scripts/snmf_report.R` re-runs `SNMF_REPORT` and dependent reports; changing `snmf_alpha`,
`snmf_kmin`, `snmf_kmax`, `snmf_reps` or `seed` invalidates `SNMF_FINAL`.
Both processes publish with `overwrite: true`, so resumed runs replace
same-named published reports.

### clam diversity plots

`CLAM_PLOTS` reads the `CLAM_STATS` results channel and metadata, publishing
`clam_individual_summary.pdf/.csv` and `clam_genomewide_pi_het.pdf/.csv` to
`population_genomics/clam/plots/` with overwrite enabled. The R script is a
tracked input: changing `scripts/clam_plots.R`, `clam_smooth_windows` (default
5) or `clam_chromosome_regex` only repeats plotting under `-resume`.
The plotting process uses `popgen.sif`; the clam calculation uses `clam.sif`.
Adding `snmf` to `--analyses` supplies best-run assignments directly through
a channel. Without sNMF, individual points use a neutral colour. Metadata
and assignment sample IDs must match exactly; missing or duplicate IDs fail.

The input schema is clam 1.1.4's `pi.tsv` (`chrom`, `start`, `end`,
`population`, `pi`, `comparisons`, `differences`) and `heterozygosity.tsv`
(`chrom`, `start`, `end`, `sample`, `population`, `het_total`,
`callable_total`, `heterozygosity`). π is **population-level**, not an
individual statistic, so the upper summary panel explicitly shows population
π. New runs default to `clam_per_sample = true`: `CLAM_LOCI` runs
`loci --per-sample` to retain individual callable masks, and the lower panel
shows one point per callable individual plus a violin when enough values
exist. With `clam_per_sample = false`, population-count masks produce
population-level heterozygosity instead; the panel and CSV state that level.
No individual π or individual heterozygosity is invented from population
outputs. See the [clam documentation](https://cademirch.github.io/clam/).
When π contains differences but all heterozygous counts are zero, tables
and plots flag this for checking against the source VCF and clam mode;
original zero counts are preserved.

Summaries and genome-window aggregation pool numerators and denominators:
π = summed differences / summed comparisons; heterozygosity = summed
heterozygous calls / summed callable sample-sites. Across populations these
are weighted **within-population** π, not π of a merged population; no
between-population differences are added. The genome figure uses actual
window coordinates, natural chromosome order, and lengths from the reference
FAI or VCF header where supplied, otherwise observed window ends. The default
`clam_chromosome_regex` includes numeric/sex chromosomes, letter suffixes and
numbered assembly parts such as `chr1H_1`, with optional `chr`/`chromosome`
prefixes; override it for other naming schemes. Assembly parts remain
separately labelled reference sequences. Unanchored
contigs are excluded from the figure but retained in the CSV. Rolling means
pool denominators within each chromosome and contiguous coverage segment;
missing windows and large gaps break the smoother. Original counts, rates,
positions and smoothed values remain in the genome CSV: `row_type` separates
`original` source records, `pooled` window estimates (with `smoothed_value`)
and `chromosome` layout records, including chromosomes with no coverage.
Terminal windows retain their original bounds; only display positions are
clipped to supplied reference lengths. Sparse RADseq data
describe callable loci and need not represent the whole chromosome uniformly.

### STAR gene counts (RNA mode)

`--quantMode GeneCounts` outputs a `sample.ReadsPerGene.out.tab` file for every sample in `expression/star_counts/` and four merged tables in `expression/`:

- `gene_counts_unstranded.tsv` — gene × sample raw count matrix (STAR column 2).
- `gene_counts_forward.tsv` — same for forward-stranded libraries (STAR column 3).
- `gene_counts_reverse.tsv` — same for reverse-stranded libraries (STAR column 4).
- `gene_counts_assignment.tsv` — per-sample counts for STAR's unassigned/ambiguous categories (all strandedness conventions).

These are **raw fragment counts** (not normalized expression). For an unstranded library, use `gene_counts_unstranded.tsv`; for stranded libraries choose the matching orientation. STAR requires GTF exon entries with a `gene_id`, supplied through `--gtf` or embedded in the index. Counts are based on STAR's alignments during mapping, before the additional MAPQ filter applied when producing the final BAM. See the [STAR manual](https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex).

## Outputs

Outputs are published within the analysis directory:

```text
my_analysis/
├── metadata.csv
├── project.config                 # optional; local analysis settings
├── raw_reads/                     # user-supplied, not created by VISTA
├── reads_filtered/
├── reads_mapped/                  # BAM and CSI indexes
├── expression/                    # RNA mode only
│   ├── star_counts/                # per-sample STAR ReadsPerGene tables
│   └── gene_counts_*.tsv          # three matrices + assignment summary
├── variants/                      # only if variant calling / VCF input
│   ├── calls.filtered.vcf.gz      # full filtered biallelic SNP set
│   └── ld_pruned/calls.LDpruned.vcf.gz
├── QC/
│   ├── fastqc_raw/  fastp/  mapping/  multiqc/
│   ├── variants/                  # per-chromosome full/pruned SNP counts
│   └── summary/                   # QC_summary.pdf, QC_summary.html, CSVs
├── population_genomics/
│   ├── pca/  pcoa/  snmf/  phylogeny/
│   ├── clam/  fis/  ld_decay/  tajima/  imputation/
├── logs/                           # trace, timeline, execution report
└── work/                           # Nextflow cache; retain for -resume
```

Individual subdirectories appear only when their corresponding workflow steps are run; e.g., RNA expression-only analysis has `expression/` but no `variants/`. `-resume` needs the existing `work/` directory and `.nextflow/` state; do not delete these between incremental runs.

VISTA supports restarting with `-resume`: unchanged tasks are reused, while
changed tasks and their affected downstream analyses are recalculated. Every
`publishDir` explicitly sets `overwrite: true`, so current task outputs replace
existing published files with the same names, including on resumed runs. Output
directories, filenames and publishing patterns stay the same; files outside
those published outputs are left alone. Files from older runs that are no longer
produced are **not removed automatically**, so use a separate output directory
for a different analysis and review obsolete files when changing the selected
analyses or output names.

Run the publication integration test with `nextflow` and Java on `PATH`:

```bash
python3 -m unittest discover -s tests -p 'test_publish_resume.py' -v
```

It runs a small workflow three times in a temporary directory and checks task
cache statuses, task hashes and published contents after a change and an
unchanged restart, including restoration of stale published copies from cache.

## Assumptions and limitations

- The current bcftools workflow calls **diploid genotypes** (`--ploidy 2`). It can be used with separately mapped/called tetraploid subgenomes represented as diploid loci, but it is not a general polyploid variant caller.
- The reference must have an `.fai` and the appropriate BWA-MEM2/STAR indexes. **If variant calling is enabled**, sequences named `chr*` must occur **before contigs** in the FASTA index, as the caller partitions chromosomes and contigs separately. RNA expression-only runs do not need this caller-specific reference ordering.
- Diversity statistics (π, FST, dXY and clam heterozygosity) use **full filtered SNPs plus per-sample callability**, not LD-pruned or imputed genotypes. For an existing VCF, matching indexed BAMs are also required.
- SNP-based tree reconstruction uses an ascertainment-corrected model. **Tajima's D on RADseq SNP-only datasets is ascertainment-sensitive** and should not be treated as an unbiased demographic estimate.
- Large chromosomes may require CSI rather than TBI indexes. Verify clam compatibility with your reference/indexing before using its results; this integration is not yet validated end-to-end.
- Apptainer and PBS paths in `run.sh` / `nextflow.config` are installation-specific; review them before use outside Hilbert.

## Troubleshooting

- **No RNA counts?** Verify `--mode rna`, and ensure the STAR index has gene annotation (`geneInfo.tab`) or pass `--gtf`. Inspect each `*.ReadsPerGene.out.tab` in the STAR task work directory.
- **No VCF?** For RNA, this is expected unless you explicitly set `--call_variants true`. For DNA, check `project.config` / `--call_variants`.

- **Changed script or parameters?** Rerun with `-resume`. Inspect `.command.err` under the failing `work/` task and `logs/nextflow.log` for errors.
- **Unexpected parameters?** Check the automatically loaded `project.config` (its path is printed at launch), additional `-c` files, and command-line `--...` overrides.
- **Missing containers?** Build required `.sif` files using `containers/build.sh` and ensure Apptainer can see the relevant shared mounts.
- **No output after filtering or LD pruning?** Inspect `QC/variants/` and consider whether filtering thresholds suit the sequencing depth and sample size.
- **Imputation with complete genotypes:** Missing calls are encoded as `9`. If none are present, `scripts/snmf_impute.R` skips sNMF and imputation, exports the unchanged genotypes in the usual LFMM format, and records `run=NA` and `imputation=skipped` in `imputed_parameters.txt`. Existing output filenames and sample order are preserved. Inputs containing `9` use the existing imputation procedure.

- **Reports finish later than calculations:** When `snmf` is selected, coloured
  reports wait for `SNMF_REPORT` even if PCA, PCoA, tree or clam calculations
  have already finished. Nextflow supplies all inputs through channels; no
  copying from publication directories or manual report launch is required.

---

**VISTA** — Variant Identification, Structure, Trees and Allelic diversity. Built with [Nextflow](https://www.nextflow.io/), PBS Pro and Apptainer.
