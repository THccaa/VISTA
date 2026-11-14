# VISTA

**Variant Identification, Structure, Trees and Allelic diversity**  
*A modular Nextflow pipeline for Illumina read processing, variant discovery and population genomics.*

VISTA processes paired-end DNA- or RNA-seq reads through quality control, alignment, joint SNP calling, filtering and LD pruning, then runs whichever downstream analyses you select. It can also start directly from an existing VCF. Tasks are submitted to PBS Pro and run in Apptainer containers.

> **Development status:** The original read-processing/variant-calling workflow was tested on HHU Hilbert. The population-genomic extensions are implemented but have **not** yet been validated end-to-end on Hilbert; test them with a small dataset before production use.

## Features

- **One entry point:** `run.sh`, invoked from each analysis directory.
- **Core workflow:** FastQC → fastp → BWA-MEM2 (DNA) or STAR (RNA) → mapping QC → joint bcftools SNP calling → genotype/site filtering → PLINK2 LD pruning.
- **Optional analyses:** PCA, GENPOFAD PCoA, sNMF (automatic alpha tuning), IQ-TREE2 phylogeny, clam diversity/differentiation (π, FST, dXY, heterozygosity), FIS, LD decay, Tajima's D and sNMF-based imputation.
- **QC deliverables:** MultiQC and PDF + interactive HTML summaries, including per-chromosome SNP counts before/after LD pruning.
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

For RNA-seq, use `--mode rna --star_index /absolute/path/STAR_index` with the corresponding reference.

### 3. Request optional analyses

```bash
"$vista/run.sh" -profile apptainer \
    --mode dna --reference /absolute/path/reference.fasta.gz \
    --analyses 'pca,pcoa,snmf,tree,pi,fst,dxy,het' -resume
```

The basic steps are always executed for read-based input, regardless of which optional analyses are listed. Successfully cached tasks are reused with `-resume`.

### 4. Start from an existing VCF (no read processing)

```bash
"$vista/run.sh" -profile apptainer \
    --vcf /absolute/path/calls.filtered.vcf.gz \
    --analyses 'pca,pcoa,snmf,tree'
```

The input must be a bgzipped, indexed VCF (`.csi` or `.tbi`), with sample IDs matching `metadata.csv`. VISTA still runs LD pruning and variant QC. For **clam** analyses in this mode, supply `--bam_dir /absolute/path/bams` (containing indexed `sample.bam` files).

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
    clam_min_dp = 5
}
```

The launcher automatically loads `./project.config` when it exists; no additional command-line option is needed. You can also supply another config explicitly, e.g. `-c /path/to/extra.config`, or override individual values with `--min_dp 5`.

**Precedence, lowest to highest:** installed `nextflow.config` → auto-loaded `project.config` → additional `-c` config(s) → command-line `--parameter` values. Relative `metadata`/`outdir` settings use the analysis directory. Full parameter explanations, units and default values are in [`nextflow.config`](nextflow.config). Nextflow configuration precedence: [Seqera documentation](https://docs.seqera.io/nextflow/config/).

The template also shows how to override a specific process's CPU/memory/time settings if a dataset needs more resources.

## Available analyses

| Select with `--analyses` | Input | Method / output |
|---|---|---|
| `basic` (default) | FASTQ pairs | QC, alignment, joint SNP calling, filtering, LD pruning |
| `pca` | LD-pruned VCF | PLINK2 principal components; tables, PDF, HTML |
| `pcoa` | LD-pruned VCF | GENPOFAD distances + Lingoes-corrected PCoA; PDF/HTML |
| `snmf` | LD-pruned VCF | LEA; optimize alpha by cross-entropy, run K range, export Q matrices and plots |
| `tree` | LD-pruned VCF | IQ-TREE2 SNP tree (`GTR+ASC`), ultrafast bootstrap |
| `pi,fst,dxy,het` | Full filtered VCF + BAM-derived callable sites | clam; selecting any one requests the combined clam calculation |
| `fis` | Full filtered VCF + populations | Within-population heterozygosity/inbreeding statistics |
| `ld_decay` | Full filtered VCF | PopLDdecay |
| `tajima` | Full filtered VCF | Windowed Tajima's D (VCFtools; caveat below) |
| `impute` | Full filtered or LD-pruned VCF | LEA/sNMF imputation; LFMM genotype matrix, not an imputed VCF |

Useful controls include `prune_maf`, `prune_geno`, `prune_window`, `prune_step`, `prune_r2`, `pca_components`, `snmf_alpha`, `snmf_kmin`, `snmf_kmax`, `snmf_reps`, `impute_dataset`, `impute_k`, `clam_min_dp`, `clam_max_dp` and `clam_window`. See the annotated config rather than relying on fixed settings across projects.

## Outputs

Outputs are published within the analysis directory:

```text
my_analysis/
├── metadata.csv
├── project.config                 # optional; local analysis settings
├── raw_reads/                     # user-supplied, not created by VISTA
├── reads_filtered/
├── reads_mapped/                  # BAM and CSI indexes
├── variants/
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

Individual subdirectories appear only when their corresponding workflow steps are run. `-resume` needs the existing `work/` directory and `.nextflow/` state; do not delete these between incremental runs.

## Assumptions and limitations

- The current bcftools workflow calls **diploid genotypes** (`--ploidy 2`). It can be used with separately mapped/called tetraploid subgenomes represented as diploid loci, but it is not a general polyploid variant caller.
- The reference must have an `.fai` and the appropriate BWA-MEM2/STAR indexes; sequences named `chr*` must occur **before contigs** in the FASTA index, as the caller partitions chromosomes and contigs separately.
- Diversity statistics (π, FST, dXY and clam heterozygosity) use **full filtered SNPs plus per-sample callability**, not LD-pruned or imputed genotypes. For an existing VCF, matching indexed BAMs are also required.
- SNP-based tree reconstruction uses an ascertainment-corrected model. **Tajima's D on RADseq SNP-only datasets is ascertainment-sensitive** and should not be treated as an unbiased demographic estimate.
- Large chromosomes may require CSI rather than TBI indexes. Verify clam compatibility with your reference/indexing before using its results; this integration is not yet validated end-to-end.
- Apptainer and PBS paths in `run.sh` / `nextflow.config` are installation-specific; review them before use outside Hilbert.

## Troubleshooting

- **Changed script or parameters?** Rerun with `-resume`. Inspect `.command.err` under the failing `work/` task and `logs/nextflow.log` for errors.
- **Unexpected parameters?** Check the automatically loaded `project.config` (its path is printed at launch), additional `-c` files, and command-line `--...` overrides.
- **Missing containers?** Build required `.sif` files using `containers/build.sh` and ensure Apptainer can see the relevant shared mounts.
- **No output after filtering or LD pruning?** Inspect `QC/variants/` and consider whether filtering thresholds suit the sequencing depth and sample size.

---

**VISTA** — Variant Identification, Structure, Trees and Allelic diversity. Built with [Nextflow](https://www.nextflow.io/), PBS Pro and Apptainer.
