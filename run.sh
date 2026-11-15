#!/usr/bin/env bash

module load Java/20.0.2
source "/gpfs/project/projects/PlantGen/timo/software/miniforge3/etc/profile.d/conda.sh"
conda activate apptainer

set -euo pipefail
export NXF_DISABLE_CHECK_LATEST=true

# Invoke this file from the ANALYSIS directory, not the pipeline directory.
# Example: /path/to/vista/run.sh -profile apptainer --mode dna --reference /path/ref.fasta.gz
pipeline_dir="$(cd -- "$(dirname -- "$0")" && pwd -P)"
analysis_dir="$PWD"

if [[ "$analysis_dir" == "$pipeline_dir" ]]; then
    echo "ERROR: Run the pipeline from your analysis directory, not the installation directory." >&2
    exit 1
fi

mkdir -p "$analysis_dir/logs"

# Per-analysis configuration: optional project.config beside metadata.csv.
# The -c option merges this file over VISTA's defaults; command-line params
# take precedence. Additional user-supplied -c files are applied afterward.
config_args=()
if [[ -f "$analysis_dir/project.config" ]]; then
    config_args=(-c "$analysis_dir/project.config")
    echo "VISTA: loading $analysis_dir/project.config" >&2
fi

# Do not force --metadata or --outdir on the CLI: that would override the
# corresponding settings in project.config. Defaults are relative to launchDir.
nextflow -log "$analysis_dir/logs/nextflow.log" run "$pipeline_dir" \
    -work-dir "$analysis_dir/work" \
    "${config_args[@]}" \
    "$@"
