#!/usr/bin/env bash
set -euo pipefail

# Builds one or all images, directly beside their definition files.
# Usage: ./build.sh [qc|map_dna|map_rna|variants|r_qc|popgen|clam|all]
cd "$(dirname "${BASH_SOURCE[0]}")"

# Initialize conda if available and apptainer not on PATH
if ! command -v apptainer >/dev/null 2>&1; then
    # Try to find and source conda
    for conda_init in "$HOME/miniforge3/etc/profile.d/conda.sh" "$HOME/miniconda3/etc/profile.d/conda.sh" "$HOME/.miniforge3/etc/profile.d/conda.sh"; do
        if [ -f "$conda_init" ]; then
            source "$conda_init"
            break
        fi
    done
    # Activate apptainer environment if it exists
    if conda env list 2>/dev/null | grep -q 'apptainer\s'; then
        conda activate apptainer
    fi
fi

command -v apptainer >/dev/null || { echo 'ERROR: apptainer not on PATH (try activating conda apptainer env first)' >&2; exit 1; }

selection="${1:-all}"
case "$selection" in
  all) images=(qc map_dna map_rna variants r_qc popgen clam) ;;
  qc|map_dna|map_rna|variants|r_qc|popgen|clam) images=("$selection") ;;
  *) echo 'Usage: build.sh [qc|map_dna|map_rna|variants|r_qc|popgen|clam|all]' >&2; exit 2 ;;
esac

for name in "${images[@]}"; do
  echo "Building ${name}.sif ..."
  # On a cluster without user namespaces, build on a machine with Apptainer
  # fakeroot support (or root) and copy the resulting .sif to this directory.
  apptainer build --force "${name}.sif" "${name}.def"
done

# Smoke tests (the %test sections also run during build).
for name in "${images[@]}"; do
  echo "Checking ${name}.sif ..."
  apptainer test "${name}.sif"
done
