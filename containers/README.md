# Apptainer images

The workflow uses seven `.sif` images. The original five (`qc`, `map_dna`, `map_rna`, `variants`, `r_qc`) remain unchanged. New: `popgen` (PLINK2, IQ-TREE2, PopLDdecay, VCFtools, LEA, GENPOFAD, R/Plotly) and `clam` (clam, mosdepth with D4 support).

From `containers/` on a machine with Apptainer build support:

```bash
./build.sh popgen
./build.sh clam
# Only if required: ./build.sh all
```

Copy `popgen.sif` and `clam.sif` to the pipeline's `containers/` directory on Hilbert. The build script runs `apptainer test` after each build. `popgen.def` installs `pofadinr` from GitHub during build; build requires network access. `clam.def` checks that mosdepth really supports `--d4`.

Check `nextflow.config` profile settings (`beforeScript`, `apptainer.runOptions` and bind mounts) for your cluster. Do not overwrite existing `.sif` images unless you want to rebuild them.
