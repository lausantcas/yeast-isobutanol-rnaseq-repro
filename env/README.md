# Reproducible Software Environments (`conda`)

This repository uses [Conda](https://docs.conda.io/) to manage the software for each pipeline. With Conda installed, open a Bash terminal in the repository root (`yeast-isobutanol-rnaseq-repro/`) and follow the section for your chosen pipeline.

### Restoring & Using the Paper Pipeline Environments

1. Create one environment for each of the seven YML files in `env/paper_pipeline/`. The `-n` option uses the filename as the environment name in place of the original HPC path.

   ```bash
   for file in env/paper_pipeline/*.yml; do
       conda env create -n "$(basename "$file" .yml)" -f "$file"
   done
   ```

2. Check that all seven environments are listed.

   ```bash
   conda env list
   ```

3. Activate the environment for the step you want to run. For example, for quality control, run

   ```bash
   conda activate qc
   ```

   Replace `qc` with `tophat`, `samtools`, `rseqc`, `picard`, `cufflinks` or `pass2` as needed.

### Restoring & Using the Modern Pipeline Environment

1. Create the single environment defined in `env/modern_environment.yml`.

   ```bash
   conda env create -f env/modern_environment.yml
   ```

2. Activate the environment and check the installed packages.

   ```bash
   conda activate emtab8175
   conda list
   ```

3. Run the scripts in `scripts/modern_pipeline/` with this environment active.

For either pipeline, run `conda deactivate` when you finish.
