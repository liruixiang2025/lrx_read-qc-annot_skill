---
name: read-qc-annot
description: Execute single-cell RNA-seq preprocessing and visualization with Python plus R. Use when Codex needs to load scRNA-seq datasets (10x mtx/10x h5/h5ad), run QC and marker-based annotation in Python, and then generate post-annotation UMAP cloud-style figures in R with parameterized text configs and isolated Linux environments per skill.
---

# Read QC Annot

## Overview

Run a reproducible Scanpy workflow for multi-sample merge -> read/QC/annotation, then run an R plotting workflow for final UMAP figures.
Control both Python and R behavior through plain-text parameter files.

## Required Inputs

- `input_path`: Dataset path. Prefer a directory containing multiple sample files (for example multiple `*.h5`) for merged analysis. Also support single `.h5`, `.h5ad`, or 10x mtx directory.
- `output_dir`: Directory for processed files and reports.
- `params_txt`: Python parameter file. Start from `references/read_qc_annot_params.txt`.
- `markers_tsv` (recommended): Literature marker table in TSV format. Start from `references/literature_marker_template.tsv`.
- `umap_plot_params_txt`: R plotting parameter file. Start from `references/umap_plot_params.txt`.

## Runtime Environment Declaration

- Always run this skill in the env declared by `runtime_env_prefix` inside:
  - `references/read_qc_annot_params.txt`
  - `references/umap_plot_params.txt`
- Current declared env: `<skill_root>/_runtime/skill-envs/read-qc-annot`
- Do not run this skill from a global/base environment.

## Run Workflow

1. For first use on a new machine/session, run `references/firstnote.txt` once.
2. Edit a parameter file:
   - Copy `references/read_qc_annot_params.txt` to a task-specific file.
   - Update merge controls, QC thresholds, and clustering parameters.
3. Prepare a marker file:
   - Copy `references/literature_marker_template.tsv`.
   - Add cell type and markers from the selected literature.
4. Execute Python read/QC/annotation in declared env:
```bash
bash scripts/run_read_qc_annot_in_env.sh \
  --input <input_path> \
  --output <output_dir> \
  --params <params_txt> \
  --markers <markers_tsv>
```
5. Generate publication-style UMAP plots in declared env:
```bash
bash scripts/run_plot_umap_in_env.sh \
  --params references/umap_plot_params.txt
```
6. Review outputs and iterate:
   - Check QC summary and annotation score distributions.
   - Tighten or relax thresholds in `params_txt`.
   - Adjust point size, palette, legend layout in `umap_plot_params_txt`.

## Script Behavior

1. Infer input mode and read either one sample or multiple samples.
2. When input is a directory with multiple files, merge samples into one AnnData (`sample_id` retained in metadata).
3. Compute QC metrics (`n_genes_by_counts`, `total_counts`, mitochondrial percent, hemoglobin percent).
4. Filter cells and genes with thresholds from `params_txt`.
5. Normalize, log-transform, select HVGs (optionally batch-aware), run PCA/neighbors/leiden/UMAP.
6. Score markers per cell type and assign `cell_type_annot` using best score plus minimum-score cutoff.
7. If low-confidence cells occur, reassign them by spatial neighborhood (UMAP-first) so final output contains no `Unknown` when `force_no_unknown=true`.
8. Export processed data and summaries.
9. If an output is saved as `.h5ad`, always save a companion `.rds` with the same base name in the same folder (for example `processed_annotated.h5ad` plus `processed_annotated.rds`).

## R Plotting Behavior

1. Reuse your existing cloud-style UMAP plotting logic from `references/original_umap_cloud_script.R`.
2. Support two input modes:
   - `python_csv`: consume `cell_metadata.csv` + `umap_coordinates.csv` from Python output.
   - `seurat_rds`: consume Seurat `.rds` directly and extract embeddings/metadata.
3. Generate:
   - Main map: `<prefix>_map.pdf/png`
   - Legend-only figure: `<prefix>_legend.pdf/png`
4. Auto-adjust point size by cell count (default):
   - Formula: `pt = clamp(auto_pt_ref_size * (auto_pt_ref_n / n_cells)^auto_pt_exponent * point_size_multiplier, auto_pt_min, auto_pt_max)`
   - Recommended defaults for 5k-50k cells:
     - 5k: ~0.63
     - 10k: ~0.46
     - 20k: ~0.34
     - 50k: ~0.22
5. Optional draw-order switch for readability:
   - `plot_minor_classes_on_top = true`: plot low-frequency clusters later so they appear on top.
6. Validate point-size behavior with synthetic shrink/expand:
```bash
Rscript scripts/benchmark_ptsize_5k_50k.R \
  --params references/umap_plot_params.txt
```
7. Resolve relative paths in `umap_plot_params.txt` against that params file location (avoid accidental writes to other drives).

## Marker File Format

- TSV with columns:
  - `cell_type`
  - `markers` (comma-separated genes), or one-gene-per-row with `gene`
- Keep gene symbols consistent with dataset naming.
- Use curated marker lists from the literature for the species and tissue.

## Outputs

- `processed_annotated.h5ad`: Processed AnnData with embeddings and annotation fields.
- `processed_annotated.rds`: Companion RDS object saved together with `processed_annotated.h5ad` using the same base name.
- `qc_summary.csv`: Before/after counts and thresholds used.
- `cell_metadata.csv`: Cell-level metadata including QC metrics and `cell_type_annot`.
- `marker_scores.csv`: Per-cell marker scores used for annotation.
- `used_params.txt`: Resolved parameter values for reproducibility.
- `marker_coverage.csv`: Number of valid marker genes per cell type found in dataset.
- `sample_qc_summary.csv`: Per-sample cell counts before and after QC (for merged runs).
- `annotation_reassigned_from_unknown` (in metadata/scores): Whether a cell was low-confidence then spatially reassigned.
- With `force_no_unknown=true`, final `cell_type_annot` should not contain `Unknown`.
- `umap_coordinates.csv`: UMAP coordinates exported for R plotting.
- `<prefix>_map.pdf/png`: Main UMAP figure from R script.
- `<prefix>_legend.pdf/png`: Legend figure from R script.
- `<prefix>_plot_meta.txt`: Plot metadata including `n_cells`, actual `point_size_used`, and `plot_minor_classes_on_top`.
- `ptsize_benchmark/`: 5k-50k benchmark panel and recommendation CSV (when benchmark script is run).

## Parameters

Tune parameters in `references/read_qc_annot_params.txt`.
Adjust at minimum:
- runtime env (`runtime_mamba_root_prefix`, `runtime_conda_pkgs_dirs`, `runtime_env_prefix`, `runtime_r_libs_user`)
- merge controls (`input_file_pattern`, `merge_samples`, `merge_join`, `sample_id_from_filename`)
- QC thresholds (`min_genes`, `max_genes`, `max_mito_pct`, `max_hb_pct`)
- Clustering (`n_pcs`, `n_neighbors`, `leiden_resolution`, `hvg_batch_key`)
- Annotation controls (`annotation_min_score`, `force_no_unknown`, `unknown_label` as temporary internal tag, `unknown_reassign_method`, `unknown_reassign_k`, `unknown_reassign_pca_dims`, `unknown_reassign_weighted`)

Tune plotting parameters in `references/umap_plot_params.txt`.
Adjust at minimum:
- runtime env (`runtime_mamba_root_prefix`, `runtime_conda_pkgs_dirs`, `runtime_env_prefix`, `runtime_r_libs_user`)
- input source (`input_mode`, `metadata_csv`, `umap_csv`, `seurat_rds_path`)
- cluster column (`cluster_col`)
- point and legend style (`point_size_mode`, `point_size`, `point_size_multiplier`, `auto_pt_*`, `plot_minor_classes_on_top`, `point_alpha`, `legend_ncol`)
- output format and size (`output_format`, `plot_width`, `plot_height`, `dpi`)

Tune Linux environment paths in `references/linux_env_params.txt`.
Adjust at minimum:
- `mamba_root_prefix`
- `conda_pkgs_dirs`
- `env_prefix`
- `r_libs_user`

## Dependencies

- Python packages: `scanpy`, `python-igraph`, `leidenalg`, `anndata`, `pandas`, `numpy`, `scipy`.
- R packages (plot): `ggplot2`, `cowplot`, `patchwork` (benchmark script).
- Optional R packages for Seurat mode: `Seurat`.
- Create isolated Linux env per skill:
```bash
bash scripts/setup_linux_env.sh --params references/linux_env_params.txt

export MAMBA_ROOT_PREFIX=<skill_root>/_runtime/micromamba-root
export CONDA_PKGS_DIRS=<skill_root>/_runtime/micromamba-pkgs
export R_LIBS_USER=<skill_root>/_runtime/skill-envs/read-qc-annot-rlibs
<skill_root>/_runtime/tools/bin/micromamba activate -p <skill_root>/_runtime/skill-envs/read-qc-annot
```

## Resource Files

- `scripts/run_read_qc_annot.py`: Main executable pipeline.
- `scripts/run_read_qc_annot_in_env.sh`: Run Python pipeline using env declared in params txt.
- `scripts/plot_umap_cloud.R`: UMAP cloud plotting script for post-annotation figures.
- `scripts/benchmark_ptsize_5k_50k.R`: Shrink/expand to 5k-50k cells and render point-size benchmark panels.
- `scripts/run_plot_umap_in_env.sh`: Run R plotting using env declared in params txt.
- `scripts/setup_linux_env.sh`: Build an isolated Linux env under the skill runtime directory for this skill.
- `scripts/install_r_packages.R`: Install missing R packages into skill-specific library.
- `references/read_qc_annot_params.txt`: Main editable parameter template.
- `references/umap_plot_params.txt`: Main editable R plotting parameter template.
- `references/linux_env_params.txt`: Linux env path/package config (per skill isolation).
- `references/firstnote.txt`: First-use preparation checklist and commands.
- `references/environment-linux.yml`: Conda/micromamba base env spec.
- `references/r_packages.txt`: R package list for setup script.
- `references/original_umap_cloud_script.R`: Your original R script preserved in skill.
- `references/literature_marker_template.tsv`: Marker table template.
