# Transcriptomic hourglass during wood formation

Analysis of transcriptomic similarity along the fusiform and ray lineages
within and between tree species.

## Setup

The analyses were performed using Snakemake, Slurm and Apptainer. The
container used for the hourglass analyses is:

```text
chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow
```

Before running the workflow, update the input paths in
[`config/config.json`](config/config.json) and the Slurm settings and
Apptainer bind paths in [`config/slurm/config.yaml`](config/slurm/config.yaml).
Check the input paths specified in the Rmd files as well.

The following input files are not included in this repository:

- Cell Ranger outputs specified in `samples[].results_old.10x`.
- Orthogroup table (`outputs/ortholog_info.csv`).
- Marker gene lists (`test/Hourglass/Consensus_cell_labelling_ptr/`) and
  protoplasting-induced genes (`test/protoplast_sensitive/dea_all.csv`).
- Qi's spatial transcriptomic data (`rawdata/Qi_spatial/stall_fin_cnameChecked.Rdata`).
- Visium and AspWood data (`rawdata/Quanzi_Visium/` and `rawdata/AspWood/`).
- Reference genomes, gene annotations and additional marker tables used in
  the cell-label validation and functional analyses.

## Analysis

The main analyses are organized in `notebooks/`:

| Notebook | Analysis |
| --- | --- |
| `Transfer_cell_label.Rmd` | Transfer cell labels between samples of the same species |
| `Validate_cell_labels.Rmd` | Compare cell-type expression profiles and marker gene expression |
| `Intra-species-hourglass.Rmd` | Test the hourglass model between fusiform and ray lineages |
| `Inter-species-hourglass.Rmd` | Test the hourglass model across species using single-copy orthogroups |
| `*-hourglass_protoplasting-excluded.Rmd` | Repeat the hourglass analyses after excluding protoplasting-induced genes |
| `Intra-species-hourglass_Qi.Rmd` | Test the hourglass model using Qi's spatial transcriptomic data |
| `Intra-species-summary.Rmd`, `Inter-species-summary.Rmd`, `Qi-hourglass-summary.Rmd` | Summarize the hourglass analyses across samples or sample pairs |
| `QC_summary.Rmd` | Summarize cell and spot counts, gene detection and lineage composition |
| `Spatial.Rmd` | Analyze transcriptomic divergence in Visium data |
| `Integrating_3_technologies.Rmd` | Integrate AspWood, Visium and scRNA-seq data |
| `Middle-stage-functional-analysis.Rmd` | Analyze genes associated with the middle developmental stage |

### Run the hourglass analyses

Run the following commands from the repository root on the configured
Slurm cluster.

```bash
# Dry run
snakemake --profile config/slurm -n summary

# Hourglass analyses and summary reports
snakemake --profile config/slurm summary

# Cell-label validation
snakemake --profile config/slurm validate_all

# Sample QC (requires existing cell-label files)
snakemake -s QC.smk --profile config/slurm report_sample_qc

# Plotting (requires existing analysis results)
snakemake -s Plotting.smk --profile config/slurm all_ppt
```

The hourglass parameters are specified in `Hourglass.smk` (10 pseudobulk
bins, 9,999 permutations and 1,000 bootstrap iterations). Notebooks not
included in the workflows can be run interactively after setting their
input and output paths.

## Output

| Directory | Contents |
| --- | --- |
| `outputs/Hourglass/` | Cell labels, sample-level and sample-pair analyses |
| `outputs/Hourglass-intra/` | Intra-species summary |
| `outputs/Hourglass-inter/` | Inter-species summary |
| `outputs/Hourglass-Qi/` | Summary of Qi's data |
| `outputs/QC_summary/` | Sample QC report and table |
| `outputs/Plotting/` | Figure SVGs and plotting data |
| `logs/` | Workflow logs |

The plotting workflow is independent of the hourglass workflow and uses
existing analysis results without rerunning permutation or bootstrap tests.
