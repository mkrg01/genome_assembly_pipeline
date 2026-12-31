# genome_assembly_pipeline

[![Tests](https://github.com/mkrg01/genome_assembly_pipeline/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/mkrg01/genome_assembly_pipeline/actions/workflows/ci.yml?query=branch%3Amain+event%3Apush)
[![Version](https://img.shields.io/github/v/tag/mkrg01/genome_assembly_pipeline?label=Version&sort=semver)](https://github.com/mkrg01/genome_assembly_pipeline/tags)
[![Snakemake](https://img.shields.io/badge/Snakemake-%E2%89%A59.0.0-039475)](https://snakemake.github.io)
[![License](https://img.shields.io/github/license/mkrg01/genome_assembly_pipeline?label=License)](LICENSE)
[![Last commit](https://img.shields.io/github/last-commit/mkrg01/genome_assembly_pipeline/main?label=Last%20commit&color=64748b)](https://github.com/mkrg01/genome_assembly_pipeline/commits/main/)

![Workflow from PacBio HiFi reads or an existing assembly to gene prediction and genome plots, with a separate HiFi branch for organelle assembly and annotation.](docs/workflow-overview.svg)

An integrated pipeline for eukaryotic genome assembly and gene annotation. Assembly requires PacBio HiFi reads; ultra-long Oxford Nanopore (ONT) and paired-end Hi-C reads are optional. Gene prediction uses local paired-end RNA-seq or public SRA data.

See [this page](docs/output_directory_structure.md) for details on the expected outputs.

## Requirements

Before running the workflow, make sure the following software is installed:

- [Snakemake ≥ 9.0.0](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html)
- [Apptainer (Singularity)](https://apptainer.org/docs/admin/main/installation.html)

## Getting Started

Follow the steps below to set up and run the workflow:

### 1. Clone the Repository

Clone this repository to your local machine:

```
git clone https://github.com/mkrg01/genome_assembly_pipeline.git
cd genome_assembly_pipeline
```

### 2. Prepare Input Files and Configure Settings

Prepare input files and edit `config/config.yml` following the [configuration guide](config/README.md).

### 3. Execute the Workflow

Run the workflow from the repository root directory. Replace `/path/to/repo` with the actual path to your local repository:

```
cd /path/to/repo
snakemake --sdm conda apptainer --singularity-args "--bind $(pwd)" --cores 64 all
```

Use `preflight` in place of `all` to check inputs before analysis. It reads the full sequencing files. See [outputs](docs/output_directory_structure.md) for results.

> [!NOTE]
> Adjust the `--cores` value based on your available computational resources.

> [!TIP]
> You can run the pipeline in a stepwise manner. Replace `all` with one of the commands below.
>
> 1. `assembly_all`: Runs rules up to the generation of the Hifiasm assembly and its associated metrics.
> 2. `remove_organelle_all`: Runs rules up to the organelle removal step and its associated metrics.
> 3. `remove_contamination_all`: Runs rules up to the contamination removal step by FCS and its associated metrics.
> 4. `purge_dups_all`: Runs rules up to haplotig removal by purge_dups and its associated metrics when enabled.
> 5. `longstitch_all`: Runs rules up to LongStitch correction/scaffolding.
> 6. `scaffold_all`: Runs rules up to YaHS Hi-C scaffolding plus Juicebox-ready contact maps when Hi-C reads are configured.
> 7. `renamed_all`: Runs rules up to assembly renaming by decreasing sequence length and its associated metrics.
> 8. `softmask_all`: Runs rules up to softmasking by RepeatMasker.
> 9. `gene_prediction_all`: Runs rules up to gene prediction and its associated metrics.
> 10. `gene_synteny_all`: Builds annotation-based self-synteny blocks and gene-order/Mb plots for each selected assembly.
> 11. `circos_plot_all`: Runs rules up to the Circos plot for the main genome analysis path.
> 12. `organelle_annotation_all`: Runs rules up to organelle annotation, circular maps, and organelle release files.
>
> You do not need to start from step 1 — for example, if you run `remove_contamination_all` first, the rules related to `assembly_all` and `remove_organelle_all` will be executed automatically.

Run `self_dotplot_all` to draw the 10, 25, and 50 kb DNA self-dotplots individually and side by side in a 7.2-inch-wide PDF.

For manual organelle curation, copy the final `.gbk` outside `results/`, set [`curated_annotations`](config/README.md#organelle-annotation), and rerun `organelle_annotation_all`.

## Annotating an External Assembly

To annotate an existing genome assembly, set `external_assembly` in `config/config.yml` and run:

```
snakemake --sdm conda apptainer --singularity-args "--bind $(pwd)" --cores 64 -s workflow/Snakefile.annotation all
```

## How to cite

See [tool citations](CITATIONS.md) or `results/provenance/citations.md` for your run.
The workflow also writes software versions to `results/provenance/software_versions.tsv`.

## License

The original workflow, scripts, and documentation in this repository are licensed under the [MIT License](LICENSE).
