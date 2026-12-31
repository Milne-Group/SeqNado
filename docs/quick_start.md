[← Back to main page](index.md)

# Quick Start

Get started with SeqNado in just a few steps.

!!! tip
    For a complete reference of all CLI commands and options, see the [CLI Reference](cli.md). This page provides detailed examples and common workflows.

SeqNado can be run for any of the following assay types, as well as in multiomics mode:

- ATAC-seq: `atac`
- ChIP-seq: `chip`
- CRISPR analysis: `crispr`
- CUT&Tag: `cat`
- MCC: `mcc`
- Methylation: `meth`
- RNA-seq: `rna`
- SNP analysis: `snp`

## Example Workflow
### 1. Install SeqNado

The fastest method to install SeqNado is from bioconda via mamba.

```bash
mamba create -n seqnado -c bioconda seqnado
mamba activate seqnado
```

Running on a SLURM cluster? Also install the [SLURM executor plugin](installation.md#slurm-clusters).

### 2. Initialise SeqNado

The `seqnado init` command initializes the SeqNado user environment. This step ensures that the necessary configuration files and dependencies are set up for the package to function correctly.

#### Usage
```bash
seqnado init [OPTIONS]
```

#### Options
- `--preset, --no-preset`: Use packaged preset genomes instead of the editable template (default: disabled).
- `--dry-run, --no-dry-run`: Show actions without writing files or running scripts (default: disabled).
- `--verbose, -v`: Increase logging verbosity.

#### Actions Performed
- Logs the current Conda environment if active (optional).
- Runs the packaged Apptainer/Singularity initialization if `apptainer` is available on the system PATH.
- Ensures the `~/.config/seqnado/genome_config.json` file exists, either as a template or using a preset.

#### Example
Initialize SeqNado with default settings:
```bash
seqnado init
```

For more details, see [seqnado init](cli.md#cli-seqnado-init).

### 3. Set up genome references for SeqNado

The `seqnado genomes` command manages genome configurations, including listing, editing, building, or generating `fastq-screen` configurations.

#### Usage
```bash
seqnado genomes COMMAND [OPTIONS]
```

#### Commands
- **list** `[ASSAY]`: List available genome configurations (default assay: `atac`).
- **edit**: Edit the genome configuration file in your `$EDITOR`.
- **build**: Build a new genome from UCSC (downloads FASTA/GTF and builds indices).
- **fastqscreen**: Generate a `fastq-screen` configuration file.

#### Main Options

**For `build` command:**
- `--name, -n`: Genome name(s), comma-separated for multiple (e.g., `hg38` or `hg38,mm39,dm6`) **[required]**
- `--outdir, -o`: Output directory for genome builds (default: `genome_build`).
- `--spikein, -sp`: Spike-in genome name for composite builds (e.g., `mm39`).
- `--cores, -c`: Number of Snakemake cores (default: 4).
- `--dry-run`: Preview without executing.

**For `fastqscreen` command:**
- `--screen, -s`: Output path for `fastq-screen` config (default: `~/.config/seqnado/fastq_screen.conf`).
- `--threads, -t`: Number of threads for Bowtie2 (default: 8).
- `--no-contaminants`: Exclude contaminant databases.
- `--contaminant-path`: Path to contaminant reference files.

**Global options:**
- `--verbose, -v`: Increase logging verbosity.

#### Examples

Build a single genome:
```bash
seqnado genomes build --name hg38 --outdir /path/to/output
```

Build multiple genomes:
```bash
seqnado genomes build --name hg38,mm39,dm6 --outdir /path/to/output
```

List configured genomes for ATAC-seq:
```bash
seqnado genomes list atac
```

Edit genome configuration:
```bash
seqnado genomes edit
```

For more details, see [seqnado genomes](cli.md#cli-seqnado-genomes).

### 4. Configure a SeqNado run

The `seqnado config` command builds a workflow configuration YAML for the selected assay. If no assay is provided, the command operates in multiomics mode.

#### Usage
```bash
seqnado config [OPTIONS] [ASSAY]
```

#### Arguments
- **ASSAY**: Assay type. Options include `rna`, `atac`, `snp`, `chip`, `cat`, `meth`, `mcc`, `crispr`. If omitted, multiomics mode is used.

#### Options
- `--make-dirs, --no-make-dirs`: Create or skip creating the output project directory or FASTQ subdirectory (default: create).
- `--render-options, --no-render-options`: Render all options, even if not used by the workflow (default: disabled).
- `--output, -o`: Specify the explicit path for the rendered configuration file.
- `--interactive, --no-interactive`: Enable or disable interactive prompts for configuration values (default: enabled).
- `--verbose, -v`: Increase logging verbosity.

#### Example
Generate a configuration file:
```bash
seqnado config atac
```

You can edit the generated YAML file to customize the workflow for your specific needs.

For more details, see [seqnado config](cli.md#cli-seqnado-config).

### 5. Download fastq files from GEO/SRA

The `seqnado download` command downloads FASTQ files from GEO/SRA using a metadata TSV file and optionally generates a design file for downstream analysis.

#### Usage
```bash
seqnado download [OPTIONS] METADATA_TSV
```

#### Arguments
- **METADATA_TSV**: Path to TSV file from GEO/ENA with run information. Must contain columns: `run_accession`, `sample_title`, `library_name`, and `library_layout`.

#### Options
- `--outdir, -o`: Output directory for downloaded FASTQ files (default: `fastqs`).
- `--assay, -a`: Assay type for generating design file after download. If not provided, only downloads FASTQs.
- `--design-output, -d`: Output path for design CSV (default: `metadata_{assay}.csv` in outdir).
- `--cores, -c`: Number of parallel download jobs (default: 4).
- `--preset`: Snakemake job profile preset for downloads (default: `le`).
- `--dry-run, -n`: Show what would be downloaded without downloading.
- `--verbose, -v`: Increase logging verbosity.

#### Example
Download FASTQ files and generate an RNA-seq design file:
```bash
seqnado download filereport_read_run_PRJNA1234567.tsv --outdir geo_data --assay rna -c 8
```

!!! info
    The TSV file is typically downloaded from the [ENA Browser](https://www.ebi.ac.uk/ena/browser/). Required columns are:
    
    - `run_accession`: SRA run ID (e.g., SRR123456)
    - `sample_title`: Sample name
    - `library_name`: GSM identifier or library name
    - `library_layout`: Must be `PAIRED` or `SINGLE` to correctly format output files

For more details, see [GEO/SRA Download Guide](geo_download.md).

### 6. Generate experiment design

The `seqnado design` command generates a metadata design CSV from FASTQ files for a specific assay. If no assay is provided, the command operates in multiomics mode. The generated CSV outlines the structure of the experiment, including sample names, conditions, and other relevant metadata.

#### Usage
```bash
seqnado design [OPTIONS] [ASSAY] [FASTQ ...]
```

#### Arguments
- **ASSAY**: Assay type. Options include `rna`, `atac`, `snp`, `chip`, `cat`, `meth`, `mcc`, `crispr`. If omitted, multiomics mode is used.
- **FASTQ**: One or more FASTQ files to include in the design.

#### Options
- `--output, -o`: Specify the output CSV filename (default: `metadata_{assay}.csv`).
- `--group-by`: Group samples by a regular expression or a column.
- `--auto-discover`: Automatically search common folders for FASTQ files if none are provided (default: enabled).
- `--interactive`: Interactively add missing columns using schema defaults (default: enabled).
- `--accept-all-defaults`: Non-interactive mode; auto-add only columns with schema defaults.
- `--verbose, -v`: Increase logging verbosity.

#### Example
Generate a design CSV for ATAC-seq:
```bash
seqnado design atac
```

The generated CSV can be reviewed and edited to ensure all experimental details are correctly specified.

For more details, see [seqnado design](cli.md#cli-seqnado-design).

### 7. Run SeqNado pipeline

The `seqnado pipeline` command runs the data processing pipeline for the specified assay. It uses Snakemake under the hood to manage the workflow.

#### Usage
```bash
seqnado pipeline [OPTIONS] [ASSAY]
```

#### Arguments
- **ASSAY**: Assay type. Required for single-assay workflows, optional for multiomics mode.

#### Options
- `--configfile`: Path to a SeqNado configuration YAML file (default: `config_<ASSAY>.yaml`).
- `--preset`: Snakemake job profile preset. Options include:

| Preset | Profile                | Description |
|--------|------------------------|-------------|
| `le`   | `local_environment`    | Local execution, no containers (default) |
| `ls`   | `local_singularity`    | Local execution with Apptainer/Singularity |
| `lc`   | `local_conda`          | Local execution, no containers; tools must be in your active Conda environment |
| `ld`   | `local_docker`         | Local execution with Conda + Docker |
| `ss`   | `slurm_singularity`    | SLURM cluster with Apptainer |
| `t`    | Test                   | For testing and development |

- `--clean-symlinks, --no-clean-symlinks`: Remove symlinks created by previous runs (default: disabled).
- `--scale-resources, -s`: Scale memory and time resources (default: 1.0).
- `--verbose, -v`: Increase logging verbosity.
- `--queue, -q`: Specify the SLURM queue/partition for the `ss` preset (default: `short`).
- `--print-cmd`: Print the Snakemake command before running it.

#### Examples
Run the pipeline locally for ATAC-seq:
```bash
seqnado pipeline atac --preset le
```

Run on an HPC cluster with SLURM and increased resources:
```bash
seqnado pipeline atac --preset ss --queue short --scale-resources 1.5
```

For more details, see [seqnado pipeline](cli.md#cli-seqnado-pipeline) or the [HPC Clusters](cluster_config.md) guide for cluster-specific configuration.
