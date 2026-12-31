[← Back to main page](index.md)

# Installation

SeqNado can be installed using either `mamba` or `pip`. Follow the steps below to set up the package:

## Prerequisites
Before installing SeqNado, ensure that you have the following tools installed on your system:

- **Mamba/Conda**: Required for managing environments and dependencies. Install Conda from [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or [Anaconda](https://www.anaconda.com/), and then install Mamba:
  ```bash
  conda install -n base -c conda-forge mamba
  ```

- **Pip**: Comes pre-installed with Python. Verify installation:
  ```bash
  pip --version
  ```

If these tools are not installed, follow the links provided to set them up before proceeding with SeqNado installation.

## Install from Bioconda
SeqNado is available on Bioconda. To install:
```bash
mamba install -c bioconda seqnado
```

## Install from PyPI
SeqNado is also available on PyPI. To install:
```bash
pip install seqnado
```

## SLURM clusters

Submitting jobs to SLURM (`--preset ss`) needs Snakemake's SLURM executor plugin. It is a separate package, so install it in the same environment as SeqNado:

```bash
# Installed SeqNado with pip
pip install "seqnado[slurm]"

# Installed SeqNado with mamba
mamba install -c conda-forge -c bioconda snakemake-executor-plugin-slurm
```

A new environment needs the plugin again, even if your Snakemake profile is unchanged.

## macOS

Apptainer does not run on macOS. With [Docker Desktop](https://docs.docker.com/desktop/setup/install/mac-install/) installed and running, `seqnado pipeline <assay> --preset ld` and `seqnado genomes build --preset ld` run in the SeqNado launcher image (`ghcr.io/milne-group/seqnado:<version>`), which holds SeqNado and Apptainer. The image for your SeqNado version is pulled on first use. See [Running on macOS](pipeline.md#running-on-macos) for what is shared with Docker and for the current limits.

## Initialize after install

Once installed, initialize SeqNado in your environment:

```bash
seqnado init
```

For all flags and details, see the CLI reference: [seqnado init](cli.md#cli-seqnado-init).

## Upgrading SeqNado

Upgrade with the same tool you installed with (e.g. `mamba update -c bioconda seqnado` or `pip install -U seqnado`).

Each SeqNado release pins the exact container images it was tested with, so the matching containers are downloaded automatically on the next pipeline run. If you are upgrading from an older release and the pipeline crashes, see [Troubleshooting: stale container images](troubleshooting.md#pipeline-crashes-after-updating-seqnado-stale-container-images).

---

**See Also:**

- [Initialisation Guide](initialisation.md) - Set up your SeqNado environment
- [Quick Start](quick_start.md) - Complete workflow example
- [Troubleshooting](troubleshooting.md) - Common installation issues
