# SeqNado — CLAUDE.md

## Project Overview

SeqNado is a modular **Snakemake-based bioinformatics toolkit** for analysing high-throughput sequencing data. It provides automated, reproducible workflows from raw FASTQ files to publication-ready results across multiple assay types.

## Supported Assays

| Assay | Code | Description |
|-------|------|-------------|
| ATAC-seq | `atac` | Chromatin accessibility — TSS enrichment, peak calling, TN5 shifting |
| ChIP-seq | `chip` | Protein–DNA interactions — spike-in normalisation, IP/input pairing |
| CUT&Tag | `cat` | Low-input chromatin profiling |
| RNA-seq | `rna` | Gene expression — DESeq2 DE, featureCounts/Salmon quantification |
| SNP Analysis | `snp` | Variant calling (BCFtools / DeepVariant) |
| Methylation | `meth` | TAPS/Bisulfite — Methyldackel integration |
| CRISPR Screens | `crispr` | Guide-level quantification, MAGeCK |
| Micro-Capture-C | `mcc` | 3D chromatin conformation |
| Multiomics | — | Integrated multi-assay processing in a single workflow |

## Repository Structure

```
SeqNado/
├── seqnado/
│   ├── cli/              # Typer-based CLI (app.py, commands/, snakemake_builder.py)
│   ├── config/           # Pydantic config models (core.py, configs.py, multiomics.py, mixins.py)
│   ├── workflow/         # Snakemake workflows
│   │   ├── Snakefile             # Main workflow
│   │   ├── Snakefile_multi       # Multiomics workflow
│   │   ├── Snakefile_genome      # Genome-building workflow
│   │   ├── rules/                # 24+ rule directories by function
│   │   ├── scripts/              # Python/shell rule scripts
│   │   ├── envs/profiles/        # Snakemake execution profiles
│   │   └── helpers/              # Workflow helper modules
│   ├── inputs/           # FastqCollection classes & validation
│   ├── outputs/          # SeqnadoOutputFactory — generates output file paths
│   ├── data/             # Config template (config_template.jinja), preset/genome data
│   ├── tools/            # Tool management & container strategies
│   ├── core.py           # Core enums: Assay, PeakCallingMethod, SpikeInMethod, etc.
│   └── utils.py          # Utilities
├── tests/
│   ├── unit/             # Fast, isolated unit tests
│   ├── cli/              # CLI tests
│   ├── integration/      # Multi-component tests
│   └── pipeline/         # End-to-end Snakemake tests
├── docs/                 # MkDocs documentation
├── containers/           # Container definitions (Singularity/Apptainer)
├── pyproject.toml        # Package metadata & dependencies
└── environment.yml       # Conda environment spec
```

## Key Technologies

- **Python 3.11+** — core implementation
- **Snakemake ≥9.12.0** — workflow orchestration
- **Pydantic 2** (exact pin in `pyproject.toml`) — config validation and data modelling
- **Typer** — CLI framework
- **Singularity/Apptainer** — container runtime (optional)
- **deepTools, Bowtie2, STAR, MACS2/3, SEACR, HOMER, LanceOtron, DESeq2, edgeR, Salmon, featureCounts, Samtools, Picard, Trim Galore** — integrated bioinformatics tools

## Configuration System

### Three layers of configuration

1. **Project config** (`seqnado config <assay>`) — YAML per project; tool selection, feature flags, output options. Validated via Pydantic models in `seqnado/config/`.
2. **Genome config** (`seqnado genomes`) — reference genomes, alignment indices, annotation files stored in `~/.config/seqnado/`.
3. **Execution profiles** (`~/.config/snakemake/profile_*/`) — presets, named by the initials of the profile directory:
   - `le` local, `ls` local+Singularity, `lc` local+Conda, `ld` Apptainer, inside Docker when Apptainer is absent
   - `ss` SLURM HPC, `a` AWS Batch, `t` test

### Pydantic config hierarchy

- `BaseAssayConfig` — shared features (bigwigs, heatmaps, spike-in flags)
- Assay-specific: `ATACAssayConfig`, `ChIPAssayConfig`, `RNAAssayConfig`, …
- Tool configs: `PeakCallingConfig`, `BigwigConfig`, `SpikeInConfig`, `RNAQuantificationConfig`
- Mixins in `mixins.py` for shared validation logic

## FASTQ Naming Convention

Files must follow strict naming patterns (parsed by `seqnado/inputs/`):

```
# ATAC / RNA-seq
sample-name-rep1_R1.fastq.gz
sample-name-rep1_R2.fastq.gz

# ChIP-seq / CUT&Tag (antibody vs input)
sample-name-rep1_Antibody_R1.fastq.gz
sample-name-rep1_Input_R1.fastq.gz
```

Parsed from the filename: sample name, read number and, for ChIP-seq / CUT&Tag, the antibody (`ip`: the last `_`-separated field) and whether it is a control. The replicate stays part of the sample name.

## CLI Commands

```bash
seqnado init                          # Set up genomes, containers, Snakemake profiles
seqnado config <assay>                # Generate project config YAML
seqnado design <assay> fastqs/*       # Auto-generate sample metadata from FASTQs
seqnado pipeline <assay> --preset le  # Run workflow (--preset ss for SLURM)
seqnado genomes {list,edit,build,fastqscreen}
seqnado download <metadata.tsv>       # Download from GEO/SRA
seqnado tools [TOOL]                  # Explore pipeline tools (--list, --category, --options, --citation)
```

## Testing

Framework: **pytest**

```bash
uv run pytest tests/unit/                      # Fast unit tests
uv run pytest tests/pipeline/ --run-pipeline   # End-to-end pipeline tests (skipped without the flag)
uv run pytest -m snakemake                     # Tests that invoke Snakemake via subprocess
```

Markers: `unit`, `integration`, `pipeline`, `snakemake`, `slow`, `requires_data`, `requires_apptainer`.

### Running pipeline tests on macOS (no Apptainer)

`requires_apptainer`-marked tests (e.g. `test_pipeline`) auto-skip when neither Apptainer/Singularity nor Docker with `--preset ld` is available (see `tests/conftest.py`). Apptainer doesn't run on macOS, so `seqnado pipeline` and `seqnado genomes build` with `--preset ld` re-run themselves in the launcher image (`containers/seqnado/Dockerfile`, dispatch and mounts in `seqnado/cli/docker_launcher.py`), and the tests go through that same entry point:

```bash
uv run pytest tests/pipeline/test_pipelines.py::test_pipeline \
  --run-pipeline --preset ld --assays chip --cores 2 -vv -s
```

Requires Docker Desktop (or another local Docker daemon) running. The `docker_image` fixture builds a wheel of the checkout into `seqnado:test`; set `SEQNADO_LAUNCHER_IMAGE` to test an existing image instead. `seqnado pipeline` and `seqnado genomes build` share the dispatch (`LauncherCommand` and `dispatch_to_launcher`); the genome-build test needs `--run-genome-tests` as well. The QuantNado and mcc-peaks images are amd64 only (`AMD64_ONLY_CONTAINERS` in `seqnado/containers.py`), so tests that create a dataset or call MCC peaks stop early on Apple Silicon.

The `ld` profile (`seqnado/workflow/envs/profiles/profile_local_docker/`) is the same as `ls` (Apptainer): Docker is only used to provide the Linux host that Apptainer runs on. The launcher needs `--device /dev/fuse`, the seccomp profile in `seqnado/data/seccomp/` (Docker's default plus `mount`, `setns`, `umount2`, `unshare`; see its NOTICE.md) and, in the image, Apptainer's underlay mode (Docker Desktop fails with `exec ... invalid argument` on an overlay over a FUSE-mounted SIF).

## Installation

```bash
# Recommended (Bioconda)
mamba create -n seqnado -c bioconda seqnado
mamba activate seqnado

# Alternative
pip install seqnado        # or: uv pip install seqnado

# Post-install setup
seqnado init
```

## Workflow Patterns & Conventions

- **Output paths**: `OUTPUT_DIR` defaults to `seqnado_output/{assay}`; files go in per-step directories beneath it, e.g. `OUTPUT_DIR/aligned/{sample}.bam`
- **Rule organisation**: rules are split by function — `alignment/`, `peaks/`, `quant/`, `normalization/`, `visualise/`, `multiomics/`, etc.
- **Resource scaling**: set `SCALE_RESOURCES` env variable
- **Sample grouping keys**: `normalisation_groups`, `consensus_groups`, `condition_groups`
- Input files are **symlinked** into the project directory to avoid duplication
- Rules get their software from a `container:` image, not a `conda:` env (no rule uses `conda:`). Most run in `SEQNADO_CORE` (SeqNado-built `seqnado-*` images are published under `ghcr.io/milne-group`); R and Quarto are only in `SEQNADO_R`, and MACS2/3, LanceOtron, MAGeCK, MEME and sra-tools each have their own image
- Images without an arm64 build are listed in `AMD64_ONLY_CONTAINERS` (`seqnado/containers.py`); an arm64 run that selects one fails before any job runs

## Best Practices

### Adding a new Snakemake rule

Every rule **must** include `log:`, `benchmark:`, and `message:` directives — this is enforced by the unit test `test_snakemake_rule_directives.py`. A minimal rule looks like:

```python
rule my_rule:
    input:  OUTPUT_DIR + "/aligned/{sample}.bam"
    output: OUTPUT_DIR + "/processed/{sample}.bed"
    params: options=CONFIG.third_party_tools.mytool.command_line_arguments
    threads: CONFIG.third_party_tools.mytool.threads
    resources:
        runtime=lambda wildcards, attempt: define_time_requested(initial_value=2, attempts=attempt, scale=SCALE_RESOURCES),
        mem=lambda wildcards, attempt: define_memory_requested(initial_value=4, attempts=attempt, scale=SCALE_RESOURCES),
    container: CONTAINERS.SEQNADO_CORE
    log:    OUTPUT_DIR + "/logs/my_rule/{sample}.log"
    benchmark: OUTPUT_DIR + "/.benchmark/my_rule/{sample}.tsv"
    message: "Running my_rule for {wildcards.sample}"
    shell: "mytool {params.options} {input} > {output} 2> {log}"
```

- Reference container images via `CONTAINERS.<NAME>` (from `seqnado/containers.py`), never a literal URI. Every image there must be pinned to a version tag or `@sha256:` digest — no `:latest` (Snakemake caches images by URI, so floating tags silently run stale containers). Enforced by `tests/unit/test_containers.py`. A `.smk` run standalone (e.g. `rules/geo/download.smk`) must import `from seqnado import containers as CONTAINERS` itself
- Place the rule file in the appropriate `rules/<category>/` directory
- Use `temp()` on intermediate outputs to save disk space
- Use `ruleorder:` when paired/single-end variants of a rule exist
- Import helpers from `seqnado/workflow/helpers/` rather than reimplementing them
- Use `CONFIG` and `OUTPUT_DIR` globals that are set in the Snakefile — do not hardcode paths

### Adding or modifying configuration

Config models live in `seqnado/config/`. Follow these patterns:

- Subclass `BaseAssayConfig` (or the relevant mixin) — do not create standalone Pydantic models for assay configs
- Use `BeforeValidator` with `none_str_to_none` to handle YAML `"none"` strings gracefully
- Use `field_validator(mode="before")` for normalisation/coercion; `model_validator(mode="after")` for cross-field logic
- Path validation should use `PathValidatorMixin.validate_path_exists()` with `skip_path_validation` context support, so tests can bypass filesystem checks
- Raise `UserFriendlyError` (not raw `ValueError`) for errors the user will see directly in the CLI
- Every new config field needs a corresponding test in `tests/unit/config/`

### Writing tests

- **Unit tests** go in `tests/unit/`, **CLI tests** in `tests/cli/`, **end-to-end** in `tests/pipeline/`
- Mark tests with the appropriate pytest marker: `@pytest.mark.unit`, `@pytest.mark.pipeline`, `@pytest.mark.snakemake`, etc.
- Use `tmp_path` (pytest fixture) for any tests that need to create temporary files — never hardcode `/tmp` paths
- Config tests should use `skip_path_validation=True` context where real index/genome files are unavailable:

  ```python
  model = MyConfig.model_validate(data, context={"skip_path_validation": True})
  ```

- Parametrize across assay types using `@pytest.mark.parametrize` rather than copy-pasting test bodies
- Pipeline tests invoke Snakemake via subprocess using helpers in `tests/pipeline/helpers/` — do not construct Snakemake commands by hand

### CLI commands

- CLI commands are Typer functions in `seqnado/cli/commands/`; register them in `cli/app.py`
- Use `rich` for console output — do not use bare `print()`
- Validate user-provided paths and sample sheets early (in the CLI layer via `data_validation.py`), not deep inside config models, so errors surface with helpful messages
- The `snakemake_builder.py` module constructs Snakemake invocations — add new execution flags there rather than in individual commands

### General Python conventions

- Type-annotate all function signatures; use `pathlib.Path` for file paths, not raw strings
- Enums for fixed vocabularies (assay types, methods, etc.) are defined in `seqnado/core.py` — add new values there and nowhere else
- Declare new top-level dependencies in `pyproject.toml`. `environment.yml`, `environment_minimal.yml` and `testing.yml` are generated from it by `.github/scripts/generate_environments.py`; do not edit them by hand
- Keep workflow scripts in `seqnado/workflow/scripts/` thin — move reusable logic into `seqnado/` Python modules that can be unit-tested independently of Snakemake

## Core Enums (`seqnado/core.py`)

| Enum | Values |
|------|--------|
| `Assay` | atac, chip, cat, rna, snp, meth, crispr, mcc, multiomics |
| `PeakCallingMethod` | MACS2, MACS3, SEACR, HOMER, LanceOtron, LanceOtron-MCC |
| `SpikeInMethod` | Orlando, WITH_INPUT, DESeq2, edgeR |
| `DataScalingTechnique` | PER_SAMPLE, PER_GROUP, SPIKEIN, RAW, MERGED |
| `GroupScalingMethod` | CPM, TMM, CSAW_BACKGROUND, MEDIAN_OF_RATIOS |
| `PileupMethod` | deeptools, HOMER, BAMNADO, METHYLDACKEL |


## Development and conventions

- Container images and how to update their dependencies: see [containers/README.md](containers/README.md).

- Seqnado only requires Python packages to run. Conda is only needed if users wants to run the Snakemake workflows locally without containers. We discourage this because it can lead to dependency conflicts and reproducibility issues, but it is supported for users who prefer it.

- For a quick development setup, recommend just creating a uv virtual environment and installing the package with `uv pip install -e .`.
- Run tests with `uv run pytest` to ensure the correct environment is used.
- To run pipeline tests (anything in `tests/pipeline/`), use `--run-pipeline` when invoking pytest.
- If having issues with `uv`, use `conda activate base` first to ensure the base conda environment is active.