"""Common helper functions used across workflow rules."""

import argparse
import math
import re
import shlex
from collections.abc import Iterable
from typing import Dict, List, Union

from seqnado import DataScalingTechnique
from seqnado.config.third_party_tools import CommandLineArguments


def names_to_constraint(names: Iterable[str]) -> str:
    """
    Build a Snakemake wildcard constraint that matches exactly the given names.

    With no names the result matches nothing. A bare ``"|".join([])`` would be
    an empty string, which Snakemake treats as *unconstrained*: the rule then
    claims files that belong to other rules.
    """
    return "|".join(re.escape(name) for name in sorted(set(names))) or "(?!)"


def define_memory_requested(
    attempts: int = 1, initial_value: int = 1, scale: float = 1
) -> str:
    """
    Define the memory requested for the job,
    returns a string like "4GB", a unit documented by Snakemake.
    """
    mem_value = int(initial_value) * 2 ** (int(attempts) - 1)
    mem_value = int(mem_value * float(scale))
    return f"{mem_value}GB"


BYTES_PER_MB = 1000**2
BYTES_PER_MIB = 1024**2
BYTES_PER_GB = 1000**3

# samtools sort uses its default when the config does not set -m
SAMTOOLS_SORT_DEFAULT_MEMORY = "768M"
SAMTOOLS_SORT_MEMORY_FRACTION = 0.8  # leave headroom for samtools itself
SAMTOOLS_SUFFIXES = {"": 1, "K": 1024, "M": 1024**2, "G": 1024**3}


def format_memory_mib(mem_mb: int) -> str:
    """
    Convert Snakemake memory (decimal MB) to a tool memory string.

    Java and samtools both interpret the "M" suffix as MiB.
    """
    return f"{mem_mb * BYTES_PER_MB // BYTES_PER_MIB}M"


def _parse_samtools_sort_options(options: CommandLineArguments) -> tuple[str, list[str]]:
    """Return the per-thread memory and remaining options, without thread options."""
    parser = argparse.ArgumentParser(
        add_help=False, allow_abbrev=False, exit_on_error=False
    )
    parser.add_argument("-@", "--threads", dest="threads")
    parser.add_argument("-m", dest="memory", default=SAMTOOLS_SORT_DEFAULT_MEMORY)
    parsed, remaining = parser.parse_known_args(shlex.split(str(options)))
    return parsed.memory, remaining


def format_samtools_sort_options(options: CommandLineArguments) -> str:
    """
    Format the configured ``samtools sort`` options.

    Thread options are removed as the rule sets them from its own threads.
    """
    memory, remaining = _parse_samtools_sort_options(options)
    return shlex.join(["-m", memory, *remaining])


def define_samtools_sort_memory_requested(
    options: CommandLineArguments,
    threads: int,
    attempts: int = 1,
    initial_value: int = 1,
    scale: float = 1,
) -> str:
    """
    Define the memory requested for a ``samtools sort`` job.

    At least ``initial_value`` GB, raised to fit the configured per-thread memory.
    """
    memory, _ = _parse_samtools_sort_options(options)
    match = re.fullmatch(r"(\d+)([KMG]?)", memory.upper())
    if match is None:
        raise ValueError(f"Invalid samtools sort -m value: {memory!r}")
    bytes_per_thread = int(match[1]) * SAMTOOLS_SUFFIXES[match[2]]
    required = threads * bytes_per_thread / SAMTOOLS_SORT_MEMORY_FRACTION
    required_gb = math.ceil(required / BYTES_PER_GB)
    mem_value = max(int(initial_value * float(scale)), required_gb)
    return f"{mem_value * 2 ** (int(attempts) - 1)}GB"


def define_time_requested(
    attempts: int = 1, initial_value: int = 1, scale: float = 1
) -> str:
    """
    Define the time requested for the job.

    Base time is 1 hour.
    """
    time = int(initial_value) * 2 ** (int(attempts) - 1)
    time = time * float(scale)
    return f"{time}h"


def get_group_for_sample(
    wildcards, design, strip: str = ""
):
    """
    Get the group for a sample from the design.

    Args:
        wildcards: Snakemake wildcards object containing 'sample'.
        design: FastqCollection or FastqCollectionForIP object.
        strip: Optional string to strip from sample name.

    Returns:
        str: The group name for the sample.

    Raises:
        KeyError: If sample not found in normalisation groups.
    """
    from seqnado.inputs import SampleGroups

    df = design.to_dataframe()
    scaling_groups = SampleGroups.from_dataframe(df, subset_column="scaling_group")

    sample_name = wildcards.sample.strip(strip)
    try:
        group = scaling_groups.sample_to_group[sample_name]
        return group
    except KeyError:
        raise KeyError(f"Sample {wildcards.sample} not found in normalisation groups.")


def get_scale_method(config: Dict) -> List[str]:
    """
    Returns the scale method based on the config.
    """

    method = [DataScalingTechnique.PER_SAMPLE]

    if config.get("spikein"):
        method.append(DataScalingTechnique.SPIKEIN)
    elif config.get("scale"):
        method.append(DataScalingTechnique.PER_GROUP)
    return [m.value for m in method]


def get_fastq_paths(
    wildcards, output_dir: str, directory: str, paired: bool = True
) -> Union[dict, str]:
    """
    Get fastq file paths for a given directory and pairing.

    Args:
        wildcards: Snakemake wildcards object
        output_dir: Base output directory
        directory: Subdirectory ('fastqs' for raw, 'trimmed' for trimmed)
        paired: Whether to return paired-end (dict) or single-end (str) paths

    Returns:
        dict with 'fq1' and 'fq2' keys for paired-end, or str for single-end
    """
    if paired:
        return {
            "fq1": f"{output_dir}/{directory}/{wildcards.sample}_1.fastq.gz",
            "fq2": f"{output_dir}/{directory}/{wildcards.sample}_2.fastq.gz",
        }
    else:
        return f"{output_dir}/{directory}/{wildcards.sample}.fastq.gz"


def get_alignment_input(
    wildcards, output_dir: str, config, paired: bool = True
) -> Union[dict, str]:
    """Return input paths based on trimming config.

    Args:
        wildcards: Snakemake wildcards object
        output_dir: Base output directory
        config: Configuration object
        paired: Whether to return paired-end (dict) or single-end (str) paths

    Returns:
        dict with 'fq1' and 'fq2' keys for paired-end, or str for single-end
    """

    trimming_enabled = getattr(config.qc, "trim_fastq", True)
    directory = "trimmed" if trimming_enabled else "fastqs"
    return get_fastq_paths(wildcards, output_dir, directory, paired=paired)


def format_deeptools_options(wildcards, options, input_files, sample_groupings=None, raw_counts=False):
    """
    Format the command line options for deeptools based on the input files and parameters.

    Mainly this removes the extend reads option if single ended.

    Args:
        wildcards: Snakemake wildcards object
        options: CommandLineArguments or string with options
        input_files: FastqCollection object to check if samples are paired-end
        sample_groupings: Optional SampleGroupings object for grouped samples

    Returns:
        Formatted options string
    """
    from seqnado.config.third_party_tools import CommandLineArguments

    # Convert string to CommandLineArguments if needed
    if isinstance(options, str):
        options = CommandLineArguments(value=options)

    try:
        if hasattr(wildcards, "group"):
            if sample_groupings is None:
                raise ValueError(
                    "sample_groupings required when wildcards has 'group' attribute"
                )
            sample = (
                sample_groupings.get_grouping("consensus")
                .get_group(wildcards.group)
                .samples
            )
            if not all(
                input_files.is_paired_end(sample_name) for sample_name in sample
            ):
                options = CommandLineArguments(
                    value=str(options),
                    exclude={"--extendReads", "-e", "--samFlagInclude 3"},
                )
        else:
            search_term = f"{wildcards.sample}"
            is_paired = input_files.is_paired_end(search_term)
            if not is_paired:
                options = CommandLineArguments(
                    value=str(options),
                    exclude={"--extendReads", "-e", "--samFlagInclude 3"},
                )
    except KeyError:
        pass

    if raw_counts:
        options = CommandLineArguments(
            value=str(options),
            exclude={"--scaleFactor", "--normalizeUsing", "--effectiveGenomeSize"},
        )

    return str(options)


BAMNADO_NORMALISATION_FLAGS = {"-n", "--normalize", "--norm-method", "-f", "--scale-factor"}


def format_bamnado_options(options, raw_counts: bool = False) -> str:
    """Format ``bamnado bam-coverage`` options.

    With ``raw_counts=True`` any user normalisation (``-n/--normalize/--norm-method``)
    and ``-f/--scale-factor`` flags are stripped and ``--norm-method raw`` is set
    explicitly, so the rule produces raw coverage (or applies its own
    ``--scale-factor`` for per-group, spike-in or MCC n_cis scaling) regardless of
    the user's options or bamnado's default.

    Args:
        options: CommandLineArguments or string with options
        raw_counts: Force raw coverage: strip normalisation/scale-factor flags and
            add ``--norm-method raw``

    Returns:
        Formatted options string
    """
    from seqnado.config.third_party_tools import CommandLineArguments

    if raw_counts:
        stripped = CommandLineArguments(
            value=str(options), exclude=set(BAMNADO_NORMALISATION_FLAGS)
        )
        return f"{str(stripped).strip()} --norm-method raw".strip()
    return str(options)


def get_read_count_flags(wildcards, input_files, sample_groupings=None) -> str:
    """Return samtools flags for fragment-style counting on paired-end data.

    For paired-end samples we count read 1 only so counts track fragments.
    For single-end samples we keep the default `samtools view -c` behavior.
    For grouped samples, read 1 counting is used only if every sample in the group
    is paired-end.
    """
    if hasattr(wildcards, "group"):
        if sample_groupings is None:
            raise ValueError(
                "sample_groupings required when wildcards has 'group' attribute"
            )
        samples = (
            sample_groupings.get_grouping("consensus")
            .get_group(wildcards.group)
            .samples
        )
        is_paired = all(input_files.is_paired_end(sample_name) for sample_name in samples)
    else:
        is_paired = input_files.is_paired_end(str(wildcards.sample))

    return "-f 64" if is_paired else ""
