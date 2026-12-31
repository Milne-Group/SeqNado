"""Tests for seqnado.workflow.helpers.common module."""

import re

import pytest

from seqnado import DataScalingTechnique
from seqnado.config.third_party_tools import CommandLineArguments
from seqnado.workflow.helpers.common import (
    names_to_constraint,
    define_memory_requested,
    define_samtools_sort_memory_requested,
    format_memory_mib,
    format_samtools_sort_options,
    define_time_requested,
    format_bamnado_options,
    get_scale_method,
)


class TestDefineMemoryRequested:
    """Tests for define_memory_requested function."""

    def test_default_memory(self):
        """Test default memory allocation (1 attempt, 1GB initial)."""
        result = define_memory_requested()
        assert result == "1GB"

    def test_memory_scaling_with_attempts(self):
        """Test memory doubles with each attempt."""
        assert define_memory_requested(attempts=1, initial_value=2) == "2GB"
        assert define_memory_requested(attempts=2, initial_value=2) == "4GB"
        assert define_memory_requested(attempts=3, initial_value=2) == "8GB"
        assert define_memory_requested(attempts=4, initial_value=2) == "16GB"

    def test_memory_with_scale_factor(self):
        """Test memory with scale factor."""
        result = define_memory_requested(attempts=1, initial_value=4, scale=2.5)
        assert result == "10GB"

    def test_memory_avoids_decimals(self):
        """Test that memory values are always integers."""
        result = define_memory_requested(attempts=1, initial_value=3, scale=1.5)
        assert result == "4GB"  # int(3 * 1.5) = 4
        assert "." not in result


class TestDefineTimeRequested:
    """Tests for define_time_requested function."""

    def test_default_time(self):
        """Test default time allocation (1 attempt, 1 hour)."""
        result = define_time_requested()
        assert result == "1.0h"

    def test_time_scaling_with_attempts(self):
        """Test time doubles with each attempt."""
        assert define_time_requested(attempts=1, initial_value=2) == "2.0h"
        assert define_time_requested(attempts=2, initial_value=2) == "4.0h"
        assert define_time_requested(attempts=3, initial_value=2) == "8.0h"

    def test_time_with_scale_factor(self):
        """Test time with scale factor."""
        result = define_time_requested(attempts=1, initial_value=4, scale=2.5)
        assert result == "10.0h"

    def test_time_allows_decimals(self):
        """Test that time can have decimal values."""
        result = define_time_requested(attempts=1, initial_value=3, scale=1.5)
        assert result == "4.5h"


class TestGetScaleMethod:
    """Tests for get_scale_method function."""

    def test_scale_method_default(self):
        """Test default scale method (scaled-per-sample only)."""
        config = {}
        result = get_scale_method(config)
        assert result == ["scaled-per-sample"]  # Returned as lowercase string from .value

    def test_scale_method_with_spikein(self):
        """Test scale method with spikein."""
        config = {"spikein": True}
        result = get_scale_method(config)
        assert "scaled-per-sample" in result
        assert "spikein" in result
        assert len(result) == 2

    def test_scale_method_with_scale(self):
        """Test scale method with scaled-per-group scaling."""
        config = {"scale": True}
        result = get_scale_method(config)
        assert "scaled-per-sample" in result
        assert "scaled-per-group" in result
        assert len(result) == 2

    def test_scale_method_spikein_takes_precedence(self):
        """Test that spikein takes precedence over scale."""
        config = {"spikein": True, "scale": True}
        result = get_scale_method(config)
        assert "spikein" in result
        assert "scaled-per-group" not in result


class TestFormatBamnadoOptions:
    """format_bamnado_options strips normalisation flags for raw/scaled rules."""

    @pytest.mark.parametrize(
        "options",
        [
            "--bin-size 10 --norm-method rpkm --ignore-scaffold",
            "--bin-size 10 -n cpm --ignore-scaffold",
            "--bin-size 10 --normalize rpkm --ignore-scaffold",
            "--bin-size 10 --norm-method=cpm --ignore-scaffold",
            "--bin-size 10 --scale-factor 2.5 --ignore-scaffold",
            "--bin-size 10 -f 2.5 -n rpkm --ignore-scaffold",
        ],
    )
    def test_raw_counts_forces_explicit_raw(self, options):
        result = format_bamnado_options(options, raw_counts=True)
        tokens = result.split()
        for flag in ("-n", "--normalize", "-f", "--scale-factor"):
            assert flag not in tokens
        assert not any(tok.startswith("--norm-method=") for tok in tokens)
        # Exactly one normalisation flag, and it is the explicit raw one.
        assert tokens.count("--norm-method") == 1
        assert "--norm-method raw" in result
        assert "rpkm" not in result and "cpm" not in result and "2.5" not in result
        assert "--bin-size 10" in result
        assert "--ignore-scaffold" in result

    def test_without_raw_counts_is_passthrough(self):
        options = "--bin-size 10 --norm-method rpkm --ignore-scaffold"
        assert format_bamnado_options(options).strip() == options

    def test_accepts_command_line_arguments(self):
        from seqnado.config.third_party_tools import CommandLineArguments

        cla = CommandLineArguments(value="--bin-size 5 --norm-method rpkm")
        assert format_bamnado_options(cla, raw_counts=True).split() == [
            "--bin-size", "5", "--norm-method", "raw",
        ]

    def test_raw_counts_with_empty_options(self):
        assert format_bamnado_options("", raw_counts=True) == "--norm-method raw"


@pytest.mark.unit
@pytest.mark.parametrize(
    ("mem_mb", "expected"), [(32000, "30517M"), (1500, "1430M"), (500, "476M")]
)
def test_format_memory_mib(mem_mb: int, expected: str):
    assert format_memory_mib(mem_mb) == expected


@pytest.mark.unit
@pytest.mark.parametrize(
    ("options", "expected"),
    [
        ("-@ {threads} -m 2G", "-m 2G"),
        ("-@8 -m3G -l 1", "-m 3G -l 1"),
        ("--threads 4 -m 500M", "-m 500M"),
        ("--threads=4", "-m 768M"),
        ("", "-m 768M"),
    ],
)
def test_format_samtools_sort_options(options: str, expected: str):
    assert format_samtools_sort_options(CommandLineArguments(value=options)) == expected


@pytest.mark.unit
@pytest.mark.parametrize(
    ("options", "kwargs", "expected"),
    [
        ("-m 2G", {"threads": 8, "initial_value": 4}, "22GB"),
        ("-m 2G", {"threads": 8, "initial_value": 4, "attempts": 2}, "44GB"),
        ("-m 2G", {"threads": 1, "initial_value": 8}, "8GB"),
        ("-m 2G", {"threads": 8, "initial_value": 4, "scale": 0.5}, "22GB"),
        ("-m 100M", {"threads": 2, "initial_value": 4, "scale": 2}, "8GB"),
        ("", {"threads": 8, "initial_value": 4}, "9GB"),
    ],
)
def test_define_samtools_sort_memory_requested(options: str, kwargs: dict, expected: str):
    options = CommandLineArguments(value=options)
    assert define_samtools_sort_memory_requested(options, **kwargs) == expected


@pytest.mark.unit
def test_define_samtools_sort_memory_requested_rejects_invalid():
    with pytest.raises(ValueError, match="Invalid samtools sort -m"):
        define_samtools_sort_memory_requested(CommandLineArguments(value="-m lots"), threads=1)


@pytest.mark.unit
class TestNamesToConstraint:
    """Checked through Snakemake's own matching, as that is what must agree."""

    @staticmethod
    def match(names: list[str], path: str) -> str | None:
        from snakemake.io import regex_from_filepattern, update_wildcard_constraints

        pattern = update_wildcard_constraints(
            "merged/{group}.bam", {"group": names_to_constraint(names)}, {}
        )
        found = re.match(regex_from_filepattern(pattern), path)
        return found["group"] if found else None

    def test_no_names_matches_nothing(self):
        """An empty constraint would match every group instead."""
        assert self.match([], "merged/anything.bam") is None
        assert self.match([], "merged/.bam") is None

    @pytest.mark.parametrize("name", ["wt", "wt_2", "1h_dcbp1", "a-b"])
    def test_matches_each_name_in_full(self, name):
        assert self.match(["wt", "wt_2", "1h_dcbp1", "a-b"], f"merged/{name}.bam") == name

    @pytest.mark.parametrize("other", ["wt_3", "w", "x/wt", "wt/x"])
    def test_rejects_other_names(self, other):
        assert self.match(["wt", "wt_2"], f"merged/{other}.bam") is None

    def test_special_characters_are_literal(self):
        assert self.match(["a.b"], "merged/a.b.bam") == "a.b"
        assert self.match(["a.b"], "merged/axb.bam") is None

    def test_accepts_a_generator(self):
        assert names_to_constraint(n for n in ("b", "a", "a")) == "a|b"
