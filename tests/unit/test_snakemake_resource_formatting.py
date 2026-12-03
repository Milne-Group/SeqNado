"""
Guard against using human-readable Snakemake resources in commands and scripts.

Newer Snakemake versions render ``resources.mem`` and ``resources.disk`` as e.g.
``32 GB`` rather than ``32G``, so the shell sees two arguments. Use the integer
``resources.mem_mb`` and ``resources.disk_mb`` instead.

Rules and profiles should declare ``mem`` with a documented unit, e.g. ``"4GB"``.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).parents[2]
HOOK_ID = "no-human-readable-resources"


def _load_hook() -> dict[str, str]:
    """Return the pre-commit hook, the single source of the pattern."""
    config = yaml.safe_load((REPO_ROOT / ".pre-commit-config.yaml").read_text())
    return next(
        hook
        for repo in config["repos"]
        for hook in repo["hooks"]
        if hook["id"] == HOOK_ID
    )


HOOK = _load_hook()
PATTERN = re.compile(HOOK["entry"])
FILES = re.compile(HOOK["files"])
WORKFLOW_FILES = sorted(
    path
    for path in (REPO_ROOT / "seqnado" / "workflow").rglob("*")
    if path.is_file() and FILES.search(path.relative_to(REPO_ROOT).as_posix())
)


@pytest.mark.unit
def test_file_filter_covers_workflow():
    names = {path.name for path in WORKFLOW_FILES}
    assert {"Snakefile", "Snakefile_multi", "Snakefile_genome", "qc.smk"} <= names
    assert {".smk", ".py", ".R", ".sh"} <= {path.suffix for path in WORKFLOW_FILES}


@pytest.mark.unit
def test_no_human_readable_resources():
    offenders = [
        f"{path.relative_to(REPO_ROOT)}:{number}: {line.strip()}"
        for path in WORKFLOW_FILES
        for number, line in enumerate(path.read_text().splitlines(), start=1)
        if PATTERN.search(line)
    ]
    assert not offenders, (
        "Use resources.mem_mb/disk_mb instead of resources.mem/disk:\n"
        + "\n".join(offenders)
    )


@pytest.mark.unit
@pytest.mark.parametrize(
    "line",
    [
        "tool --mem={resources.mem} x",
        "tool --disk={resources.disk}",
        "tool --mem={resources[mem]}",
        "lambda wc, resources: f'-Xmx{resources.mem}'",
        'snakemake.resources["mem"]',
        "resources.get('mem')",
        'snakemake@resources[["mem"]]',
        "snakemake@resources$mem",
    ],
)
def test_pattern_flags_human_readable_resources(line: str):
    assert PATTERN.search(line)


@pytest.mark.unit
@pytest.mark.parametrize(
    "line",
    [
        "lambda wildcards, resources: format_memory_mib(resources.mem_mb),"
        "{resources.disk_mb} {resources.mem_mib} {resources.runtime}",
        "mem=lambda wildcards, attempt: define_memory_requested(),",
        'OUTPUT_DIR + "/resources/mem.tsv"',
    ],
)
def test_pattern_allows_safe_resources(line: str):
    assert not PATTERN.search(line)


MEMORY_DECLARATION = re.compile(r"^\s*(mem|mem_mb|mem_mib)\s*[=:](?!=)\s*(.*)$")
MEMORY_VALUE = re.compile(
    r"""define_(?:samtools_sort_)?memory_requested\(|["'](?:\d+(?:\.\d+)?|\{.+\})(?:MB|GB|TB)["']"""
)
PROFILES = sorted(
    (REPO_ROOT / "seqnado" / "workflow" / "envs" / "profiles").rglob("*.yaml")
)


def _is_valid_memory(line: str) -> bool:
    """Return whether a memory declaration uses ``mem`` with a documented unit."""
    match = MEMORY_DECLARATION.match(line)
    return (
        match is None
        or match[1] == "mem"
        and MEMORY_VALUE.search(match[2]) is not None
    )


@pytest.mark.unit
def test_memory_declarations_use_documented_units():
    rule_files = [p for p in WORKFLOW_FILES if p.suffix == ".smk" or not p.suffix]
    assert PROFILES
    offenders = [
        f"{path.relative_to(REPO_ROOT)}:{number}: {line.strip()}"
        for path in [*rule_files, *PROFILES]
        for number, line in enumerate(path.read_text().splitlines(), start=1)
        if not _is_valid_memory(line)
    ]
    assert not offenders, 'Declare memory as e.g. mem="4GB":\n' + "\n".join(offenders)


@pytest.mark.unit
@pytest.mark.parametrize(
    ("line", "valid"),
    [
        ('mem="1.5GB",', True),
        ('mem: "3GB"', True),
        ('mem=lambda wc, attempt: f"{10 * 2 ** (attempt - 1)}GB",', True),
        ("mem=lambda wc, attempt: define_memory_requested(", True),
        ('mem: "3G"', False),
        ('mem="3 GB",', False),
        ("mem_mb=1000,", False),
    ],
)
def test_memory_declaration_check(line: str, valid: bool):
    assert _is_valid_memory(line) is valid


SAMTOOLS_SORT = re.compile(r"samtools sort .*")
CONFIGURED_SORT = re.compile(r"-@ \{+threads\}+ \{+params\.sort_options\}+")


@pytest.mark.unit
def test_samtools_sort_options_come_from_config():
    """Every sort should use the threads and options from the samtools config."""
    commands = [
        (path.relative_to(REPO_ROOT), match[0])
        for path in WORKFLOW_FILES
        if path.suffix == ".smk"
        for match in SAMTOOLS_SORT.finditer(path.read_text())
    ]
    assert commands
    offenders = [
        f"{path}: {command}"
        for path, command in commands
        if not CONFIGURED_SORT.search(command)
    ]
    assert not offenders, "Take samtools sort options from config:\n" + "\n".join(offenders)
