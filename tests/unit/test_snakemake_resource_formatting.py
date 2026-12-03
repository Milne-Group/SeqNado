"""
Guard against using human-readable Snakemake resources in commands and scripts.

Newer Snakemake versions render ``resources.mem`` and ``resources.disk`` as e.g.
``32 GB`` rather than ``32G``, so the shell sees two arguments. Use the integer
``resources.mem_mb`` and ``resources.disk_mb`` instead.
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
        "tool --mem={resources.mem_mb}M",
        "{resources.disk_mb} {resources.mem_mib} {resources.runtime}",
        "mem=lambda wildcards, attempt: define_memory_requested(),",
        'OUTPUT_DIR + "/resources/mem.tsv"',
    ],
)
def test_pattern_allows_safe_resources(line: str):
    assert not PATTERN.search(line)
