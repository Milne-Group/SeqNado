"""Behaviour of the FLASH2 command used by ``rule flash`` (MCC read merging).

The command is read from the rule itself and run on pairs whose correct outcome
is known. The expected outcomes are those of FLASH 1.2.11 with default options,
which the rule used before. Skipped unless ``flash2`` is on the PATH; the
direct comparison also needs ``flash``. For example::

    pixi exec --spec flash2==2.2.00 -c bioconda -c conda-forge sh -c 'command -v flash2'
"""

from __future__ import annotations

import gzip
import random
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

RULE_FILE = (
    Path(__file__).resolve().parents[2]
    / "seqnado/workflow/rules/fastq/manipulate.smk"
)
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" * 4
OUTPUT_SUFFIXES = (
    ".extendedFrags.fastq.gz",
    ".notCombined_1.fastq.gz",
    ".notCombined_2.fastq.gz",
    ".hist",
    ".histogram",
)

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(shutil.which("flash2") is None, reason="flash2 not installed"),
]


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def build_pairs() -> dict[str, tuple[str, str, str, str | None]]:
    """Return name -> (read 1, read 2, quality character, expected merge or None)."""
    rng = random.Random(42)

    def dna(length: int) -> str:
        return "".join(rng.choices("ACGT", k=length))

    pairs: dict[str, tuple[str, str, str, str | None]] = {}

    def inward(name: str, fragment: int, len1=100, len2=100, qual="I") -> None:
        seq = dna(fragment)
        pairs[name] = (seq[:len1], revcomp(seq[-len2:]), qual, seq)

    inward("inward_overlap_15", 185)
    inward("inward_overlap_50", 150)
    inward("inward_overlap_80", 120)  # longer than the 65 bp --max-overlap
    inward("inward_full_overlap", 100)
    inward("inward_trimmed_short_fragment", 60, 60, 60)
    inward("inward_unequal_lengths", 130, 100, 60)
    inward("lowqual_overlap", 150, qual="#")  # Q2 throughout

    # Outward: read 1 starts inside read 2, so their 5' ends face apart.
    for name, overlap in (("outward_overlap_50", 50), ("outward_overlap_20", 20)):
        seq = dna(200 - overlap)
        pairs[name] = (seq[-100:], revcomp(seq[:100]), "I", None)
    # Fragment shorter than the reads, with the adapter left untrimmed.
    seq = dna(60)
    read1 = seq + ADAPTER[:40]
    read2 = revcomp(seq) + ADAPTER[-40:]
    pairs["outward_adapter_readthrough"] = (read1, read2, "I", None)

    pairs["unmerged_no_overlap"] = (dna(100), dna(100), "I", None)
    pairs["unmerged_lowqual"] = (dna(100), dna(100), "#", None)
    seq = dna(195)  # 5 bp overlap, below the 10 bp minimum
    pairs["unmerged_short_overlap"] = (seq[:100], revcomp(seq[-100:]), "I", None)
    seq = dna(150)
    noisy = list(seq[-100:])
    for i in range(0, 50, 2):  # half of the overlap mismatches
        noisy[i] = "A" if noisy[i] != "A" else "C"
    pairs["unmerged_mismatched_overlap"] = (seq[:100], revcomp("".join(noisy)), "I", None)
    return pairs


def read_fastq(path: Path) -> dict[str, tuple[str, str]]:
    assert path.read_bytes()[:2] == b"\x1f\x8b", f"{path.name} is not gzip"
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    records = {
        lines[i][1:].split()[0]: (lines[i + 1], lines[i + 3])
        for i in range(0, len(lines), 4)
    }
    assert len(records) == len(lines) // 4, f"duplicate IDs in {path.name}"
    return records


def rule_command() -> str:
    """The shell command of ``rule flash``."""
    body = RULE_FILE.read_text().split("\nrule flash:", 1)[1]
    match = re.search(r'shell:.*?"""(.*?)"""', body, re.DOTALL)
    assert match, "rule flash has no shell command"
    return match[1].strip()


def merge(workdir: Path, command: str, pairs: dict) -> dict[str, dict]:
    """Run a merge command and return its parsed output files."""
    inputs = []
    for mate in (1, 2):
        path = workdir / f"sample_{mate}.fastq.gz"
        with gzip.open(path, "wt") as handle:
            for name, pair in pairs.items():
                read = pair[mate - 1]
                handle.write(f"@{name} {mate}:N:0:1\n{read}\n+\n{pair[2] * len(read)}\n")
        inputs.append(path.name)

    # Relative paths, as in the workflow.
    prefix = "flashed/sample/sample"
    (workdir / prefix).parent.mkdir(parents=True)
    shell = command.format(
        input=SimpleNamespace(fq1=inputs[0], fq2=inputs[1]),
        params=SimpleNamespace(outdir=prefix),
        threads=2,
        log="flash.log",
    )
    subprocess.run(shell, shell=True, cwd=workdir, check=True)

    for suffix in OUTPUT_SUFFIXES:
        assert (workdir / f"{prefix}{suffix}").exists(), f"missing {suffix}"
    return {
        key: read_fastq(workdir / f"{prefix}.{key}.fastq.gz")
        for key in ("extendedFrags", "notCombined_1", "notCombined_2")
    }


@pytest.fixture(scope="module")
def pairs():
    return build_pairs()


@pytest.fixture(scope="module")
def flash2_output(tmp_path_factory, pairs):
    return merge(tmp_path_factory.mktemp("flash2"), rule_command(), pairs)


def test_pairs_are_conserved(pairs, flash2_output):
    merged = set(flash2_output["extendedFrags"])
    unmerged = set(flash2_output["notCombined_1"])
    assert unmerged == set(flash2_output["notCombined_2"])
    assert not merged & unmerged
    assert merged | unmerged == set(pairs)


def test_merged_orientation_and_length(pairs, flash2_output):
    expected = {name: pair[3] for name, pair in pairs.items() if pair[3]}
    merged = flash2_output["extendedFrags"]
    assert set(merged) == set(expected)
    # Equal to the fragment on the read 1 strand, not its reverse complement.
    assert {name: seq for name, (seq, _) in merged.items()} == expected
    assert all(len(seq) == len(qual) for seq, qual in merged.values())


def test_unmerged_reads_are_unchanged(pairs, flash2_output):
    for mate in (1, 2):
        for name, (seq, qual) in flash2_output[f"notCombined_{mate}"].items():
            assert seq == pairs[name][mate - 1], f"{name} read {mate}"
            assert qual == pairs[name][2] * len(seq)


@pytest.mark.skipif(shutil.which("flash") is None, reason="FLASH 1.x not installed")
def test_same_output_as_flash1(tmp_path, pairs, flash2_output):
    old = "flash {input.fq1} {input.fq2} -o {params.outdir} -t {threads} -z > {log} 2>&1"
    assert flash2_output == merge(tmp_path, old, pairs)
