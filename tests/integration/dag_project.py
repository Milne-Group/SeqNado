"""Build throwaway SeqNado projects and resolve their Snakemake graph.

Everything is a stub: nothing is executed, so no containers, tools or downloads
are needed. ``dry_run`` answers one question: can the rules make every file the
output factory asks for, and do they do it for the right samples?
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

import seqnado

SNAKEFILE = Path(seqnado.__file__).parent / "workflow" / "Snakefile"

# Runs the Snakemake CLI unchanged, but also records each planned job. Rules with
# a ``message:`` print only that message, so the text output cannot be parsed.
_RUNNER = """
import json, sys
from snakemake.cli import main
from snakemake.logging import logger

def record_job(record):
    if getattr(getattr(record, "event", None), "value", None) == "job_info":
        job = {
            "rule": record.rule_name,
            "wildcards": dict(record.wildcards or {}),
            "output": [str(f) for f in record.output or []],
            "log": [str(f) for f in record.log or []],
            "benchmark": str(record.benchmark) if record.benchmark else None,
        }
        with open(sys.argv[1], "a") as fh:
            fh.write(json.dumps(job) + chr(10))
    return True

# A filter, because Snakemake removes any handler added before it starts.
logger.addFilter(record_job)
main(sys.argv[2:])
"""


@dataclass
class Sample:
    """One row of the design file."""

    name: str
    condition: str | None = None
    consensus_group: str | None = None
    ip: str | None = None
    control: str | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def uid(self) -> str:
        return f"{self.name}_{self.ip}" if self.ip else self.name


@dataclass
class Job:
    rule: str
    wildcards: dict[str, str]
    output: list[str]
    log: list[str]
    benchmark: str | None


@dataclass
class DryRun:
    returncode: int
    output: str
    jobs: list[Job]

    def rules(self) -> set[str]:
        return {job.rule for job in self.jobs}

    def wildcard_values(self, name: str) -> set[str]:
        return {j.wildcards[name] for j in self.jobs if name in j.wildcards}


def _touch(path: Path, text: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _genome(root: Path, star: bool) -> dict[str, Any]:
    genome = root / "genome"
    if star:
        (genome / "star").mkdir(parents=True)
        index = {"type": "STAR", "prefix": str(genome / "star")}
    else:
        for suffix in ("1", "2", "3", "4", "rev.1", "rev.2"):
            _touch(genome / f"bt2.{suffix}.bt2")
        index = {"type": "Bowtie2", "prefix": str(genome / "bt2")}
    return {
        "name": "hg38",
        "index": index,
        "fasta": str(_touch(genome / "hg38.fa", ">chr1\nACGT\n")),
        "chromosome_sizes": str(_touch(genome / "hg38.sizes", "chr1\t1000000\n")),
        "gtf": str(_touch(genome / "hg38.gtf")),
        "blacklist": str(_touch(genome / "blacklist.bed")),
    }


def build_project(
    root: Path,
    assay: str,
    samples: list[Sample],
    assay_config: dict[str, Any] | None = None,
    *,
    paired: bool = True,
    qc: dict[str, Any] | None = None,
) -> Path:
    """Write stub inputs, the design CSV and the config. Returns the config path."""
    reads = ("1", "2") if paired else ("1",)

    def fastqs(stem: str) -> dict[str, str]:
        return {
            f"r{read}": str(_touch(root / "raw" / f"{stem}_R{read}.fastq.gz"))
            for read in reads
        }

    rows = []
    for sample in samples:
        row: dict[str, Any] = {"assay": assay, "sample_id": sample.name}
        row |= fastqs(sample.uid)
        if any(s.ip for s in samples):
            row["ip"] = sample.ip
        if sample.control:
            row["control"] = sample.control
            control = fastqs(f"{sample.name}_{sample.control}")
            row |= {f"{read}_control": path for read, path in control.items()}
        row["scaling_group"] = "default"
        if sample.condition is not None:
            row["condition"] = sample.condition
        if sample.consensus_group is not None:
            row["consensus_group"] = sample.consensus_group
        rows.append(row | sample.extra)
    pd.DataFrame(rows).to_csv(root / "metadata.csv", index=False)

    config = {
        "assay": assay,
        "project": {"name": "dag"},
        "genome": _genome(root, star=assay == "RNA"),
        "metadata": str(root / "metadata.csv"),
        "qc": {"run_fastq_screen": False} | (qc or {}),
        "assay_config": assay_config or {},
    }
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def dry_run(config: Path, snakefile: Path = SNAKEFILE) -> DryRun:
    """Resolve the workflow graph for ``config`` without running anything."""
    jobs_file = config.parent / "jobs.jsonl"
    jobs_file.unlink(missing_ok=True)
    env = os.environ | {
        "PYTHONDONTWRITEBYTECODE": "1",
        "XDG_CACHE_HOME": str(config.parent / ".cache"),
    }
    result = subprocess.run(
        [
            sys.executable, "-c", _RUNNER, str(jobs_file), "-n",
            "--snakefile", str(snakefile),
            "--configfile", str(config),
            "--cores", "1",
        ],
        cwd=config.parent,
        stdin=subprocess.DEVNULL,
        env=env,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    lines = jobs_file.read_text().splitlines() if jobs_file.exists() else []
    jobs = [Job(**json.loads(line)) for line in lines]
    return DryRun(result.returncode, result.stdout, jobs)
