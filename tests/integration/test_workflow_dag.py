"""Resolve the real workflow graph for the feature combinations users can pick.

The output factory decides which files are wanted; the rules decide which files
can be made. Unit tests cover each half alone, so a mismatch between them only
showed up in users' runs. These tests build the graph for both together.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pytest

from seqnado import GroupScalingMethod, SpikeInMethod

from .dag_project import DryRun, Sample, build_project, dry_run

pytestmark = [pytest.mark.integration, pytest.mark.snakemake]

IP_ASSAYS = {"ChIP", "CUT&TAG"}
# Wildcards that must always name a real sample
SAMPLE_WILDCARDS = ("sample", "sample_id")


def samples(
    assay: str,
    conditions: tuple[str, ...] | None = ("treated", "control"),
    consensus: str | None = None,
    control: bool = False,
) -> list[Sample]:
    """Two replicates per condition.

    ``consensus`` is None (no column), "one" (a single group) or "condition"
    (one group per condition, so group and condition names are identical).
    """
    out = []
    for cond in conditions or ("only",):
        for rep in (1, 2):
            group = {None: None, "one": "pooled", "condition": cond}[consensus]
            out.append(
                Sample(
                    f"{cond}-rep{rep}",
                    condition=cond if conditions else None,
                    consensus_group=group,
                    ip="H3K27ac" if assay in IP_ASSAYS else None,
                    control="Input" if control else None,
                )
            )
    return out


def bigwigs(*methods: str, **options: Any) -> dict[str, Any]:
    return {"bigwigs": {"pileup_method": list(methods or ("deeptools",)), **options}}


def spikein(*methods: str) -> dict[str, Any]:
    return {"spikein": {"method": list(methods), "exogenous_genome": "dm6"}}


def peaks(*methods: str, **options: Any) -> dict[str, Any]:
    return {"peak_calling": {"method": list(methods), **options}}


COMPARE = {"perform_comparisons": True}
ALL_PILEUP = ("deeptools", "bamnado", "homer")


@dataclass
class Case:
    id: str
    assay: str
    samples: list[Sample]
    config: dict[str, Any] = field(default_factory=dict)
    paired: bool = True
    # Rules that must be in the graph, so a case cannot pass by doing nothing
    expect: set[str] = field(default_factory=set)
    qc: dict[str, Any] = field(default_factory=dict)


CASES = [
    # --- Reported failure: CUT&Tag, spike-in, comparisons ---------------------
    Case(
        "cat-spikein-comparisons-reported",
        "CUT&TAG",
        samples("CUT&TAG", ("1h_dcbp1", "0h_dcbp1")),
        bigwigs(**COMPARE) | spikein("orlando"),
        expect={"bigwigs_spikein_aggregated", "bigwigs_spikein_subtraction"},
    ),
    # --- Spike-in + comparisons for every assay that supports it --------------
    *[
        Case(
            f"{assay}-spikein-{method}-comparisons-{consensus}",
            assay,
            samples(assay, consensus=consensus, control=method == "with_input"),
            bigwigs("deeptools", "bamnado", **COMPARE) | spikein(method),
            expect={"bigwigs_aggregated", "bigwigs_spikein_aggregated"},
        )
        for assay, method, consensus in [
            ("ATAC", "orlando", None),
            ("ATAC", "orlando", "condition"),
            ("ChIP", "orlando", "one"),
            ("ChIP", "with_input", "condition"),
            ("CUT&TAG", "orlando", "condition"),
            ("CUT&TAG", "with_input", None),
            ("RNA", "orlando", None),
            ("RNA", "deseq2", "condition"),
            ("RNA", "edger", "one"),
        ]
    ],
    # HOMER cannot make spike-in tracks; the other methods must still work
    *[
        Case(
            f"{assay}-spikein-comparisons-homer",
            assay,
            samples(assay, consensus="condition"),
            bigwigs(*ALL_PILEUP, **COMPARE) | spikein("orlando"),
            expect={"bigwigs_spikein_aggregated"},
        )
        for assay in ("CUT&TAG", "ChIP", "ATAC")
    ],
    Case(
        "ChIP-both-spikein-methods",
        "ChIP",
        samples("ChIP", consensus="one", control=True),
        bigwigs("deeptools", "bamnado", **COMPARE) | spikein("orlando", "with_input"),
        expect={
            "calculate_normalisation_factors_orlando",
            "calculate_normalisation_factors_input",
        },
    ),
    Case(
        "RNA-all-spikein-methods",
        "RNA",
        samples("RNA", consensus="condition"),
        bigwigs("deeptools", "bamnado") | spikein("orlando", "deseq2", "edger"),
        expect={
            "calculate_normalisation_factors_deseq2",
            "calculate_normalisation_factors_edger",
        },
    ),
    # --- Spike-in without comparisons -----------------------------------------
    *[
        Case(f"{assay}-spikein-only", assay, samples(assay), bigwigs() | spikein("orlando"))
        for assay in ("ATAC", "ChIP", "CUT&TAG", "RNA")
    ],
    # --- Comparisons without spike-in -----------------------------------------
    *[
        Case(
            f"{assay}-comparisons-{consensus}",
            assay,
            samples(assay, consensus=consensus),
            bigwigs(*methods, **COMPARE),
            expect={"bigwigs_aggregated", "bigwigs_subtraction"},
        )
        for assay, consensus, methods in [
            ("ATAC", None, ALL_PILEUP),
            ("ATAC", "condition", ("deeptools",)),
            ("ChIP", "one", ALL_PILEUP),
            ("CUT&TAG", None, ("bamnado",)),
            ("RNA", None, ("deeptools", "bamnado")),
            ("RNA", "condition", ("deeptools", "bamnado")),
        ]
    ],
    # Comparisons need 2+ conditions, and are skipped otherwise
    Case(
        "CAT-comparisons-single-condition",
        "CUT&TAG",
        samples("CUT&TAG", ("treated",)),
        bigwigs(**COMPARE) | spikein("orlando"),
    ),
    Case(
        "CAT-comparisons-no-condition-column",
        "CUT&TAG",
        samples("CUT&TAG", None),
        bigwigs(**COMPARE) | spikein("orlando"),
    ),
    # --- Scaling ---------------------------------------------------------------
    *[
        Case(
            f"{assay}-all-scaling-{consensus}",
            assay,
            samples(assay, consensus=consensus),
            bigwigs(
                *ALL_PILEUP,
                scale_methods=["scaled-per-sample", "scaled-per-group", "raw"],
                group_scaling_methods=[m.value for m in GroupScalingMethod],
            ),
            expect={"bamnado_scaling_factors"},
        )
        for assay, consensus in [("ATAC", None), ("ChIP", "one"), ("CUT&TAG", "condition")]
    ],
    # --- Peak callers ----------------------------------------------------------
    *[
        Case(
            f"{assay}-peaks-{caller}-{'control' if control else 'no-control'}",
            assay,
            samples(assay, consensus="one", control=control),
            bigwigs() | peaks(caller),
        )
        for assay, control in [("ATAC", False), ("ChIP", True), ("CUT&TAG", False)]
        for caller in ("macs2", "macs3", "homer", "lanceotron", "seacr")
    ],
    Case(
        "ATAC-consensus-counts",
        "ATAC",
        samples("ATAC", consensus="one"),
        bigwigs() | peaks("lanceotron", consensus_counts=True),
        expect={"merged_counts"},
    ),
    # --- Other assays and layouts ----------------------------------------------
    Case(
        "RNA-counts",
        "RNA",
        samples("RNA"),
        {"rna_quantification": {"method": "feature_counts"}},
    ),
    Case("SNP-calling", "SNP", samples("SNP", None), {"snp_calling": {"method": "bcftools"}}),
    Case(
        "METH-calling", "METH", samples("METH", None), {"methylation": {"method": "taps"}}
    ),
    Case("CRISPR", "CRISPR", samples("CRISPR", None)),
    *[
        Case(f"{assay}-single-end", assay, samples(assay), bigwigs(), paired=False)
        for assay in ("ATAC", "ChIP", "RNA")
    ],
    Case(
        "ChIP-everything",
        "ChIP",
        samples("ChIP", consensus="condition", control=True),
        bigwigs(
            *ALL_PILEUP,
            scale_methods=["scaled-per-sample", "scaled-per-group", "raw"],
            **COMPARE,
        )
        | spikein("orlando", "with_input")
        | peaks("macs2", "lanceotron")
        | {"create_heatmaps": True, "create_dataset": True},
        qc={
            "calculate_library_complexity": True,
            "calculate_fraction_of_reads_in_peaks": True,
            "remove_blacklist": True,
        },
    ),
    # --- Awkward but legal names -----------------------------------------------
    Case(
        "names-prefix-of-each-other",
        "ATAC",
        samples("ATAC", ("wt", "wt_2", "wt_2_vs_wt"), consensus="condition"),
        bigwigs(**COMPARE) | spikein("orlando"),
    ),
    *[
        Case(
            f"names-like-strands-{method}",
            "ATAC",
            [
                # "mock_plus" is also the name of a plus-strand track for "mock"
                Sample("mock", "mock"),
                Sample("mock_plus", "mock"),
                Sample("drug", "drug"),
                Sample("drug_minus", "drug"),
            ],
            bigwigs(method, **COMPARE) | spikein("orlando"),
        )
        for method in ("deeptools", "bamnado")
    ],
    Case(
        "names-condition-equals-sample",
        "ATAC",
        [Sample("wt", "wt"), Sample("ko", "ko")],
        bigwigs(**COMPARE) | spikein("orlando"),
        expect={"bigwigs_spikein_aggregated"},
    ),
]


def check_graph(case: Case, result: DryRun) -> None:
    tail = result.output[-3000:]
    assert result.returncode == 0, f"Graph could not be built:\n{tail}"
    assert result.jobs, f"No jobs were planned:\n{tail}"
    assert case.expect <= result.rules(), f"Missing: {case.expect - result.rules()}"

    known = {s.uid for s in case.samples} | {
        f"{s.name}_{s.control}" for s in case.samples if s.control
    }
    for wildcard in SAMPLE_WILDCARDS:
        strangers = result.wildcard_values(wildcard) - known
        assert not strangers, f"Not samples, but used as {{{wildcard}}}: {strangers}"

    spikein_methods = {m.value for m in SpikeInMethod}
    assert result.wildcard_values("spikein_method") <= spikein_methods
    scaling_methods = {m.value for m in GroupScalingMethod}
    assert result.wildcard_values("scaling_method") <= scaling_methods

    # Jobs sharing a log or benchmark file overwrite each other when run together
    logs = Counter(path for job in result.jobs for path in job.log)
    benchmarks = Counter(job.benchmark for job in result.jobs if job.benchmark)
    shared = [path for path, n in (logs + benchmarks).items() if n > 1]
    assert not shared, f"Written by more than one job: {shared}"


@pytest.mark.parametrize("case", CASES, ids=lambda c: c.id)
def test_graph_resolves(case: Case, tmp_path: Path) -> None:
    config = build_project(
        tmp_path, case.assay, case.samples, case.config, paired=case.paired, qc=case.qc
    )
    check_graph(case, dry_run(config))


def test_mcc_graph_resolves(tmp_path: Path) -> None:
    """MCC needs a viewpoints file, and names its comparison tracks its own way."""
    viewpoints = tmp_path / "viewpoints.bed"
    viewpoints.write_text("chr1\t1000\t2000\tGeneA\nchr1\t5000\t6000\tGeneB\n")
    case = Case(
        "MCC",
        "MCC",
        samples("MCC", consensus="condition"),
        bigwigs("bamnado", **COMPARE)
        | {"mcc": {"viewpoints": str(viewpoints), "create_replicate_bigwigs": True}},
    )
    check_graph(case, dry_run(build_project(tmp_path, "MCC", case.samples, case.config)))
