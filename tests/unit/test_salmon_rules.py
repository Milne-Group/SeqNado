"""Salmon quantification must use `rna_quantification.salmon_index`, not the genome aligner index."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from seqnado import QuantificationMethod
from seqnado.config.configs import RNAQuantificationConfig, UserFriendlyError
from seqnado.workflow.helpers.quant import get_salmon_index

pytestmark = pytest.mark.unit

SALMON_SMK = Path(__file__).resolve().parents[2] / "seqnado" / "workflow" / "rules" / "quant" / "salmon.smk"
SALMON_RULES = ["salmon_counts_paired", "salmon_counts_single"]


def _config(rna_quantification):
    return SimpleNamespace(assay_config=SimpleNamespace(rna_quantification=rna_quantification))


def _rule_body(name: str) -> str:
    lines = SALMON_SMK.read_text().splitlines()
    start = lines.index(f"rule {name}:")
    body = []
    for line in lines[start + 1 :]:
        if line.startswith("rule ") or line.startswith("ruleorder"):
            break
        body.append(line)
    return "\n".join(body)


@pytest.mark.parametrize("rule", SALMON_RULES)
def test_salmon_rule_uses_salmon_index(rule):
    body = _rule_body(rule)
    assert "get_salmon_index(CONFIG)" in body
    assert "genome.index.prefix" not in body


def test_salmon_rules_pass_index_to_salmon_quant():
    for rule in SALMON_RULES:
        assert "salmon quant -i {params.index:q}" in _rule_body(rule)


def test_get_salmon_index_returns_configured_index():
    config = _config(
        RNAQuantificationConfig.model_validate(
            {"method": QuantificationMethod.SALMON, "salmon_index": "/refs/salmon_idx"},
            context={"skip_path_validation": True},
        )
    )
    assert get_salmon_index(config) == "/refs/salmon_idx"


def test_get_salmon_index_errors_naming_salmon_index_when_missing():
    config = _config(
        RNAQuantificationConfig(method=QuantificationMethod.FEATURE_COUNTS)
    )
    with pytest.raises(UserFriendlyError, match="salmon_index"):
        get_salmon_index(config)


def test_get_salmon_index_errors_when_no_rna_quantification():
    with pytest.raises(UserFriendlyError, match="salmon_index"):
        get_salmon_index(_config(None))


def test_feature_counts_config_needs_no_salmon_index():
    # featureCounts runs never call get_salmon_index, so a missing index must not matter.
    config = RNAQuantificationConfig(method=QuantificationMethod.FEATURE_COUNTS, strandedness=1)
    assert config.salmon_index is None
    assert config.strandedness == 1
