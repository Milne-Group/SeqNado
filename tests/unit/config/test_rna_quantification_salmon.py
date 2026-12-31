"""Validation of `salmon_index` on RNAQuantificationConfig."""

import pytest
from pydantic import ValidationError

from seqnado import QuantificationMethod
from seqnado.config.configs import RNAQuantificationConfig, UserFriendlyError

pytestmark = pytest.mark.unit

SKIP_PATHS = {"skip_path_validation": True}


@pytest.mark.parametrize("salmon_index", [None, ""])
def test_salmon_method_requires_salmon_index(salmon_index):
    with pytest.raises((UserFriendlyError, ValidationError), match="salmon_index"):
        RNAQuantificationConfig.model_validate(
            {"method": QuantificationMethod.SALMON, "salmon_index": salmon_index},
            context=SKIP_PATHS,
        )


def test_salmon_method_with_index_is_valid():
    config = RNAQuantificationConfig.model_validate(
        {"method": QuantificationMethod.SALMON, "salmon_index": "path/to/salmon_index"},
        context=SKIP_PATHS,
    )
    assert config.salmon_index == "path/to/salmon_index"


@pytest.mark.parametrize("salmon_index", [None, "path/to/salmon_index"])
def test_feature_counts_does_not_need_salmon_index(salmon_index):
    config = RNAQuantificationConfig.model_validate(
        {"method": QuantificationMethod.FEATURE_COUNTS, "salmon_index": salmon_index},
        context=SKIP_PATHS,
    )
    assert config.method == QuantificationMethod.FEATURE_COUNTS
    assert config.salmon_index == salmon_index
