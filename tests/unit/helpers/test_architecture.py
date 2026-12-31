"""Tests for the early arm64 image check."""

from types import SimpleNamespace

import pytest

from seqnado import Assay, containers
from seqnado.config.configs import UserFriendlyError
from seqnado.workflow.helpers.architecture import (
    ImageRequirement,
    check_image_architecture,
    required_images,
)

pytestmark = pytest.mark.unit


def config(assay=Assay.ATAC, create_dataset=False, call_peaks=False, mcc_tool=True):
    return SimpleNamespace(
        assay=assay,
        assay_config=SimpleNamespace(
            create_dataset=create_dataset, call_peaks=call_peaks
        ),
        third_party_tools=SimpleNamespace(
            lanceotron_mcc=object() if mcc_tool else None
        ),
    )


@pytest.mark.parametrize(
    "kwargs,rules",
    [
        ({}, []),
        ({"create_dataset": True}, ["dataset_create"]),
        ({"call_peaks": True}, []),
        ({"assay": Assay.MCC, "call_peaks": True}, ["call_mcc_peaks"]),
        ({"assay": Assay.MCC, "call_peaks": True, "mcc_tool": False}, []),
    ],
)
def test_required_images(kwargs, rules):
    assert [r.rule for r in required_images(config(**kwargs))] == rules


@pytest.mark.parametrize("machine", ["aarch64", "arm64"])
def test_arm_host_fails_naming_rule_image_and_option(machine):
    requirements = required_images(
        config(assay=Assay.MCC, create_dataset=True, call_peaks=True)
    )
    with pytest.raises(UserFriendlyError) as error:
        check_image_architecture(requirements, use_containers=True, machine=machine)
    for requirement in requirements:
        for part in requirement:
            assert part in str(error.value)


@pytest.mark.parametrize(
    "machine,use_containers", [("x86_64", True), ("arm64", False)]
)
def test_runs_that_can_proceed(machine, use_containers):
    requirements = required_images(config(create_dataset=True))
    check_image_architecture(requirements, use_containers, machine=machine)


def test_multiarch_images_pass_on_arm():
    requirement = ImageRequirement("some_rule", containers.BAMNADO, "option")
    check_image_architecture([requirement], use_containers=True, machine="arm64")


def test_host_architecture_is_detected(monkeypatch):
    monkeypatch.setattr("platform.machine", lambda: "aarch64")
    with pytest.raises(UserFriendlyError):
        check_image_architecture(
            required_images(config(create_dataset=True)), use_containers=True
        )
