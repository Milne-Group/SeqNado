"""Stop early when a selected job needs an image the host CPU cannot run."""

import platform
from collections.abc import Iterable
from typing import Any, NamedTuple

from seqnado import Assay, containers
from seqnado.config.configs import UserFriendlyError

ARM_MACHINES = frozenset({"aarch64", "arm64"})


class ImageRequirement(NamedTuple):
    """A rule the run selects, its image and the config option that selects it."""

    rule: str
    image: str
    option: str


def required_images(config: Any) -> list[ImageRequirement]:
    """Images an assay run selects through optional features.

    Only features whose images may lack an arm64 build are listed.

    Args:
        config: The ``SeqnadoConfig`` of one assay.
    """
    assay_config = config.assay_config
    required = []
    if getattr(assay_config, "create_dataset", False):
        required.append(
            ImageRequirement(
                "dataset_create", containers.QUANTNADO, "assay_config.create_dataset"
            )
        )
    if (
        config.assay == Assay.MCC
        and getattr(assay_config, "call_peaks", False)
        and config.third_party_tools.lanceotron_mcc is not None
    ):
        required.append(
            ImageRequirement(
                "call_mcc_peaks", containers.MCC_PEAKS, "assay_config.call_peaks"
            )
        )
    return required


def check_image_architecture(
    requirements: Iterable[ImageRequirement],
    use_containers: bool,
    machine: str | None = None,
) -> None:
    """Raise if an ARM host would have to run an amd64-only image.

    Args:
        requirements: Images the selected jobs need.
        use_containers: Whether rules run in containers.
        machine: CPU architecture; defaults to that of this host.

    Raises:
        UserFriendlyError: Naming each affected rule, image and config option.
    """
    machine = machine or platform.machine()
    if not use_containers or machine.lower() not in ARM_MACHINES:
        return

    unavailable = [
        f"  rule {r.rule}: image {r.image} (selected by {r.option})"
        for r in requirements
        if r.image in containers.AMD64_ONLY_CONTAINERS
    ]
    if unavailable:
        raise UserFriendlyError(
            f"This run needs images with no {machine} build:\n"
            + "\n".join(unavailable)
            + "\nSet the named options to false, or run on an x86_64 (amd64) host."
        )
