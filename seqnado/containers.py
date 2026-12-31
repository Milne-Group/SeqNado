"""Pinned container images used by the SeqNado workflows.

Every container referenced by a Snakemake rule, ``tools.json`` or a workflow
script must be defined here, pinned to an immutable reference: a version tag
or an ``@sha256:`` digest. Floating tags such as ``:latest`` are not allowed.

Why: Snakemake caches each image as a ``.sif`` under ``.snakemake/singularity/``
keyed on the image URI. With a floating tag the URI never changes, so after a
new image is published Snakemake keeps running the stale cached copy against
the updated workflow code. Pinning means each SeqNado release names the exact
images it was tested with, and a new pin gets a new cache entry automatically.

To update an image, change its reference below. SeqNado builds the
``seqnado-*`` images (``seqnado-core``, ``seqnado-r`` and one per tool) under
``ghcr.io/milne-group``, each versioned independently of SeqNado releases; the
other images are published by their own projects. For an image that only publishes ``latest`` (mccnado),
look up the digest of the newly published image, e.g.::

    crane digest ghcr.io/alsmith151/mccnado:latest

and paste it in. ``tests/unit/test_containers.py`` checks that no rule, script
or ``tools.json`` entry uses an image that is not listed here.
"""

from __future__ import annotations

from typing import Final

# Images built by SeqNado, for amd64 and arm64.
# TODO: these are version tags only until the images are published. Replace each
# with the ``@sha256:`` digest of its multi-arch OCI index (no tag, Apptainer
# 1.3 does not support tag@digest) and record the version in a comment beside it.

# Shared command-line tools and Python script dependencies (most rules).
SEQNADO_CORE: Final[str] = "docker://ghcr.io/milne-group/seqnado-core:1.0.0"
# R, Quarto, DESeq2 and edgeR: the DESeq2 report and spike-in normalisation.
SEQNADO_R: Final[str] = "docker://ghcr.io/milne-group/seqnado-r:1.0.0"
# One tool per image, tagged <tool version>-<build>.
LANCEOTRON: Final[str] = "docker://ghcr.io/milne-group/seqnado-lanceotron:1.2.7-0"
MACS2: Final[str] = "docker://ghcr.io/milne-group/seqnado-macs2:2.2.9.1-0"
MACS3: Final[str] = "docker://ghcr.io/milne-group/seqnado-macs3:3.0.3-0"
MAGECK: Final[str] = "docker://ghcr.io/milne-group/seqnado-mageck:0.5.9.5-0"
MEME: Final[str] = "docker://ghcr.io/milne-group/seqnado-meme:5.5.9-0"
SRA_TOOLS: Final[str] = "docker://ghcr.io/milne-group/seqnado-sra-tools:3.2.1-0"

# Independently versioned tool images.
# MCC peaks v0.2.0. Apptainer 1.3 does not support tag@digest references.
MCC_PEAKS: Final[str] = (
    "docker://ghcr.io/alsmith151/mcc-peaks"
    "@sha256:b3a9e4a322e38b934874db5d3025a2b0fe65a10be57aca2a996f80ae54943d5c"
)
BAMNADO: Final[str] = "docker://ghcr.io/alsmith151/bamnado:0.9.0"
MCCNADO: Final[str] = (
    "docker://ghcr.io/alsmith151/mccnado"
    "@sha256:bcc9deb2c21a912e8e5afd1ebd0b7719a140f50ed850cd072bc7b34c4a5aa8ba"
)
# Pinned by digest (= v0.4.9): the image reports `quantnado --version` as
# 0.0.0, so tag-based version detection is unreliable for it anyway.
QUANTNADO: Final[str] = (
    "docker://ghcr.io/milne-group/quantnado"
    "@sha256:b07a8d5d26d49fbe4baa4072735aae9bf30884b854f7735d2b15a8531e39c7f9"
)

PLOTNADO: Final[str] = "docker://ghcr.io/alsmith151/plotnado:0.3.3"

#: All images SeqNado may run, keyed by constant name.
ALL_CONTAINERS: Final[dict[str, str]] = {
    name: value
    for name, value in dict(globals()).items()
    if name.isupper() and isinstance(value, str) and "://" in value
}

#: Images still on a floating tag. Must stay empty apart from known exceptions.
UNPINNED_ALLOWLIST: Final[frozenset[str]] = frozenset()

#: Images published without an arm64 build. An arm64 host cannot run a job that
#: needs one of these; see ``seqnado/workflow/helpers/architecture.py``.
AMD64_ONLY_CONTAINERS: Final[frozenset[str]] = frozenset({MCC_PEAKS, QUANTNADO})
