# syntax=docker/dockerfile:1.7
# SeqNado macOS launcher: SeqNado + Apptainer, no bioinformatics tools.
# `seqnado pipeline` and `seqnado genomes build` with `--preset ld` run this
# image when the host has no Apptainer/Singularity (see seqnado/cli/docker_launcher.py).
#
# Build from the repository root, passing the directory that holds exactly one
# SeqNado wheel as the `wheel` build context:
#   docker build -f containers/seqnado/Dockerfile --build-context wheel=dist \
#     -t seqnado:candidate .

# python 3.12.16 on Debian trixie (multi-arch index digest)
FROM python:3.12.16-slim-trixie@sha256:df5f432ededef71dda688441d1e57f631b2427541ac6cce5cf65da41745d3f76 AS base

# Official Apptainer 1.6.1 packages; checksums are the GitHub release asset digests.
FROM base AS apptainer-amd64
ADD --checksum=sha256:d860e47bad0fc271415d68fe8529ad9ab47cb01dc2c23c204aa646174f4a69de \
    https://github.com/apptainer/apptainer/releases/download/v1.6.1/apptainer_1.6.1-trixie+_amd64.deb \
    /tmp/apptainer.deb

FROM base AS apptainer-arm64
ADD --checksum=sha256:7269d5c3648ba28e3712530bea9b7ce64eee6c026fbe939804d8c579ae5ae26d \
    https://github.com/apptainer/apptainer/releases/download/v1.6.1/apptainer_1.6.1-trixie+_arm64.deb \
    /tmp/apptainer.deb

FROM apptainer-${TARGETARCH} AS apptainer

# Export the locked, hashed runtime dependencies from uv.lock.
FROM base AS requirements
# uv 0.14.0
COPY --from=ghcr.io/astral-sh/uv:0.14.0@sha256:63f073253f2826c7776cfd6072c08003422c4ada0ed87c7edc734ad2358f2c7f /uv /usr/local/bin/uv
WORKDIR /src
COPY pyproject.toml uv.lock ./
RUN uv export --frozen --no-dev --no-emit-project -o /requirements.txt

FROM base
COPY --from=apptainer /tmp/apptainer.deb /tmp/apptainer.deb
RUN apt-get update \
    && apt-get install -y --no-install-recommends /tmp/apptainer.deb ca-certificates \
    && rm -rf /var/lib/apt/lists/* /tmp/apptainer.deb

# Without root, Apptainer mounts images with FUSE inside a user namespace. On
# Docker Desktop, running a program from an overlay on such a mount fails with
# "exec ... failed: invalid argument", so use the underlay layer instead.
# Apptainer marks underlay as deprecated: recheck this when raising the version.
RUN sed -i 's/^enable underlay = .*/enable underlay = preferred/' /etc/apptainer/apptainer.conf \
    && grep -qx 'enable underlay = preferred' /etc/apptainer/apptainer.conf

COPY --from=requirements /requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir --require-hashes -r /tmp/requirements.txt \
    && rm /tmp/requirements.txt

COPY --from=wheel *.whl /tmp/wheel/
RUN pip install --no-cache-dir --no-deps /tmp/wheel/*.whl \
    && rm -rf /tmp/wheel \
    && pip check

LABEL org.opencontainers.image.source="https://github.com/Milne-Group/SeqNado"

ENTRYPOINT ["seqnado"]
