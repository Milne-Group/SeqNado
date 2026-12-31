# syntax=docker/dockerfile:1
# seqnado-r: R and Quarto for the DESeq2 report and the spike-in normalisation.
FROM ghcr.io/prefix-dev/pixi:0.84.2-bookworm-slim@sha256:9cca28bce498164cfed3767ab1dee552316b302531061d5e2cc6d8897cbc89d6 AS build

# The environment is installed at the prefix it has in the final image.
WORKDIR /opt/seqnado-env
COPY pixi.toml pixi.lock ./

# Bioconductor data packages are fetched by their post-link scripts, which Pixi
# skips unless told to run them.
RUN pixi config set --global run-post-link-scripts insecure \
    && pixi install --locked

# Some packages (r-base among them) depend on compilers. Nothing is compiled at
# run time, so drop those, their headers, static libraries and bytecode caches.
RUN set -eu; cd /opt/seqnado-env/.pixi/envs/default; \
    rm -rf include lib/gcc libexec/gcc ./*-conda-linux-gnu; \
    find bin -name '*-conda-linux-gnu*' -delete; \
    find bin -xtype l -delete; \
    find . -name '*.a' -delete; \
    find . -name __pycache__ -type d -prune -exec rm -rf {} +

FROM debian:bookworm-20261218-slim@sha256:8fc23199a66929a35c183c2592c022cd5a99f07fd512fc0e1b9cee4b7329fe2c

ARG VERSION=dev
ARG INPUT_HASH=unknown
LABEL org.opencontainers.image.version="${VERSION}" \
      org.opencontainers.image.source="https://github.com/Milne-Group/SeqNado" \
      org.seqnado.input-hash="${INPUT_HASH}"

COPY --from=build /opt/seqnado-env/.pixi/envs/default /opt/seqnado-env/.pixi/envs/default

# `apptainer exec` runs no entrypoint or activation script, so set it all here.
ENV PATH="/opt/seqnado-env/.pixi/envs/default/bin:$PATH" \
    CONDA_PREFIX="/opt/seqnado-env/.pixi/envs/default" \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    QUARTO_CONDA_PREFIX="/opt/seqnado-env/.pixi/envs/default" \
    QUARTO_DENO="/opt/seqnado-env/.pixi/envs/default/bin/deno" \
    QUARTO_DENO_DOM="/opt/seqnado-env/.pixi/envs/default/lib/deno_dom.so" \
    DENO_DOM_PLUGIN="/opt/seqnado-env/.pixi/envs/default/lib/deno_dom.so" \
    QUARTO_PANDOC="/opt/seqnado-env/.pixi/envs/default/bin/pandoc" \
    QUARTO_ESBUILD="/opt/seqnado-env/.pixi/envs/default/bin/esbuild" \
    QUARTO_TYPST="/opt/seqnado-env/.pixi/envs/default/bin/typst" \
    QUARTO_DART_SASS="/opt/seqnado-env/.pixi/envs/default/bin/sass" \
    QUARTO_SHARE_PATH="/opt/seqnado-env/.pixi/envs/default/share/quarto"
