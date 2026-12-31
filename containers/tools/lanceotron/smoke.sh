#!/usr/bin/env bash
# Runs inside the built seqnado-lanceotron image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
want=$(sed -n 's/^lanceotron = "==\(.*\)"$/\1/p' "$here/pixi.toml")
[[ -n "$want" ]] || { echo "no lanceotron pin in $here/pixi.toml" >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

python -c 'import importlib.metadata, sys; print(importlib.metadata.version("lanceotron"))' \
    | grep -Fx "$want" || fail "expected LanceOtron $want"
python -c 'import tensorflow as tf; print("TensorFlow", tf.__version__)'

# 1 Mb of coverage with three enriched sites, and a flat control.
python - <<'PY'
import numpy as np
import pyBigWig

rng = np.random.default_rng(1)
positions = np.arange(1_000_000)
for name, height in (("treatment", 60), ("control", 0)):
    signal = rng.poisson(1.0, positions.size).astype(float)
    for centre in (200_000, 500_000, 800_000):
        signal += rng.poisson(height * np.exp(-(((positions - centre) / 300) ** 2)))
    bigwig = pyBigWig.open(f"{name}.bigWig", "w")
    bigwig.addHeader([("chr1", positions.size)])
    bigwig.addEntries("chr1", 0, values=signal.tolist(), span=1, step=1)
    bigwig.close()
PY
mkdir input no_input
lanceotron callPeaks treatment.bigWig -f no_input --skipheader >run.log 2>&1 || { cat run.log; fail "callPeaks"; }
test -s no_input/treatment_L-tron.bed || { cat run.log; fail "callPeaks found no peaks"; }
lanceotron callPeaksInput treatment.bigWig -i control.bigWig -f input --skipheader >run.log 2>&1 \
    || { cat run.log; fail "callPeaksInput"; }
test -s input/treatment_L-tron.bed || { cat run.log; fail "callPeaksInput found no peaks"; }

echo "seqnado-lanceotron smoke test passed"
