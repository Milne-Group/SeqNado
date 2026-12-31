#!/usr/bin/env bash
# Runs inside the built seqnado-sra-tools image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
want=$(sed -n 's/^sra-tools = "==\(.*\)"$/\1/p' "$here/pixi.toml")
[[ -n "$want" ]] || { echo "no sra-tools pin in $here/pixi.toml" >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

for tool in prefetch fasterq-dump; do
    "$tool" --version | grep -F "$want" || fail "expected $tool $want"
done

echo "seqnado-sra-tools smoke test passed"
