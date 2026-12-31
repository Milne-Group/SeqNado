#!/usr/bin/env bash
# Runs inside the built seqnado-macs3 image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
want=$(sed -n 's/^macs3 = "==\(.*\)"$/\1/p' "$here/pixi.toml")
[[ -n "$want" ]] || { echo "no macs3 pin in $here/pixi.toml" >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

macs3 --version 2>&1 | grep -F "$want" || fail "expected macs3 $want"

# Background reads over 1 Mb with three enriched sites.
awk 'BEGIN {
    srand(1)
    for (i = 0; i < 30000; i++) {
        start = i < 6000 ? 200000 * (1 + i % 3) + int(rand() * 400) : int(rand() * 999000)
        printf "chr1\t%d\t%d\tr%d\t0\t%s\n", start, start + 50, i, (rand() < 0.5 ? "+" : "-")
    }
}' >reads.bed
macs3 callpeak -t reads.bed -f BED -g 1e6 -n smoke --nomodel --extsize 200 >run.log 2>&1 \
    || { cat run.log; fail "callpeak"; }
[[ $(wc -l <smoke_peaks.narrowPeak) -ge 3 ]] || { cat run.log; fail "expected at least 3 peaks"; }

echo "seqnado-macs3 smoke test passed"
