#!/usr/bin/env bash
# Runs inside the built seqnado-meme image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
want=$(sed -n 's/^meme = "==\(.*\)"$/\1/p' "$here/pixi.toml")
[[ -n "$want" ]] || { echo "no meme pin in $here/pixi.toml" >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

meme-chip --version 2>&1 | grep -F "$want" || fail "expected MEME $want"

# 200 sequences of 100 bp, each carrying the same motif.
awk 'BEGIN {
    srand(1)
    split("A C G T", base)
    for (s = 0; s < 200; s++) {
        seq = ""
        for (i = 0; i < 44; i++) seq = seq base[1 + int(rand() * 4)]
        seq = seq "TGACGTCATGCA"
        for (i = 0; i < 44; i++) seq = seq base[1 + int(rand() * 4)]
        printf ">s%d\n%s\n", s, seq
    }
}' >peaks.fa
meme-chip -meme-p 2 -oc out -meme-nmotifs 1 peaks.fa >run.log 2>&1 || { cat run.log; fail "meme-chip"; }
test -s out/summary.tsv || { cat run.log; fail "no summary"; }
test -s out/meme_out/meme.txt || { cat run.log; fail "MEME did not run"; }

echo "seqnado-meme smoke test passed"
