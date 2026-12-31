#!/usr/bin/env bash
# Runs inside the built seqnado-mageck image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
want=$(sed -n 's/^mageck = "==\(.*\)"$/\1/p' "$here/pixi.toml")
[[ -n "$want" ]] || { echo "no mageck pin in $here/pixi.toml" >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

mageck --version 2>&1 | grep -F "$want" || fail "expected mageck $want"

# 100 guides over 25 genes, two control and two treatment samples.
awk 'BEGIN {
    srand(1)
    split("A C G T", base)
    for (g = 0; g < 100; g++) {
        seq = ""
        for (i = 0; i < 20; i++) seq = seq base[1 + int(rand() * 4)]
        printf "sg%d\t%s\tgene%d\n", g, seq, g % 25 > "library.tsv"
        split("c1 c2 t1 t2", sample)
        for (s in sample) {
            n = 20 + int(rand() * 20)
            if (sample[s] ~ /^t/ && g % 25 == 0) n = 1
            file = sample[s] ".fastq"
            for (r = 0; r < n; r++)
                printf "@sg%d_%d\n%s\n+\nIIIIIIIIIIIIIIIIIIII\n", g, r, seq > file
        }
    }
}'
mageck count -l library.tsv -n count --fastq c1.fastq c2.fastq t1.fastq t2.fastq \
    --sample-label c1,c2,t1,t2 --pdf-report >count.log 2>&1 || { cat count.log; fail "mageck count"; }
mageck test -k count.count.txt -t t1,t2 -c c1,c2 -n test --pdf-report >test.log 2>&1 \
    || { cat test.log; fail "mageck test"; }
test -s test.gene_summary.txt || fail "no gene summary"
compgen -G '*.pdf' >/dev/null || { cat count.log test.log; fail "no PDF report"; }
printf 'Samples\tbaseline\ttreated\nc1\t1\t0\nc2\t1\t0\nt1\t1\t1\nt2\t1\t1\n' >design.txt
mageck mle -k count.count.txt -d design.txt -n mle >mle.log 2>&1 || { cat mle.log; fail "mageck mle"; }
test -s mle.gene_summary.txt || fail "no MLE gene summary"

echo "seqnado-mageck smoke test passed"
