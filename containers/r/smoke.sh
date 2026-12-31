#!/usr/bin/env bash
# Runs inside the built seqnado-r image (not copied into it):
#   apptainer exec <image> bash smoke.sh <repository root>
# Renders the RNA-seq report and runs the DESeq2 and edgeR spike-in
# normalisation scripts on small synthetic counts. Needs network access:
# msigdbr downloads the gene sets when the report is rendered.
set -euo pipefail

repo=${1:-$(cd "$(dirname "$0")/../.." && pwd)}
repo=$(cd "$repo" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

echo "== versions"
quarto --version
Rscript -e 'cat(R.version.string, "\n"); for (p in c("DESeq2", "edgeR")) cat(p, format(packageVersion(p)), "\n")'

cat >synthetic.R <<'R'
suppressPackageStartupMessages(library(org.Hs.eg.db))
set.seed(1)
samples <- paste0(rep(c("control", "treated"), each = 3), "-rep", 1:3)
genes <- c(sample(keys(org.Hs.eg.db, keytype = "SYMBOL"), 2000), "AmpR_seq", "Cas9_5p_seq", "Cas9_3p_seq")
means <- runif(length(genes), 20, 2000)
counts <- sapply(seq_along(samples), function(i) {
  fold <- if (i > 3) c(rep(4, 100), rep(0.25, 100), rep(1, length(genes) - 200)) else 1
  rnbinom(length(genes), mu = means * fold, size = 10)
})
colnames(counts) <- paste0("seqnado_output/rna/aligned/", samples, ".bam")
table <- data.frame(Geneid = genes, Chr = "chr1", Start = 1, End = 1000, Strand = "+",
                    Length = 1000, counts, check.names = FALSE)
write.table(table, "read_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
group <- rep(c("control", "treated"), each = 3)
write.csv(data.frame(sample_id = samples, r1 = "x_R1.fastq.gz", r2 = "x_R2.fastq.gz",
                     group = group, deseq2 = as.integer(group == "treated")),
          "metadata.csv", row.names = FALSE)
R
Rscript synthetic.R

echo "== DESeq2 report"
sed -e 's/{{project_name}}/smoke/' -e 's/{{username}}/smoke/' \
    "$repo/seqnado/data/deseq2.qmd.jinja" >deseq2_smoke.qmd
cat >params.yml <<YML
spikein_genes: [AmpR_seq, Cas9_5p_seq, Cas9_3p_seq]
size_factors_out: $work/size_factors.json
de_dir: $work/deseq2_results/
counts: $work/read_counts.tsv
metadata: $work/metadata.csv
YML
quarto render deseq2_smoke.qmd --no-cache --output deseq2_smoke.html \
    --log quarto.log --execute-params params.yml >render.log 2>&1 \
    || { cat render.log; fail "quarto render"; }
test -s deseq2_smoke.html || fail "no report written"
test -s size_factors.json || fail "no size factors written"
compgen -G 'deseq2_results/DEseq2_*.csv' >/dev/null || fail "no DESeq2 results written"

echo "== spike-in normalisation scripts"
# Stand-in for the object Snakemake injects into `script:` rules.
cat >run_script.R <<'R'
args <- commandArgs(trailingOnly = TRUE)
setClass("Snakemake", representation(input = "list", output = "list", params = "list", log = "list"))
snakemake <- new("Snakemake",
  input = list("read_counts.tsv", "metadata.csv"),
  output = list(normalisation_factors = paste0(args[2], ".json"),
                normalisation_table = paste0(args[2], ".tsv")),
  params = list(bam_dir = ".", spikein_genes = c("AmpR_seq", "Cas9_5p_seq", "Cas9_3p_seq")),
  log = list(paste0(args[2], ".log")))
source(args[1])
R
for method in deseq edger; do
    Rscript run_script.R "$repo/seqnado/workflow/scripts/calculate_spikein_norm_factors_$method.R" "$method" \
        || { cat "$method.log"; fail "$method script"; }
    test -s "$method.json" || fail "$method wrote no factors"
    [[ $(wc -l <"$method.tsv") -eq 7 ]] || fail "$method: expected 6 samples"
done

echo "seqnado-r smoke test passed"
