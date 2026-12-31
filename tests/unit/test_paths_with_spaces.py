"""Project and reference paths may contain spaces, e.g. "/Users/me/My Project/run 1"."""

from __future__ import annotations

import ast
import os
import re
import shlex
import subprocess
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pytest
from snakemake.utils import format as snakemake_format

from seqnado.config.configs import UserFriendlyError
from seqnado.workflow.helpers.paths import (
    check_fastq_screen_config,
    check_output_dir,
    check_qualimap_annotation,
)

WORKFLOW = Path(__file__).parents[2] / "seqnado" / "workflow"
RULES = WORKFLOW / "rules"
SMK_FILES = sorted(RULES.rglob("*.smk"))

# Placeholders filled from the genome config, tool databases or the installed package
EXTERNAL = [
    "params.index", "params.gtf", "params.blacklist", "params.db", "params.fasta",
    "params.chrom_sizes", "params.chromosome_sizes", "params.genome_chrom_sizes",
    "params.sgrna_library", "params.known_db", "params.meme_chip_db", "params.script",
    "params.genome", "input.annotation", "input.chrom_sizes", "input.genes",
    "input.genome",
]  # fmt: skip
# Rules whose every path is below an absolute directory chosen by the user
ABSOLUTE_FILES = {"genomes/build_index.smk", "genomes/download.smk", "geo/download.smk"}
ABSOLUTE = r"input(\.\w+)?|output(\.\w+)?|log|params\.(prefix|gz|outdir)"


def shell_blocks(smk_file: Path) -> list[str]:
    """The text of every `shell:` block in a rule file."""
    return re.findall(
        r'^[ \t]*shell:(?:\s|#[^\n]*)*f?"""(.*?)"""',
        smk_file.read_text(),
        flags=re.M | re.S,
    )


def unquoted(block: str, names: str) -> list[str]:
    """Placeholders that are neither formatted with :q nor inside double quotes."""
    found = []
    for line in block.replace("{{", "{").replace("}}", "}").splitlines():
        for match in re.finditer(r"(?<!\$)\{(%s)\}" % names, line):
            if line[: match.start()].count('"') % 2 == 0:
                found.append(match[0])
    return found


@pytest.mark.unit
@pytest.mark.parametrize("smk_file", SMK_FILES, ids=lambda p: str(p.relative_to(RULES)))
def test_shell_blocks_quote_paths_that_can_contain_spaces(smk_file: Path):
    relative = smk_file.relative_to(RULES).as_posix()
    names = [re.escape(name) for name in EXTERNAL]
    if relative == "mcc/interactions.smk":
        names.remove(re.escape("params.genome"))  # a genome name, not a path
    if relative == "mcc/map_to_viewpoints.smk":
        names.append(r"input\.bed")  # the user's viewpoints file
    if relative in ABSOLUTE_FILES:
        names.append(ABSOLUTE)

    for block in shell_blocks(smk_file):
        assert unquoted(block, "|".join(names)) == []
        # A realpath contains the project directory, so must stay one word
        for match in re.finditer(r"(.)\$\(realpath", block):
            assert match[1] in '="', f"unquoted realpath in {relative}"
        assert not re.search(r"\$\(dirname \$\w+\)", block)
        # Trim Galore makes --output_dir absolute and uses it unquoted
        if "trim_galore" in block:
            assert "--output_dir" not in block


def test_static_check_sees_unquoted_paths():
    assert unquoted("bowtie2 -x {{params.index}} -U {input}", r"params\.index") == [
        "{params.index}"
    ]
    assert unquoted('cp "{params.index}" {params.index:q}', r"params\.index") == []


@pytest.fixture
def project(tmp_path: Path) -> Path:
    path = tmp_path / "My Project" / "run 1"
    (path / "bin").mkdir(parents=True)
    # Rules run in Linux containers: GNU realpath accepts a missing last component
    stub(
        path,
        "realpath",
        f"exec {sys.executable} -c "
        "'import os, sys; print(os.path.realpath(sys.argv[1]))' \"$1\"\n",
    )
    return path


def stub(project: Path, name: str, script: str) -> None:
    executable = project / "bin" / name
    executable.write_text("#!/usr/bin/env bash\n" + textwrap.dedent(script))
    executable.chmod(0o755)


def run(project: Path, args: list[str]) -> subprocess.CompletedProcess:
    env = dict(os.environ, PATH=f"{project / 'bin'}{os.pathsep}{os.environ['PATH']}")
    result = subprocess.run(args, cwd=project, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def run_shell(project: Path, rule_file: str, rule: str, **namespaces) -> None:
    """Format a rule's shell block as Snakemake does and run it."""
    text = (RULES / rule_file).read_text()
    section = re.split(rf"^rule {rule}:", text, flags=re.M)[1]
    template = re.search(r'shell:\s*f?"""(.*?)"""', section, flags=re.S)[1]
    template = ast.literal_eval(f'"""{template}"""')  # as Python reads the rule
    command = snakemake_format(template, **namespaces)
    run(project, ["bash", "-c", "set -euo pipefail; " + command])


@pytest.mark.snakemake
@pytest.mark.parametrize("paired", [True, False], ids=["paired", "single"])
def test_trimming_in_a_directory_with_spaces(project: Path, paired: bool):
    # Like Trim Galore: writes to the current directory, and would break on the
    # absolute path it derives from --output_dir
    stub(
        project,
        "trim_galore",
        """
        while [ $# -gt 0 ]; do
            case "$1" in
                --output_dir) echo "cannot create $PWD" >&2; exit 1 ;;
                --basename) name=$2; shift 2 ;;
                --cores) shift 2 ;;
                --paired) paired=1; shift ;;
                *) [ -f "$1" ] || exit 1; shift ;;
            esac
        done
        if [ -n "${paired:-}" ]; then touch "${name}_val_1.fq.gz" "${name}_val_2.fq.gz"
        else touch "${name}_trimmed.fq.gz"; fi
        """,
    )
    suffixes = ["_1", "_2"] if paired else [""]
    fastqs = project / "seqnado_output" / "atac" / "fastqs"
    fastqs.mkdir(parents=True)
    for suffix in suffixes:
        (fastqs / f"s{suffix}.fastq.gz").touch()
    targets = [f"seqnado_output/atac/trimmed/s{suffix}.fastq.gz" for suffix in suffixes]
    (project / "Snakefile").write_text(
        textwrap.dedent(
            f"""
            from types import SimpleNamespace as N
            from seqnado import containers as CONTAINERS

            OUTPUT_DIR = "seqnado_output/atac"
            SCALE_RESOURCES = 1
            CONFIG = N(third_party_tools=N(trim_galore=N(
                trim=N(threads=1, command_line_arguments=""))))

            include: {str(RULES / "fastq" / "trim.smk")!r}
            """
        )
    )

    run(
        project,
        [sys.executable, "-m", "snakemake", "-c1", "--notemp", "--", *targets],
    )

    assert all((project / target).is_file() for target in targets)


def test_seacr_in_a_directory_with_spaces(project: Path):
    # SEACR expands its arguments unquoted
    stub(project, "SEACR_1.3.sh", "[ -f $1 ] && echo chr1 1 9 > $5.$4.bed\n")
    for directory in ("bedgraphs", "peaks", "logs"):
        (project / directory).mkdir()
    (project / "bedgraphs/s.bedGraph").write_text("chr1\t1\t9\t2\n")

    run_shell(
        project,
        "peaks/default.smk",
        "call_peaks_seacr",
        input=SimpleNamespace(treatment="bedgraphs/s.bedGraph"),
        output=SimpleNamespace(
            peaks="peaks/s.bed",
            seacr="peaks/s_seacr.txt",
            noM="bedgraphs/s.nochrM.bedGraph",
        ),
        params=SimpleNamespace(
            prefix="peaks/s.bed", threshold=0.01, norm="non", stringency="stringent"
        ),
        log="logs/s.log",
    )

    assert (project / "peaks/s.bed").read_text().startswith("chr1")


def test_macs3_in_a_directory_with_spaces(project: Path):
    stub(
        project,
        "macs3",
        """
        while [ $# -gt 0 ]; do
            case "$1" in
                -t) [ -f "$2" ] || exit 1; shift ;;
                -n) printf 'chr1\\t1\\t9\\n' > "$2_peaks.narrowPeak"; shift ;;
            esac
            shift
        done
        """,
    )
    (project / "aligned").mkdir()
    (project / "aligned/s.bam").touch()

    run_shell(
        project,
        "peaks/default.smk",
        "call_peaks_macs3_no_input",
        input=SimpleNamespace(treatment="aligned/s.bam"),
        output=SimpleNamespace(peaks="peaks/s.bed"),
        params=SimpleNamespace(
            basename="peaks/s", options="", narrow_peak="peaks/s_peaks.narrowPeak"
        ),
        log="logs/s.log",
    )

    assert (project / "peaks/s.bed").read_text() == "chr1\t1\t9\n"


def test_deseq2_report_in_a_directory_with_spaces(project: Path):
    stub(project, "quarto", '[ -f "$2" ] && touch report.html\n')
    (project / "report.qmd").touch()

    run_shell(
        project,
        "differential/rna.smk",
        "deseq2_report_rnaseq",
        input=SimpleNamespace(qmd="report.qmd", yml="params.yml"),
        output=SimpleNamespace(deseq2="report.html"),
        log="deseq2.log",
    )

    assert (project / "report.html").is_file()


@pytest.mark.parametrize(
    "rule,tool,database",
    [
        ("motif_meme_chip", "meme-chip", "meme_chip_db"),
        ("motif_homer", "findMotifsGenome.pl", "known_db"),
    ],
)
@pytest.mark.parametrize("with_database", [True, False])
def test_motif_commands_keep_paths_whole(
    project: Path, rule: str, tool: str, database: str, with_database: bool
):
    stub(project, tool, 'printf "%s\\n" "$@"\n')
    peaks = project / "peaks.bed"
    peaks.write_text(">chr1\n")
    genome = str(project / "my genome.fa")
    db = str(project / "my motifs.meme") if with_database else ""

    run_shell(
        project,
        "motifs/motif.smk",
        rule,
        input=SimpleNamespace(peaks="peaks.bed", fasta="peaks.bed"),
        output=SimpleNamespace(touch="done"),
        params=SimpleNamespace(
            genome=genome,
            homer_dir="out/",
            meme_dir="out/",
            preparsed_dir="preparsed",
            homer_params=" -size 200 -nomotif",
            meme_chip_params=" -nmeme 300",
            **{database: db},
        ),
        threads=1,
        log="motif.log",
    )

    args = (project / "motif.log").read_text().splitlines()
    assert (genome in args) == (rule == "motif_homer")
    assert (db in args) == with_database
    assert {"-size", "200", "-nomotif"} <= set(args) or {"-nmeme", "300"} <= set(args)


@pytest.mark.snakemake
@pytest.mark.parametrize("spikein", [None, "spk"], ids=["single", "composite"])
def test_genome_build_commands_keep_paths_whole(project: Path, spikein: str | None):
    fasta, gtf = project / "my genome.fa", project / "my genes.gtf"
    fasta.write_text(">chr1\nACGT\n")
    gtf.write_text("")
    config = ["genome=custom", f"output_dir={project / 'genome build'}", "threads=1"]
    config += [f"fasta_path={fasta}", f"gtf_path={gtf}"]
    if spikein:
        config += [f"spikein={spikein}"]
        config += [f"spikein_fasta_path={fasta}", f"spikein_gtf_path={gtf}"]

    result = run(
        project,
        [sys.executable, "-m", "snakemake", "-c1", "-n", "-p"]
        + ["--snakefile", str(WORKFLOW / "Snakefile_genome"), "--config", *config],
    )

    # Dry-run output indents each shell command by four spaces or more
    commands = [line for line in result.stdout.splitlines() if "My Project" in line]
    commands = [line.strip() for line in commands if re.match(r" {8}", line)]
    assert "bowtie2-build" in result.stdout
    assert len(commands) > 5
    for command in commands:
        if command.startswith("echo "):
            continue
        for token in shlex.split(command.rstrip("\\ ;")):
            assert not token.endswith("/My"), command
            assert not token.startswith("Project/"), command


def test_output_dir_with_spaces_is_rejected():
    check_output_dir("seqnado_output/atac")
    with pytest.raises(UserFriendlyError, match="output_dir"):
        check_output_dir("/data/My Project/out")


def test_gtf_with_spaces_is_rejected_for_qualimap():
    check_qualimap_annotation(Path("/ref/genes.gtf"))
    check_qualimap_annotation(None)
    with pytest.raises(UserFriendlyError, match="Qualimap"):
        check_qualimap_annotation(Path("/My Refs/genes.gtf"))


@pytest.mark.parametrize(
    "line,rejected",
    [
        ("DATABASE\thg38\t/idx/hg38", False),
        ("DATABASE\thg38\t/idx/hg38\t--local", False),
        ("DATABASE\thg38\t/My Refs/hg38", True),
        ('DATABASE\thg38\t"/My Refs/hg38"', True),
    ],
)
def test_fastq_screen_index_with_spaces_is_rejected(
    tmp_path: Path, line: str, rejected: bool
):
    config = tmp_path / "my screen.conf"
    config.write_text(f"THREADS\t8\n{line}\n")
    if rejected:
        with pytest.raises(UserFriendlyError, match="FastQ Screen"):
            check_fastq_screen_config(config)
    else:
        check_fastq_screen_config(config)


class TestApptainerPrefix:
    """Snakemake does not quote the image path in `apptainer exec`."""

    @staticmethod
    def prefix(monkeypatch, cwd: str, *args: str, cachedir: str | None = None):
        from snakemake.cli import parse_args

        from seqnado.cli.snakemake_builder import _set_apptainer_prefix

        monkeypatch.delenv("APPTAINER_CACHEDIR", raising=False)
        monkeypatch.setenv("HOME", "/home/me")
        if cachedir:
            monkeypatch.setenv("APPTAINER_CACHEDIR", cachedir)
        _, parsed = parse_args(["--snakefile", "Snakefile", *args])
        before = parsed.apptainer_prefix
        _set_apptainer_prefix(parsed, cwd)
        return before, parsed.apptainer_prefix

    def test_moved_out_of_a_directory_with_spaces(self, monkeypatch):
        _, after = self.prefix(monkeypatch, "/My Project", "--use-apptainer")
        assert after == "/home/me/.cache/seqnado/apptainer"

    @pytest.mark.parametrize(
        "cwd,args,cachedir",
        [
            ("/project", ["--use-apptainer"], None),
            ("/My Project", [], None),
            ("/My Project", ["--use-apptainer", "--apptainer-prefix", "/img"], None),
            ("/My Project", ["--use-apptainer"], "/scratch/cache"),
        ],
        ids=["no spaces", "no containers", "user prefix", "cache dir"],
    )
    def test_otherwise_unchanged(self, monkeypatch, cwd, args, cachedir):
        before, after = self.prefix(monkeypatch, cwd, *args, cachedir=cachedir)
        assert after == before

    def test_explicit_prefix_with_spaces_is_an_error(self, monkeypatch):
        with pytest.raises(UserFriendlyError, match="APPTAINER_CACHEDIR"):
            self.prefix(
                monkeypatch, "/project", "--use-apptainer", cachedir="/My Cache"
            )
