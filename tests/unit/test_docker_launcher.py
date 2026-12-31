"""Unit tests for the macOS (Docker) launcher. Docker itself is mocked."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest
from typer.testing import CliRunner

from seqnado.cli import docker_launcher as launcher
from seqnado.cli.app import app
from seqnado.config.configs import UserFriendlyError


@pytest.fixture
def layout(tmp_path, monkeypatch):
    """A project, a fake account home and inputs outside both."""
    tmp_path = tmp_path.resolve()
    home = tmp_path / "home"
    project = tmp_path / "my project"
    external = tmp_path / "external data"
    for directory in (home, project, external):
        directory.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(launcher, "_account_home", lambda: home)
    for name in (launcher.IN_LAUNCHER_ENV, launcher.IMAGE_ENV, launcher.VOLUME_ENV,
                 "SEQNADO_CONFIG", "SEQNADO_MCC_VIEWPOINTS"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.chdir(project)
    return home, project, external


def _file(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _which(*available):
    return lambda name: f"/usr/bin/{name}" if name in available else None


@pytest.mark.parametrize(
    "preset,profile,found,inside,expected",
    [
        ("ld", None, ("docker",), False, True),
        ("LD", None, (), False, True),
        ("ls", None, (), False, False),
        ("ld", Path("p"), (), False, False),
        ("ld", None, ("apptainer",), False, False),
        ("ld", None, ("singularity",), False, False),
        ("ld", None, (), True, False),
    ],
)
def test_should_dispatch(layout, monkeypatch, preset, profile, found, inside, expected):
    monkeypatch.setattr(launcher.shutil, "which", _which(*found))
    if inside:
        monkeypatch.setenv(launcher.IN_LAUNCHER_ENV, "1")
    assert launcher.should_dispatch(preset, profile) is expected


@pytest.mark.parametrize("version", ["1.2.0", "1.2.0rc1", "1.2.0.post1"])
def test_release_version_is_the_image_tag(layout, monkeypatch, version):
    monkeypatch.setattr(launcher, "package_version", lambda _: version)
    assert launcher.resolve_image() == f"ghcr.io/milne-group/seqnado:{version}"


@pytest.mark.parametrize("version", ["1.1.1.dev6", "1.2.0+local"])
def test_unreleased_version_needs_a_local_image(layout, monkeypatch, version):
    monkeypatch.setattr(launcher, "package_version", lambda _: version)
    with pytest.raises(UserFriendlyError, match=launcher.IMAGE_ENV):
        launcher.resolve_image()
    monkeypatch.setenv(launcher.IMAGE_ENV, "seqnado:candidate")
    assert launcher.resolve_image() == "seqnado:candidate"


def test_fastq_symlink_chain_is_mounted_read_only(layout):
    _, project, external = layout
    real = _file(external / "store" / "a.fastq.gz")
    middle = external / "links" / "a.fastq.gz"
    middle.parent.mkdir()
    middle.symlink_to(Path("..") / "store" / "a.fastq.gz")
    (project / "fastqs").mkdir()
    (project / "fastqs" / "a_R1.fastq.gz").symlink_to(middle)

    mounts = launcher.collect_mounts(project, [])

    assert mounts == {project: True, middle.parent: False, real.parent: False}


def test_linked_output_directory_is_writable(layout):
    _, project, external = layout
    scratch = external / "scratch"
    scratch.mkdir()
    (project / "seqnado_output").symlink_to(scratch)
    assert launcher.collect_mounts(project, [])[scratch] is True


def test_paths_from_configs_samplesheet_and_genome_config(layout):
    home, project, external = layout
    index = external / "bt2"
    _file(index / "hg38.1.bt2")
    gtf = _file(external / "anno" / "genes.gtf")
    fastq = _file(external / "reads dir" / "s_R1.fastq.gz")
    screen_db = external / "screen"
    _file(screen_db / "mm39.1.bt2")
    other_genome = _file(external / "other" / "chrom.sizes")
    conf = _file(home / ".config/seqnado/fastq_screen.conf", f"DATABASE Mouse {screen_db}/mm39\n")
    _file(home / ".config/seqnado/genome_config.json", f'{{"x": {{"chromosome_sizes": "{other_genome}"}}}}')
    _file(project / "metadata_rna.csv", f"sample_id,r1\ns,{fastq}\n")
    _file(
        project / "config_rna.yaml",
        f'genome:\n  index:\n    prefix: {index}/hg38\n  gtf: "{gtf}"\n'
        f"  blacklist: {external}/missing.bed\nqc:\n  config: {conf}\n",
    )

    mounts = launcher.collect_mounts(project, ["pipeline", "rna"])

    expected = {index, gtf.parent, fastq.parent, screen_db, other_genome.parent, conf.parent}
    assert expected <= set(mounts)
    assert not any(mounts[p] for p in expected)
    assert home not in mounts


def test_external_configfile_profile_and_directory(layout):
    home, project, external = layout
    scratch = external / "tmp space"
    scratch.mkdir()
    workdir = external / "work"
    workdir.mkdir()
    config = _file(external / "configs" / "config.yaml", "a: 1\n")
    _file(
        home / ".config/snakemake/profile_local_docker/config.v8+.yaml",
        f"""apptainer-args: '--bind "{scratch}":/scratch'\n""",
    )
    mounts = launcher.collect_mounts(
        project, ["--configfile=../external data/configs/config.yaml", "--directory", str(workdir)]
    )
    assert mounts[config.parent] is False
    assert mounts[scratch] is False
    assert mounts[workdir] is True


def test_home_is_never_mounted(layout):
    home, project, _ = layout
    loose = _file(home / "a.fastq.gz")
    (project / "a_R1.fastq.gz").symlink_to(loose)
    (project / "home_link").symlink_to(home)
    mounts = launcher.collect_mounts(project, [str(home)])
    assert home not in mounts and home.parent not in mounts
    assert mounts[loose] is False


def test_project_cannot_be_home(layout):
    home, _, _ = layout
    with pytest.raises(UserFriendlyError, match="project directory"):
        launcher.collect_mounts(home, [])


def test_bind_path_keeps_spaces_and_marks_read_only():
    mounts = {Path("/a b"): True, Path("/c d"): False}
    assert launcher.bind_path(mounts) == "/a b:/a b,/c d:/c d:ro"


@pytest.mark.parametrize("name", ["a,b", "a:b", 'a"b'])
def test_unmountable_paths_are_rejected(name):
    with pytest.raises(UserFriendlyError, match="comma, colon or double quote"):
        launcher.bind_path({Path("/data") / name: False})


def test_run_argv(layout, monkeypatch):
    home, project, external = layout
    (home / ".config/seqnado").mkdir(parents=True)
    monkeypatch.setattr(launcher.os, "getuid", lambda: 501)
    monkeypatch.setattr(launcher.os, "getgid", lambda: 20)
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "do-not-pass")
    args = ["pipeline", "rna", "--preset", "ld", "-c", "4", "--config", "x=a b; echo $HOME"]

    command = launcher.build_run_argv(
        "img:1", args, project, {project: True, external: False}, external, "vol", False
    )

    image = command.index("img:1")
    assert command[image + 1 :] == args
    assert command[command.index("-w") + 1] == str(project)
    assert command[command.index("--user") + 1] == "501:20"
    assert "--privileged" not in command and "--platform" not in command
    assert "type=volume,source=vol,target=/seqnado-home" in command
    assert f"type=bind,source={project},target={project}" in command
    assert f"type=bind,source={external},target={external},readonly" in command
    assert f"type=bind,source={home}/.config/seqnado,target=/seqnado-home/.config/seqnado,readonly" in command
    env = dict(command[i + 1].split("=", 1) for i, a in enumerate(command) if a == "-e")
    assert env[launcher.IN_LAUNCHER_ENV] == "1"
    assert env["HOME"] == "/seqnado-home"
    assert env["APPTAINER_CACHEDIR"].startswith("/seqnado-home/")
    assert env["APPTAINER_BINDPATH"] == f"{project}:{project},{external}:{external}:ro"
    assert "do-not-pass" not in " ".join(command)


class _FakeDocker:
    def __init__(self, monkeypatch, exit_code=0, fail=(), memory="8000000000"):
        self.calls, self.launched = [], []
        self.exit_code, self.fail, self.memory = exit_code, fail, memory
        monkeypatch.setattr(launcher.shutil, "which", _which("docker"))
        monkeypatch.setattr(launcher.subprocess, "run", self.run)
        monkeypatch.setattr(launcher.subprocess, "Popen", self.popen)

    def run(self, command, **kwargs):
        self.calls.append(command)
        code = 1 if command[1] in self.fail else 0
        return subprocess.CompletedProcess(command, code, stdout=self.memory, stderr="boom")

    def popen(self, command):
        self.launched.append(command)
        fake = self

        class Process:
            def wait(self):
                return fake.exit_code

        return Process()


@pytest.mark.parametrize("code,expected", [(0, 0), (1, 1), (42, 42), (-9, 137)])
def test_exit_code_is_preserved(layout, monkeypatch, code, expected):
    monkeypatch.setenv(launcher.IMAGE_ENV, "img:1")
    fake = _FakeDocker(monkeypatch, exit_code=code)
    assert launcher.launch(["pipeline", "rna"]) == expected
    assert len(fake.launched) == 1
    assert ["docker", "pull", "img:1"] not in fake.calls
    assert any(c[:3] == ["docker", "info", "--format"] for c in fake.calls) is (expected == 137)


def test_missing_image_is_pulled(layout, monkeypatch):
    monkeypatch.setenv(launcher.IMAGE_ENV, "img:1")
    fake = _FakeDocker(monkeypatch, fail=("image",))
    launcher.launch(["pipeline", "rna"])
    assert ["docker", "pull", "img:1"] in fake.calls


@pytest.mark.parametrize(
    "fail,message",
    [(("version",), "daemon"), (("image", "pull"), "Could not pull"), (("run",), "volume")],
)
def test_docker_failures(layout, monkeypatch, fail, message):
    monkeypatch.setenv(launcher.IMAGE_ENV, "img:1")
    fake = _FakeDocker(monkeypatch, fail=fail)
    with pytest.raises(UserFriendlyError, match=message):
        launcher.launch(["pipeline", "rna"])
    assert not fake.launched


def test_missing_docker(layout, monkeypatch):
    monkeypatch.setattr(launcher.shutil, "which", _which())
    with pytest.raises(UserFriendlyError, match="Docker Desktop"):
        launcher.launch(["pipeline", "rna"])


@pytest.mark.parametrize("oom_kills,reported", [(1, True), (0, False)])
def test_out_of_memory_report_inside_launcher(layout, monkeypatch, oom_kills, reported):
    _, _, external = layout
    events = _file(external / "memory.events", f"oom 0\noom_kill {oom_kills}\n")
    messages = []
    monkeypatch.setattr(launcher.logger, "error", messages.append)
    monkeypatch.setenv(launcher.IN_LAUNCHER_ENV, "1")
    launcher.report_out_of_memory(events)
    assert bool(messages) is reported
    if reported:
        assert "Settings > Resources > Memory" in messages[0]


def test_pipeline_command_passes_original_tokens(layout, monkeypatch):
    seen = []
    monkeypatch.setattr(launcher, "should_dispatch", lambda preset, profile: True)
    monkeypatch.setattr(launcher, "launch", lambda args, **_: seen.append(args) or 3)
    monkeypatch.setattr("seqnado.cli.commands.pipeline.require_snakemake", lambda: None)
    args = ["pipeline", "rna", "--preset", "ld", "-c", "2", "-n", "--config", "a=b c"]

    result = CliRunner().invoke(app, args)

    assert result.exit_code == 3, result.output
    assert seen == [args]


def test_docker_runs_with_the_packaged_seccomp_profile():
    option = launcher.DOCKER_SECURITY_ARGS[1]
    assert option == f"seccomp={launcher.SECCOMP_PROFILE}"
    assert "--privileged" not in launcher.DOCKER_SECURITY_ARGS
    assert "--cap-add" not in launcher.DOCKER_SECURITY_ARGS
    for name in ("LICENSE", "NOTICE.md"):
        assert (launcher.SECCOMP_PROFILE.parent / name).is_file()


def test_seccomp_profile_only_adds_what_apptainer_needs():
    profile = json.loads(launcher.SECCOMP_PROFILE.read_text())
    assert profile["defaultAction"] == "SCMP_ACT_ERRNO"
    unconditional = [
        rule
        for rule in profile["syscalls"]
        if rule["action"] == "SCMP_ACT_ALLOW"
        and not any(rule.get(key) for key in ("args", "includes", "excludes"))
    ]
    assert sorted(unconditional[-1]["names"]) == ["mount", "setns", "umount2", "unshare"]
    allowed = {name for rule in unconditional for name in rule["names"]}
    blocked = {"bpf", "keyctl", "perf_event_open", "userfaultfd", "io_uring_setup"}
    assert not allowed & blocked


def test_writable_output_outside_the_project(layout):
    _, project, external = layout
    fasta = _file(external / "ref" / "genome.fa")
    output = external / "built"
    output.mkdir()
    mounts = launcher.collect_mounts(
        project, ["--fasta", str(fasta), "--outdir", str(output)], writable=[output]
    )
    assert mounts[output] is True
    assert mounts[fasta.parent] is False


def test_output_through_a_symlink_is_mounted_under_both_names(layout):
    _, project, external = layout
    (external / "real").mkdir()
    link = external / "link"
    link.symlink_to(external / "real")
    mounts = launcher.collect_mounts(project, [], writable=[link])
    assert mounts[link] is True and mounts[external / "real"] is True


@pytest.mark.parametrize("output", ["home", "parent", "/etc/genomes"])
def test_wide_or_system_output_is_refused(layout, output):
    home, project, _ = layout
    path = {"home": home, "parent": home.parent}.get(output, Path(output))
    with pytest.raises(UserFriendlyError, match="Cannot write to"):
        launcher.collect_mounts(project, [], writable=[path])


@pytest.mark.parametrize("write_config", [True, False])
def test_genome_config_is_writable_only_when_asked(layout, write_config):
    home, project, _ = layout
    (home / ".config/seqnado").mkdir(parents=True)
    command = launcher.build_run_argv(
        "img", [], project, {project: True}, project, "vol", False, write_config
    )
    mount = (
        f"type=bind,source={home}/.config/seqnado,target=/seqnado-home/.config/seqnado"
    )
    assert (mount in command) is write_config
    assert (f"{mount},readonly" in command) is not write_config


def test_new_genome_config_directory_is_created(layout):
    home, _, _ = layout
    launcher._prepare_genome_config()
    assert (home / ".config/seqnado").is_dir()


def test_relative_genome_config_symlink_is_refused(layout):
    home, _, _ = layout
    (home / ".config/seqnado").mkdir(parents=True)
    (home / ".config/seqnado/genome_config.json").symlink_to("../../elsewhere.json")
    with pytest.raises(UserFriendlyError, match="relative symlink"):
        launcher._prepare_genome_config()


@pytest.mark.parametrize(
    "outdir_args", [[], ["-o", "../external data/new/dir"], ["--outdir=../built"]]
)
def test_genomes_build_goes_through_the_launcher(layout, monkeypatch, outdir_args):
    _, project, _ = layout
    seen = []
    monkeypatch.setattr(launcher, "should_dispatch", lambda preset, profile: True)
    monkeypatch.setattr(
        launcher, "launch", lambda args, **kwargs: seen.append((args, kwargs)) or 5
    )
    monkeypatch.setattr("seqnado.cli.commands.genomes.require_snakemake", lambda: None)
    args = ["genomes", "build", "-g", "toy", "--preset", "ld", *outdir_args, "-n"]

    result = CliRunner().invoke(app, args)

    assert result.exit_code == 5, result.output
    (passed, kwargs), = seen
    assert passed == args
    assert kwargs["write_config"] is True
    (outdir,) = kwargs["writable"]
    expected = outdir_args[-1].removeprefix("--outdir=") if outdir_args else "genome_build"
    # --outdir has a default fixed when the CLI is imported
    if outdir_args:
        assert outdir.resolve() == (project / expected).resolve()
    else:
        assert outdir.name == expected
    assert outdir.is_dir() or not outdir_args


@pytest.mark.parametrize("command", [["pipeline", "rna"], ["genomes", "build", "-g", "x"]])
@pytest.mark.parametrize("options", [["--preset", "ls"], ["--preset", "ld", "--profile", "p"]])
def test_other_presets_and_profiles_stay_on_the_host(layout, monkeypatch, command, options):
    monkeypatch.setattr(launcher.shutil, "which", _which("docker", "snakemake"))
    monkeypatch.setattr(launcher, "launch", lambda *a, **k: pytest.fail("dispatched"))
    CliRunner().invoke(app, [*command, *options, "-n"])


@pytest.mark.parametrize("command", [["pipeline", "rna"], ["genomes", "build", "-g", "x"]])
def test_launcher_errors_are_reported(layout, monkeypatch, command):
    def fail(*args, **kwargs):
        raise UserFriendlyError("no docker here")

    monkeypatch.setattr(launcher, "should_dispatch", lambda preset, profile: True)
    monkeypatch.setattr(launcher, "launch", fail)
    for module in ("pipeline", "genomes"):
        monkeypatch.setattr(
            f"seqnado.cli.commands.{module}.require_snakemake", lambda: None
        )
    result = CliRunner().invoke(app, [*command, "--preset", "ld", "--outdir", "o"]
                                if command[0] == "genomes" else [*command, "--preset", "ld"])
    assert result.exit_code == 1
