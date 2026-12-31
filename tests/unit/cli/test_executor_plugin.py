"""A profile whose executor plugin is missing must fail with an install command."""

import importlib.util
import shutil
import sys
from collections.abc import Iterator
from pathlib import Path

import pytest
import typer
from loguru import logger
from typer.testing import CliRunner

from seqnado.cli import app
from seqnado.cli.utils import require_executor_plugin

pytestmark = pytest.mark.unit


@pytest.fixture
def errors() -> Iterator[list[str]]:
    messages: list[str] = []
    sink = logger.add(lambda m: messages.append(str(m)), level="ERROR")
    yield messages
    logger.remove(sink)


@pytest.fixture
def plugins(monkeypatch: pytest.MonkeyPatch) -> set[str]:
    """Control which executor plugins look installed; Snakemake is always local."""
    installed: set[str] = set()
    real = importlib.util.find_spec

    def find_spec(name, *args):
        prefix = "snakemake_executor_plugin_"
        if name.startswith(prefix):
            return object() if name.removeprefix(prefix) in installed else None
        return real(name, *args)

    monkeypatch.setattr(importlib.util, "find_spec", find_spec)
    local = str(Path(sys.executable).parent / "snakemake")
    monkeypatch.setattr(shutil, "which", lambda *_a, **_k: local)
    return installed


def profile(path: Path, text: str, name: str = "config.yaml") -> Path:
    path.mkdir(exist_ok=True)
    (path / name).write_text(text)
    return path


def test_missing_slurm_plugin_names_the_install_command(
    tmp_path: Path, plugins: set[str], errors: list[str],
) -> None:
    with pytest.raises(typer.Exit) as exc:
        require_executor_plugin(profile(tmp_path / "p", "executor: slurm\n"))
    assert exc.value.exit_code == 127
    assert 'pip install "seqnado[slurm]"' in errors[0]


def test_custom_profile_with_another_executor(
    tmp_path: Path, plugins: set[str], errors: list[str],
) -> None:
    with pytest.raises(typer.Exit):
        require_executor_plugin(profile(tmp_path / "p", "executor: cluster-generic\n"))
    assert "pip install snakemake-executor-plugin-cluster-generic" in errors[0]


def test_installed_plugin_passes(tmp_path: Path, plugins: set[str]) -> None:
    plugins.add("aws_batch")
    require_executor_plugin(profile(tmp_path / "p", "executor: aws-batch\n"))


@pytest.mark.parametrize(
    "text", ["executor: local\n", "jobs: 4\n", "", "a: [unclosed\n", "- a\n"]
)
def test_profiles_that_need_no_plugin(
    tmp_path: Path, plugins: set[str], text: str,
) -> None:
    require_executor_plugin(profile(tmp_path / "p", text))


def test_versioned_profile_config_wins(tmp_path: Path, plugins: set[str]) -> None:
    path = profile(tmp_path / "p", "executor: slurm\n")
    require_executor_plugin(profile(path, "executor: local\n", "config.v8+.yaml"))


def test_no_profile(plugins: set[str]) -> None:
    require_executor_plugin(None)


def test_snakemake_in_another_environment_is_not_judged(
    tmp_path: Path, plugins: set[str], monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(shutil, "which", lambda *_a, **_k: "/elsewhere/bin/snakemake")
    require_executor_plugin(profile(tmp_path / "p", "executor: slurm\n"))


@pytest.mark.parametrize("assays", [["atac"], ["atac", "rna"]], ids=["single", "multi"])
def test_pipeline_stops_before_running_snakemake(
    tmp_path: Path, plugins: set[str], monkeypatch: pytest.MonkeyPatch, assays: list[str],
) -> None:
    from seqnado.cli.snakemake_builder import SnakemakeCommandBuilder

    def run(*_args, **_kwargs):
        raise AssertionError("Snakemake should not have been started")

    monkeypatch.setattr(SnakemakeCommandBuilder, "run", run)
    monkeypatch.chdir(tmp_path)
    for assay in assays:
        Path(f"config_{assay}.yaml").write_text("")
    path = profile(tmp_path / "p", "executor: slurm\n")
    args = ["pipeline", "--profile", str(path)]
    if len(assays) == 1:
        args.insert(1, assays[0])
    assert CliRunner().invoke(app, args).exit_code == 127
