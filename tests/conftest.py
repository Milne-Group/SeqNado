import os
import shutil
import subprocess
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).parent.parent
# Launcher image built from the checkout for --preset=ld without Apptainer. Set
# SEQNADO_LAUNCHER_IMAGE to test an image that already exists instead.
_DOCKER_IMAGE = "seqnado:test"
_DOCKER_VOLUME = "seqnado-test-launcher"
_DOCKER_FALLBACK_PRESET = "ld"


def _has_apptainer_runtime() -> bool:
    """Return whether a local Apptainer/Singularity runtime is available."""
    return bool(shutil.which("apptainer") or shutil.which("singularity"))


def _has_docker_runtime() -> bool:
    """Return whether Docker is available for the local_docker test fallback."""
    return bool(shutil.which("docker"))


def pytest_sessionstart(session: pytest.Session) -> None:
    """Ensure a clean pytest basetemp directory for this repo."""
    test_output = Path(__file__).parent.parent / "test_output"
    if test_output.exists():
        shutil.rmtree(test_output, ignore_errors=True)


@pytest.fixture
def sample_metadata_dict():
    """Provide sample metadata dictionary for testing."""
    return {
        "scaling_group": "treatment",
        "condition": "high_dose",
        "spikein_ratio": 0.25,
    }


@pytest.fixture
def multiple_metadata_dicts():
    """Provide multiple metadata dictionaries for testing."""
    return [
        {"scaling_group": "control", "condition": "baseline"},
        {"scaling_group": "treatment", "condition": "low_dose", "spikein_ratio": 0.1},
        {"scaling_group": "treatment", "condition": "high_dose", "spikein_ratio": 0.25},
    ]


@pytest.fixture
def sample_names():
    """Provide sample names for testing."""
    return ["sample1", "sample2", "sample3", "control1", "control2"]


def pytest_configure(config):
    """Configure pytest with custom markers and settings."""
    config.addinivalue_line("markers", "unit: mark test as a unit test")
    config.addinivalue_line("markers", "integration: mark test as an integration test")
    config.addinivalue_line("markers", "edge_case: mark test as an edge case test")
    config.addinivalue_line("markers", "slow: mark test as slow running")
    config.addinivalue_line(
        "markers", "requires_data: mark test as requiring data files"
    )
    config.addinivalue_line(
        "markers", "pipeline: end-to-end Snakemake pipeline tests (opt-in)"
    )
    config.addinivalue_line(
        "markers", "snakemake: tests that invoke Snakemake via subprocess"
    )
    config.addinivalue_line(
        "markers", "genome_build: tests for the genome-build workflow (skipped by default)"
    )
    config.addinivalue_line(
        "markers", "requires_apptainer: tests that require Apptainer/Singularity"
    )


def pytest_addoption(parser: pytest.Parser) -> None:
    """CLI options to control pipeline tests.

    --run-pipeline: Opt-in flag to execute slow pipeline tests.
    --assays: Comma-separated list of assays to run for pipeline tests.
    --cores: Number of cores to use when running the pipeline.
    """
    group = parser.getgroup("seqnado")
    group.addoption(
        "--run-pipeline",
        action="store_true",
        default=False,
        help="Run slow pipeline tests (disabled by default)",
    )
    group.addoption(
        "--assays",
        action="store",
        default="chip",
        help=(
            "Comma-separated list of assays to test "
            "(choices: atac, chip, chip-rx, rna, rna-rx, snp, cat, crispr, meth, mcc). "
            "Default: chip"
        ),
    )
    group.addoption(
        "--cores",
        action="store",
        type=int,
        default=2,
        help="Number of CPU cores to allocate to pipeline tests (default: 2)",
    )
    group.addoption(
        "--run-genome-tests",
        action="store_true",
        default=False,
        help="Run genome-build pipeline tests (disabled by default)",
    )
    group.addoption(
        "--preset",
        action="store",
        default="t",
        help=(
            "Snakemake profile preset for pipeline tests "
            "(e.g. t, tc, lc, ls, le, ld). Default: t"
        ),
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]):
    """Modify test collection to add markers based on test names and locations."""
    preset = config.getoption("--preset", default="t")
    apptainer_available = _has_apptainer_runtime()
    docker_available = _has_docker_runtime()

    for item in items:
        # Add unit marker to all tests by default
        if not any(
            mark.name in ["integration", "slow"] for mark in item.iter_markers()
        ):
            item.add_marker(pytest.mark.unit)

        # Add edge_case marker to tests with "edge" in name
        if "edge" in item.name.lower():
            item.add_marker(pytest.mark.edge_case)

        # Add requires_data marker to tests that use test data
        if any(
            fixture in item.fixturenames
            for fixture in ["test_data_dir", "test_fastq_dir"]
        ):
            item.add_marker(pytest.mark.requires_data)

        # If tests are marked as genome_build and user did not opt in, skip them
        if any(m.name == "genome_build" for m in item.iter_markers()):
            if not config.getoption("--run-genome-tests"):
                item.add_marker(
                    pytest.mark.skip(
                        reason="Use --run-genome-tests to enable genome build tests"
                    )
                )

        # If tests are marked as pipeline and user did not opt in, skip them
        elif any(m.name == "pipeline" for m in item.iter_markers()):
            if not config.getoption("--run-pipeline"):
                item.add_marker(
                    pytest.mark.skip(
                        reason="Use --run-pipeline to enable pipeline tests"
                    )
                )

        # Tests that use containerized Snakemake profiles need either a local
        # runtime or the Docker-based local_docker fallback runner.
        if any(m.name == "requires_apptainer" for m in item.iter_markers()):
            uses_docker_fallback = (
                preset == _DOCKER_FALLBACK_PRESET
                and "seqnado_runner" in item.fixturenames
                and docker_available
            )
            if not apptainer_available and not uses_docker_fallback:
                item.add_marker(
                    pytest.mark.skip(
                        reason=(
                            "requires Apptainer/Singularity, or Docker with "
                            "--preset=ld for Docker-backed pipeline tests"
                        )
                    )
                )


# -------------------------
# Global lightweight fixtures
# -------------------------


def pytest_generate_tests(metafunc: pytest.Metafunc) -> None:
    """Parametrize tests that accept the 'assay' fixture using --assays values."""
    if "assay" in metafunc.fixturenames:
        config = metafunc.config
        assays_str: str = config.getoption("--assays") or "chip"
        assays = [a.strip() for a in assays_str.split(",") if a.strip()]
        metafunc.parametrize("assay", assays or ["chip"])


@pytest.fixture(scope="session")
def docker_image(pytestconfig, tmp_path_factory):
    """Build a launcher image holding a wheel of this checkout, once per session.

    Only used with --preset=ld when Apptainer is not available locally (macOS).
    """
    preset = pytestconfig.getoption("--preset", default="t")
    if preset != _DOCKER_FALLBACK_PRESET or _has_apptainer_runtime():
        return None

    if not _has_docker_runtime():
        pytest.skip("Docker not found — required for --preset=ld without Apptainer")

    # Docker finds a Docker Desktop daemon through ~/.docker, but the pipeline
    # fixtures change HOME, so fix the address now.
    if not os.environ.get("DOCKER_HOST"):
        context = subprocess.run(
            ["docker", "context", "inspect", "-f", "{{.Endpoints.docker.Host}}"],
            capture_output=True,
            text=True,
        )
        if context.returncode == 0 and context.stdout.strip():
            os.environ["DOCKER_HOST"] = context.stdout.strip()

    if os.environ.get("SEQNADO_LAUNCHER_IMAGE"):
        return os.environ["SEQNADO_LAUNCHER_IMAGE"]

    wheel_dir = tmp_path_factory.mktemp("launcher-wheel")
    for command in (
        ["uv", "build", "--wheel", "--out-dir", str(wheel_dir), str(_REPO_ROOT)],
        [
            "docker", "build",
            "-f", str(_REPO_ROOT / "containers" / "seqnado" / "Dockerfile"),
            "--build-context", f"wheel={wheel_dir}",
            "-t", _DOCKER_IMAGE,
            str(_REPO_ROOT),
        ],
    ):
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            pytest.fail(f"{command[0]} {command[1]} failed:\n{result.stderr}")
    return _DOCKER_IMAGE


@pytest.fixture
def seqnado_runner(pytestconfig, docker_image, monkeypatch):
    """Return a function that runs a seqnado command.

    Commands run on the host. With --preset=ld and no local Apptainer,
    ``seqnado pipeline`` starts the launcher itself, so the test goes through
    the same entry point as a user on macOS.
    """
    if docker_image is not None:
        monkeypatch.setenv("SEQNADO_LAUNCHER_IMAGE", docker_image)
        monkeypatch.setenv("SEQNADO_LAUNCHER_VOLUME", _DOCKER_VOLUME)

    def run(cmd, cwd, **kwargs):
        cmd = [str(arg) for arg in cmd]
        if docker_image is not None and cmd[1] != "pipeline":
            pytest.skip("Without Apptainer, only `seqnado pipeline` runs in Docker")
        return subprocess.run(cmd, cwd=Path(cwd).resolve(), **kwargs)

    return run
