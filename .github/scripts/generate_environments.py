#!/usr/bin/env python3
"""
Auto-generate conda environment files from pyproject.toml.

This script parses pyproject.toml and generates consistent environment files
to prevent version drift across environment.yml, environment_minimal.yml,
testing.yml, etc.

Usage:
    python .github/scripts/generate_environments.py

Generated files:
    - environment.yml (full pipeline with bioinformatics tools)
    - environment_minimal.yml (minimal dev environment)
    - testing.yml (testing environment)
    - containers/core/pixi.toml (only the blocks synced from pyproject.toml)

Files are only written when their content changes.
"""

import io
import re
import sys
import tomllib
from pathlib import Path
from typing import Dict, List, Sequence, Tuple


def parse_pyproject():
    """Parse pyproject.toml and extract dependencies using regex."""
    toml_path = Path(__file__).parent.parent.parent / "pyproject.toml"
    content = toml_path.read_text()

    # Extract Python requirement
    py_match = re.search(r'requires-python\s*=\s*"([^"]+)"', content)
    py_req = py_match.group(1) if py_match else ">=3.10"

    # Extract dependencies list
    deps_match = re.search(r"dependencies\s*=\s*\[([\s\S]*?)\]", content, re.MULTILINE)

    core_deps = []
    if deps_match:
        deps_text = deps_match.group(1)
        # Extract quoted strings (dependency specifications)
        dep_lines = re.findall(r'"([^"]+)"', deps_text)
        core_deps = [d.strip() for d in dep_lines if d.strip()]

    # Extract optional dependencies (slurm)
    slurm_match = re.search(r"slurm\s*=\s*\[([\s\S]*?)\]", content, re.MULTILINE)

    slurm_deps = []
    if slurm_match:
        slurm_text = slurm_match.group(1)
        slurm_deps = re.findall(r'"([^"]+)"', slurm_text)

    return core_deps, slurm_deps, py_req


def normalize_dep(dep_str: str) -> Tuple[str, str]:
    """
    Normalize dependency string to conda format.

    Returns:
        (package_name, conda_spec)
    """
    # Find the position of the first operator
    operators = ["<=", ">=", "==", "!=", "<", ">"]
    min_pos = len(dep_str)
    
    for op in operators:
        pos = dep_str.find(op)
        if pos != -1 and pos < min_pos:
            min_pos = pos
    
    if min_pos < len(dep_str):
        name = dep_str[:min_pos].strip()
        return name, dep_str.strip()
    
    return dep_str.strip(), dep_str.strip()


def separate_conda_and_pip(deps: List[str]) -> Tuple[List[str], List[str]]:
    """
    Separate dependencies into conda and pip packages.
    Most packages are in conda, let pip be explicit.
    """
    # Packages that are typically pip-only or better via pip
    pip_only = {"tracknado", "mccnado"}

    conda_deps = []
    pip_deps = []

    for dep in deps:
        pkg_name = normalize_dep(dep)[0].replace("-", "_").lower()
        if pkg_name in pip_only:
            pip_deps.append(dep)
        else:
            conda_deps.append(dep)

    return conda_deps, pip_deps


def read_image_tools(containers_dir: Path) -> List[str]:
    """
    Conda specs of the command line tools in the core and MACS images.

    Local Conda runs (`--preset lc`) call the same commands as container runs, so
    they need the same tools and versions.
    """
    text = (containers_dir / "core" / "pixi.toml").read_text()
    core = tomllib.loads(text)
    section = text.partition(CORE_TOOLS_MARKER)[2].partition("\n[")[0]
    names = re.findall(r"^([a-z0-9-]+) = ", section, re.MULTILINE)
    if not names:
        raise ValueError(f"No tools found after {CORE_TOOLS_MARKER!r}")
    tools = {name: core["dependencies"][name] for name in names}
    for name in ("macs2", "macs3"):
        manifest = containers_dir / "tools" / name / "pixi.toml"
        tools[name] = tomllib.loads(manifest.read_text())["dependencies"][name]
    return [f"{name}{spec}" for name, spec in sorted(tools.items())]


def generate_environment_yml(
    core_deps: List[str],
    py_req: str,
    output_path: Path,
    tool_deps: Sequence[str] = (),
):
    """Generate environment.yml with full pipeline dependencies."""

    conda_deps, pip_deps = separate_conda_and_pip(core_deps)

    env_data = {
        "name": "seqnado",
        "channels": ["conda-forge", "bioconda", "defaults"],
        "dependencies": [
            "# Core Python dependencies (synced from pyproject.toml)",
            f"python{py_req}",
        ]
        + conda_deps
        + [
            "",
            "# Bioinformatics tools (versions from the images in containers/)",
        ]
        + list(tool_deps)
        + [
            "pybigwig",
            "pysam",
            "trackhub",
        ],
    }

    if pip_deps:
        env_data["dependencies"].append({"pip": pip_deps})

    _write_yaml(output_path, env_data)
    print(f"✓ Generated {output_path}")


def generate_environment_minimal_yml(
    core_deps: List[str], py_req: str, output_path: Path
):
    """Generate environment_minimal.yml for development."""

    conda_deps, pip_deps = separate_conda_and_pip(core_deps)

    # For minimal, only include essential conda packages
    essential_conda = [
        d
        for d in conda_deps
        if any(x in d.lower() for x in ["python", "snakemake", "numpy", "pandas"])
    ]

    env_data = {
        "name": "seqnado",
        "channels": ["conda-forge", "bioconda", "defaults"],
        "dependencies": [
            "# Minimal dev environment (synced from pyproject.toml)",
            f"python{py_req}",
        ]
        + essential_conda
        + [
            "pip",
        ],
    }

    if pip_deps or [d for d in conda_deps if d not in essential_conda]:
        all_pip = pip_deps + [d for d in conda_deps if d not in essential_conda]
        env_data["dependencies"].append({"pip": all_pip})

    _write_yaml(output_path, env_data)
    print(f"✓ Generated {output_path}")


def generate_testing_yml(core_deps: List[str], py_req: str, output_path: Path):
    """Generate testing.yml for CI/testing."""

    conda_deps, pip_deps = separate_conda_and_pip(core_deps)

    env_data = {
        "name": "test",
        "channels": ["conda-forge", "bioconda", "defaults"],
        "dependencies": [
            "# Testing environment (synced from pyproject.toml)",
            f"python{py_req}",
        ]
        + conda_deps
        + [
            "pip",
            "pytest",
            "pytest-cov",
            "pytest-xdist",
        ],
    }

    if pip_deps:
        env_data["dependencies"].append({"pip": pip_deps})

    _write_yaml(output_path, env_data)
    print(f"✓ Generated {output_path}")


# Comment that starts the tool list in containers/core/pixi.toml.
CORE_TOOLS_MARKER = "# Command line tools\n"

# pyproject.toml name -> conda package, where the two differ. `wget` is the
# Python module; the conda package called `wget` is GNU wget. `snakemake-minimal`
# is Snakemake without the dependencies of its report and remote features.
CORE_CONDA_NAMES = {"snakemake": "snakemake-minimal", "wget": "python-wget"}

CORE_CONDA_MARKERS = (
    "# >>> synced from pyproject.toml (generate_environments.py)",
    "# <<< synced from pyproject.toml",
)
CORE_PYPI_MARKERS = (
    "# >>> synced PyPI packages from pyproject.toml (generate_environments.py)",
    "# <<< synced PyPI packages from pyproject.toml",
)


def _toml_dependency(dep: str) -> str:
    """Format a requirement such as ``numpy>=2,<3`` as a pixi.toml entry."""
    match = re.fullmatch(r"\s*([A-Za-z0-9._-]+)\s*([<>=!~].*)?", dep)
    if match is None:
        raise ValueError(f"Cannot convert dependency to pixi.toml: {dep!r}")
    name, spec = match.group(1).lower(), (match.group(2) or "*").replace(" ", "")
    return f'{CORE_CONDA_NAMES.get(name, name)} = "{spec}"'


def _replace_block(text: str, markers: Tuple[str, str], lines: List[str]) -> str:
    """Replace the lines between a pair of marker comments."""
    begin, end = markers
    head, found_begin, rest = text.partition(begin + "\n")
    _, found_end, tail = rest.partition(end)
    if not (found_begin and found_end):
        raise ValueError(f"Missing marker comments: {begin!r} ... {end!r}")
    body = "".join(f"{line}\n" for line in lines)
    return head + found_begin + body + found_end + tail


def update_core_pixi_toml(core_deps: List[str], py_req: str, output_path: Path):
    """
    Sync the Python pins into containers/core/pixi.toml.

    Only the marked blocks change. The Python version itself is set by hand in
    that file, because the image holds it at one minor version within `py_req`.
    """
    conda_deps, pip_deps = separate_conda_and_pip(core_deps)

    text = output_path.read_text()
    text = _replace_block(
        text, CORE_CONDA_MARKERS, [_toml_dependency(d) for d in conda_deps]
    )
    text = _replace_block(
        text, CORE_PYPI_MARKERS, [_toml_dependency(d) for d in pip_deps]
    )

    if _write_if_changed(output_path, text):
        print(f"✓ Updated {output_path} (now run: pixi lock for that image)")
    else:
        print(f"✓ {output_path} is up to date")


def _write_if_changed(path: Path, content: str) -> bool:
    """Write `content` to `path` unless it already holds it."""
    if path.exists() and path.read_text() == content:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    return True


def _write_yaml(path: Path, data: dict):
    """Write YAML file with custom formatting for conda compatibility."""
    # Custom YAML dump for better formatting
    with io.StringIO() as f:
        f.write("# Environment file auto-generated from pyproject.toml\n")
        f.write(
            "# Do not edit manually - run: python .github/scripts/generate_environments.py\n\n"
        )

        if "name" in data:
            f.write(f"name: {data['name']}\n")

        if "channels" in data:
            f.write(f"channels:\n")
            for channel in data["channels"]:
                f.write(f"  - {channel}\n")

        if "dependencies" in data:
            f.write(f"dependencies:\n")
            for dep in data["dependencies"]:
                if isinstance(dep, str):
                    if dep.startswith("#"):
                        f.write(f"  {dep}\n")
                    elif dep == "":
                        f.write(f"\n")
                    else:
                        f.write(f"  - {dep}\n")
                elif isinstance(dep, dict) and "pip" in dep:
                    f.write(f"  - pip:\n")
                    for pip_pkg in dep["pip"]:
                        f.write(f"      - {pip_pkg}\n")

        _write_if_changed(path, f.getvalue())


def main():
    """Generate all environment files."""

    print("Parsing pyproject.toml...")
    core_deps, slurm_deps, py_req = parse_pyproject()

    print(f"Found {len(core_deps)} core dependencies")
    print(f"Python requirement: {py_req}")

    repo_root = Path(__file__).parent.parent.parent

    print("\nGenerating environment files...")
    generate_environment_yml(
        core_deps,
        py_req,
        repo_root / "environment.yml",
        read_image_tools(repo_root / "containers"),
    )
    generate_environment_minimal_yml(
        core_deps, py_req, repo_root / "environment_minimal.yml"
    )
    generate_testing_yml(core_deps, py_req, repo_root / "testing.yml")
    update_core_pixi_toml(core_deps, py_req, repo_root / "containers/core/pixi.toml")

    print("\n✓ All environment files generated successfully!")
    print("\nNext steps:")
    print("  1. Review the generated files")
    print(
        "  2. Commit: git add environment*.yml testing.yml containers/core/pixi.toml"
    )
    print("  3. Update only pyproject.toml in the future - re-run this script")


if __name__ == "__main__":
    main()
