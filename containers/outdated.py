#!/usr/bin/env python3
"""List image dependencies that have newer releases, as a Markdown report.

Covers the direct dependencies of core and r and the tool in each tool image.
Python, the block synced from pyproject.toml and ``# hold`` lines are skipped.
A conda version counts only if it exists for both architectures.
"""

from __future__ import annotations

import json
import re
import sys
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path
from typing import Any

import images
import update

CHANNELS = ("bioconda", "conda-forge")
Fetch = Callable[[str], "dict[str, Any] | None"]


def fetch_json(url: str) -> dict[str, Any] | None:
    """Return the JSON at ``url``, or None for a 404."""
    try:
        with urllib.request.urlopen(url, timeout=60) as reply:
            return json.load(reply)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def version_key(version: str) -> tuple[tuple[int, int | str], ...]:
    return tuple(
        (1, int(token)) if token.isdigit() else (0, token)
        for token in re.findall(r"\d+|[a-z]+", version.lower())
    )


def _is_prerelease(version: str) -> bool:
    return bool(re.search(r"(a|b|rc|alpha|beta|dev|pre)\.?\d*$", version.lower()))


def latest(package: str, fetch: Fetch = fetch_json, pypi: bool = False) -> str | None:
    if pypi:
        data = fetch(f"https://pypi.org/pypi/{package}/json")
        return data["info"]["version"] if data else None
    for channel in CHANNELS:
        data = fetch(f"https://api.anaconda.org/package/{channel}/{package}")
        if data is None:
            continue
        subdirs: dict[str, set[str]] = {}
        for file in data["files"]:
            subdirs.setdefault(file["version"], set()).add(file["attrs"]["subdir"])
        usable = [
            version
            for version, found in subdirs.items()
            if not _is_prerelease(version)
            and ("noarch" in found or {"linux-64", "linux-aarch64"} <= found)
        ]
        return max(usable, key=version_key, default=None)
    return None


def outdated(
    root: Path = images.REPO_ROOT, fetch: Fetch = fetch_json
) -> list[tuple[str, str, str, str]]:
    """Return (image key, package, current, newest) for each newer release."""
    rows = []
    for image in images.discover(root):
        folder = root / image.context
        manifest = (folder / "pixi.toml").read_text()
        specs = update.dependencies(manifest)
        skip = update.held_packages(manifest)
        if image.key not in ("core", "r"):
            specs = {k: v for k, v in specs.items() if k == image.key}
        pypi = update.pypi_packages(manifest)
        for package, spec in sorted(specs.items()):
            match = re.fullmatch(r"(?:==)?\s*([0-9][A-Za-z0-9._]*?)(?:\.\*)?", spec)
            if package in skip or not match:
                continue
            newest = latest(package, fetch, pypi=package in pypi)
            # "1.25.*" already includes 1.25.1, so compare at the pinned depth.
            depth = len(version_key(match[1])) if spec.endswith("*") else None
            if newest and version_key(newest)[:depth] > version_key(match[1]):
                rows.append((image.key, package, match[1], newest))
    return rows


def report(rows: list[tuple[str, str, str, str]]) -> str:
    if not rows:
        return "All pinned image dependencies are up to date."
    lines = [
        (
            "Newer releases are available. Nothing changes until you run a command "
            "and open a PR (see `containers/README.md`)."
        ),
        "",
        "| Image | Package | Pinned | Latest | Command |",
        "|---|---|---|---|---|",
    ]
    for key, package, current, newest in rows:
        change = newest if key == package else f"{package}={newest}"
        lines.append(
            f"| seqnado-{key} | {package} | {current} | {newest} "
            f"| `python containers/update.py {key} {change}` |"
        )
    return "\n".join(lines)


def main() -> int:
    rows = outdated()
    print(report(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
