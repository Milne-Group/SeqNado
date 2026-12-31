#!/usr/bin/env python3
"""Change the dependencies of one rule image, re-lock it and bump its VERSION.

Examples::

    python containers/update.py macs3 3.1.1
    python containers/update.py core samtools=1.25
    python containers/update.py core --all
    python containers/update.py core            # re-lock and bump only
    python containers/update.py r bioconductor-deseq2=1.50.2

VERSION changes only if the image's inputs differ from ``--base`` (default
HEAD), so running this twice bumps once.

* Tool images are ``<tool version>-<build>``. A new tool version starts at build
  0; any other change increments the build.
* core and r are ``X.Y.Z``. A changed direct dependency (including ``--all``
  upgrades) bumps the minor version; anything else (re-lock, Dockerfile, copied
  files) bumps the patch version.

``--all`` leaves alone Python, the block synced from pyproject.toml and any
dependency line in pixi.toml ending in ``# hold``.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tomllib
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import images
from images import Image, ImageError

Run = Callable[[Sequence[str]], None]

SECTION_RE = re.compile(r"^\s*\[([^\]]+)\]\s*(#.*)?$")
ENTRY_RE = re.compile(r"""^(\s*)(["']?)([A-Za-z0-9_.\-]+)\2(\s*=\s*)(.+?)\s*$""")


def normalise(package: str) -> str:
    return re.sub(r"[-_.]+", "-", package).lower()


def _is_dependency_table(section: str) -> bool:
    return section.strip().split(".")[-1].endswith("dependencies")


def dependencies(manifest: str) -> dict[str, str]:
    """Return {package: version spec} from every dependency table."""
    found: dict[str, str] = {}

    def walk(table: dict[str, Any]) -> None:
        for key, value in table.items():
            if key.endswith("dependencies"):
                for name, spec in value.items():
                    if isinstance(spec, dict):
                        spec = spec.get("version", "*")
                    found[normalise(name)] = str(spec)
            elif isinstance(value, dict):
                walk(value)

    walk(tomllib.loads(manifest))
    return found


def held_packages(manifest: str) -> set[str]:
    """Packages ``--all`` must not move.

    Python, ``# hold`` lines, and everything between the ``# >>> synced`` and
    ``# <<< synced`` markers that generate_environments.py maintains.
    """
    held = {"python"}
    synced = False
    for line in manifest.splitlines():
        code, _, comment = line.partition("#")
        if comment.strip().startswith(">>> synced"):
            synced = True
        elif comment.strip().startswith("<<< synced"):
            synced = False
        match = ENTRY_RE.match(code.rstrip())
        if match and (synced or comment.strip().startswith("hold")):
            held.add(normalise(match[3]))
    return held


def pypi_packages(manifest: str) -> set[str]:
    """Names declared in any pypi-dependencies table."""
    found: set[str] = set()

    def walk(table: dict[str, Any]) -> None:
        for key, value in table.items():
            if key == "pypi-dependencies":
                found.update(map(normalise, value))
            elif isinstance(value, dict):
                walk(value)

    walk(tomllib.loads(manifest))
    return found


def set_dependency(manifest: str, package: str, version: str) -> str:
    """Pin ``package`` wherever it is declared, keeping the rest of the file."""
    spec = version if version[0] in "=<>~!*" else f"=={version}"
    if not re.fullmatch(r"[A-Za-z0-9.*=<>~!,| _+\-]+", spec):
        raise ImageError(f"invalid version: {version!r}")
    lines = manifest.splitlines(keepends=True)
    in_table, changed = False, False
    for number, line in enumerate(lines):
        section = SECTION_RE.match(line)
        if section:
            in_table = _is_dependency_table(section[1])
            continue
        code, marker, comment = line.rstrip("\n").partition("#")
        match = ENTRY_RE.match(code.rstrip())
        if not (in_table and match and normalise(match[3]) == normalise(package)):
            continue
        indent, quote, name, equals, value = match.groups()
        if value.startswith("{"):
            value, count = re.subn(
                r"""(\bversion\s*=\s*)(["'])[^"']*\2""", rf'\g<1>"{spec}"', value
            )
            if not count:
                raise ImageError(f"{package}: inline table has no version to change")
        else:
            value = f'"{spec}"'
        suffix = f"  {marker}{comment}" if marker else ""
        lines[number] = f"{indent}{quote}{name}{quote}{equals}{value}{suffix}\n"
        changed = True
    if not changed:
        raise ImageError(f"{package} is not a dependency in this pixi.toml")
    return "".join(lines)


def tool_version(manifest: str, lock: str, package: str) -> str:
    """The tool's version: from an exact pin, otherwise from the lock file."""
    spec = dependencies(manifest).get(normalise(package))
    if spec is None:
        raise ImageError(f"{package} is not a dependency of the {package} image")
    exact = re.fullmatch(r"(?:==)?\s*([0-9][A-Za-z0-9._]*?)(?:\.\*)?", spec.strip())
    if exact:
        return exact[1]
    found = set(
        re.findall(rf"/{re.escape(package)}-([0-9][A-Za-z0-9._]*)-[^/\s]+", lock)
    )
    if len(found) != 1:
        raise ImageError(f"cannot tell the {package} version; pin it exactly")
    return found.pop()


def _numbers(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def next_version(
    key: str,
    current: str,
    base: str,
    *,
    dependencies_changed: bool,
    tool: str | None = None,
) -> str:
    """VERSION for an image whose inputs differ from ``base``.

    Never goes below a bump already made since ``base``.
    """
    if key in ("core", "r"):
        major, minor, patch = _numbers(base)
        target = (
            (major, minor + 1, 0) if dependencies_changed else (major, minor, patch + 1)
        )
        return ".".join(map(str, max(target, _numbers(current))))
    base_tool, base_build = base.rsplit("-", 1)
    current_tool, current_build = current.rsplit("-", 1)
    if tool != base_tool:
        return current if current_tool == tool else f"{tool}-0"
    build = int(base_build) + 1
    if current_tool == tool:
        build = max(build, int(current_build))
    return f"{tool}-{build}"


def _run(command: Sequence[str]) -> None:
    subprocess.run(list(command), check=True)


def _show(root: Path, ref: str, path: str) -> str:
    return images._git(root, "show", f"{ref}:{path}").decode()


def update(
    key: str,
    changes: Sequence[str] = (),
    *,
    upgrade_all: bool = False,
    base: str = "HEAD",
    root: Path = images.REPO_ROOT,
    run: Run = _run,
) -> tuple[str, str]:
    """Apply the changes to one image and return (old VERSION, new VERSION)."""
    image: Image = images.find_image(images.discover(root), key)
    folder = root / image.context
    manifest_path, lock_path = folder / "pixi.toml", folder / "pixi.lock"
    original = manifest_path.read_text()
    original_lock = lock_path.read_bytes()
    is_tool = image.key not in ("core", "r")

    manifest = original
    for change in changes:
        package, equals, version = change.partition("=")
        if not equals:
            if not is_tool:
                raise ImageError(f"use package=version for {image.key}, got {change!r}")
            package, version = image.key, change
        if not version:
            raise ImageError(f"no version given for {package}")
        manifest = set_dependency(manifest, package, version.removeprefix("="))

    try:
        manifest_path.write_text(manifest)
        if upgrade_all:
            keep = held_packages(manifest)
            command = ["pixi", "upgrade", "--manifest-path", str(manifest_path)]
            command += ["--no-install", "--pinning-strategy", "exact-version"]
            for package in sorted(keep & set(dependencies(manifest))):
                command += ["--exclude", package]
            run(command)
        run(["pixi", "lock", "--manifest-path", str(manifest_path)])
    except (subprocess.CalledProcessError, OSError) as error:
        manifest_path.write_text(original)
        lock_path.write_bytes(original_lock)
        raise ImageError(f"pixi failed, nothing changed: {error}") from error

    before = images.snapshot_at(image, base, root)
    if before is None or before.input_hash == images.input_hash(image, root):
        return image.version, image.version

    manifest = manifest_path.read_text()
    old_manifest = _show(root, base, f"{image.context}/pixi.toml")
    new = next_version(
        image.key,
        image.version,
        images.parse_version(image.key, before.version),
        dependencies_changed=dependencies(manifest) != dependencies(old_manifest),
        tool=(
            tool_version(manifest, lock_path.read_text(), image.key)
            if is_tool
            else None
        ),
    )
    (folder / "VERSION").write_text(new + "\n")
    return image.version, new


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("image", help="core, r or a tool image such as macs3")
    parser.add_argument(
        "changes", nargs="*", help="tool version, or package=version entries"
    )
    parser.add_argument("--all", action="store_true", help="upgrade every dependency")
    parser.add_argument(
        "--base", default="HEAD", help="ref to compare with (default: %(default)s)"
    )
    args = parser.parse_args(argv)
    try:
        old, new = update(
            args.image, args.changes, upgrade_all=args.all, base=args.base
        )
        context = images.find_image(images.discover(), args.image).context
        _run(["git", "-C", str(images.REPO_ROOT), "diff", "--", context])
    except ImageError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(f"VERSION: {old} -> {new}" if old != new else f"VERSION unchanged ({old})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
