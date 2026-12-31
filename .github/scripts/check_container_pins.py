"""Check that every image pinned in seqnado/containers.py can be pulled.

Each pin must exist in its registry and offer the required platforms. Images
that are only built for amd64 are listed here by constant name, so that losing
arm64 support (or adding an amd64-only image) has to be a deliberate change.

Needs ``docker buildx``. Uses only the standard library.
"""

from __future__ import annotations

import json
import runpy
import subprocess
import sys
from pathlib import Path

CONTAINERS_FILE = Path(__file__).resolve().parents[2] / "seqnado" / "containers.py"
REQUIRED = {"linux/amd64", "linux/arm64"}
AMD64_ONLY = {
    "SEQNADO_PIPELINE",  # SIF pushed with ORAS
    "SEQNADO_ML_CPU",  # SIF pushed with ORAS
    "MCC_PEAKS",
    "QUANTNADO",
    "MAGECK",
    "MEME",
    "SRA_TOOLS",
    "MACS2",
    "MACS3",
}


def inspect(reference: str, *args: str) -> dict:
    result = subprocess.run(
        ["docker", "buildx", "imagetools", "inspect", *args, reference],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise LookupError(result.stderr.strip())
    return json.loads(result.stdout)


def platforms(uri: str) -> set[str] | None:
    """Platforms of the image, or None where the registry does not record them."""
    scheme, reference = uri.split("://", 1)
    manifest = inspect(reference, "--raw")
    if scheme == "oras":  # a SIF file: it exists, but has no platform metadata
        return None
    if "manifests" in manifest:
        found = (m.get("platform", {}) for m in manifest["manifests"])
    else:
        found = [inspect(reference, "--format", "{{json .Image}}")]
    return {
        f"{p['os']}/{p['architecture']}"
        for p in found
        if p.get("os", "unknown") != "unknown"
    }


def main() -> int:
    images = runpy.run_path(str(CONTAINERS_FILE))["ALL_CONTAINERS"]
    failures = [f"{name}: not in containers.py" for name in AMD64_ONLY - set(images)]
    for name, uri in images.items():
        try:
            found = platforms(uri)
        except (LookupError, ValueError) as exc:
            failures.append(f"{name}: cannot inspect {uri}: {exc}")
            continue
        required = {"linux/amd64"} if name in AMD64_ONLY else REQUIRED
        if found is None:
            if name not in AMD64_ONLY:
                failures.append(f"{name}: cannot tell the platforms of {uri}")
        elif missing := required - found:
            failures.append(f"{name}: {uri} lacks {', '.join(sorted(missing))}")
        print(f"{name}: {sorted(found) if found is not None else 'present'}")
    for failure in failures:
        print(f"::error::{failure}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
