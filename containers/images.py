#!/usr/bin/env python3
"""Discover SeqNado's rule images and decide what CI has to do with them.

Stdlib only. See containers/README.md for the rebuild rules.

Input hash
    SHA-256 over everything that goes into an image: its Dockerfile (the shared
    one for tool images) and every file in its build context, with each file's
    executable bit. ``VERSION`` and ``smoke.sh`` are left out. ``VERSION`` is
    the registry tag, so the hash describes content only: changed content under
    an already published tag is a mismatch (fail), while a new ``VERSION`` is a
    missing tag (build).

Missing tags versus registry errors
    Only these count as "not published":

    * a 404 whose body carries ``MANIFEST_UNKNOWN`` or ``NAME_UNKNOWN``;
    * a ``403 DENIED`` from the token endpoint (or a 401/403 on the manifest
      after a token was issued), *and* the image is listed in
      ``containers/unpublished.txt``.

    The second case exists because GHCR answers an anonymous token request for a
    package that does not exist with ``403 DENIED``, which is also what it says
    for a private package. The two cannot be told apart, so a person has to
    declare that the package is new. Everything else (401 from the token
    endpoint, 429, 5xx, network failures, unrecognised 404s) is an error.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Final

REPO_ROOT: Final = Path(__file__).resolve().parent.parent
DEFAULT_REGISTRY: Final = "ghcr.io/milne-group"
PLATFORMS: Final = ("linux/amd64", "linux/arm64")
HASH_LABEL: Final = "org.seqnado.input-hash"
HASH_EXCLUDED_FILES: Final = frozenset({"VERSION", "smoke.sh", ".DS_Store"})
HASH_EXCLUDED_DIRS: Final = frozenset({".pixi", "__pycache__"})
REQUIRED_FILES: Final = ("pixi.toml", "pixi.lock", "VERSION", "smoke.sh")
SIZE_GROWTH_LIMIT: Final = 0.10

INDEX_TYPES: Final = (
    "application/vnd.oci.image.index.v1+json",
    "application/vnd.docker.distribution.manifest.list.v2+json",
)
MANIFEST_TYPES: Final = (
    "application/vnd.oci.image.manifest.v1+json",
    "application/vnd.docker.distribution.manifest.v2+json",
)
# Folder names and versions end up in CI matrices and image references, and on
# a pull request they are untrusted, so they are restricted to safe characters.
NAME_RE: Final = re.compile(r"[a-z0-9]+(-[a-z0-9]+)*")
SEMVER_RE: Final = re.compile(r"\d+\.\d+\.\d+")
TOOL_VERSION_RE: Final = re.compile(r"[0-9][A-Za-z0-9._]*-\d+")


class ImageError(Exception):
    """An image folder, git or command-line problem."""


class RegistryError(Exception):
    """The registry could not give a trustworthy answer."""


# ---------------------------------------------------------------- discovery


@dataclass(frozen=True)
class Image:
    key: str  # folder name: core, r, macs3, ...
    name: str  # image name: seqnado-<key>
    context: str  # build context, relative to the repository root
    dockerfile: str  # relative to the repository root
    version: str


def parse_version(key: str, text: str) -> str:
    """Validate the contents of a VERSION file."""
    version = text.strip()
    pattern = SEMVER_RE if key in ("core", "r") else TOOL_VERSION_RE
    if not pattern.fullmatch(version):
        expected = "X.Y.Z" if key in ("core", "r") else "<tool version>-<build>"
        raise ImageError(f"{key}: VERSION must be {expected}, got {version!r}")
    return version


def _load_image(root: Path, folder: Path, key: str, dockerfile: Path) -> Image:
    if not NAME_RE.fullmatch(key):
        raise ImageError(f"invalid image folder name: {key!r}")
    missing = [f for f in REQUIRED_FILES if not (folder / f).is_file()]
    if not dockerfile.is_file():
        missing.append(dockerfile.relative_to(root).as_posix())
    if missing:
        raise ImageError(f"{key}: missing {', '.join(missing)}")
    return Image(
        key=key,
        name=f"seqnado-{key}",
        context=folder.relative_to(root).as_posix(),
        dockerfile=dockerfile.relative_to(root).as_posix(),
        version=parse_version(key, (folder / "VERSION").read_text()),
    )


def discover(root: Path = REPO_ROOT) -> list[Image]:
    """Return every rule image: containers/{core,r} and containers/tools/*."""
    containers = root / "containers"
    images = [
        _load_image(root, containers / key, key, containers / key / "Dockerfile")
        for key in ("core", "r")
        if (containers / key / "VERSION").is_file()
        or (containers / key / "pixi.toml").is_file()
    ]
    tools = containers / "tools"
    if tools.is_dir():
        images += [
            _load_image(root, folder, folder.name, tools / "Dockerfile")
            for folder in sorted(tools.iterdir())
            if folder.is_dir() and folder.name not in HASH_EXCLUDED_DIRS
        ]
    return images


def find_image(images: Iterable[Image], wanted: str) -> Image:
    for image in images:
        if wanted in (image.key, image.name):
            return image
    raise ImageError(f"unknown image: {wanted}")


# ------------------------------------------------------------------ hashing


def _hashed(relative: Path) -> bool:
    return relative.name not in HASH_EXCLUDED_FILES and not (
        HASH_EXCLUDED_DIRS & set(relative.parts[:-1])
    )


def _digest_entries(entries: Iterable[tuple[str, str, bytes]]) -> str:
    """Hash (logical path, mode, content) entries independently of their order."""
    total = hashlib.sha256(b"seqnado-input-hash-v1\0")
    for path, mode, content in sorted(entries):
        total.update(f"{path}\0{mode}\0{len(content)}\0".encode())
        total.update(hashlib.sha256(content).digest())
    return total.hexdigest()


def _file_entry(path: Path, logical: str) -> tuple[str, str, bytes]:
    if path.is_symlink():
        return logical, "120000", os.readlink(path).encode()
    mode = "100755" if path.stat().st_mode & 0o111 else "100644"
    return logical, mode, path.read_bytes()


def input_hash(image: Image, root: Path = REPO_ROOT) -> str:
    """Hash the inputs of an image as they are in the working tree."""
    context = root / image.context
    entries = [_file_entry(root / image.dockerfile, "@dockerfile")]
    ignore = root / f"{image.dockerfile}.dockerignore"
    if ignore.is_file():
        entries.append(_file_entry(ignore, "@dockerignore"))
    for path in context.rglob("*"):
        relative = path.relative_to(context)
        if relative.as_posix() == "Dockerfile":
            continue  # already hashed as @dockerfile
        if (path.is_file() or path.is_symlink()) and _hashed(relative):
            entries.append(_file_entry(path, relative.as_posix()))
    return _digest_entries(entries)


def _git(root: Path, *args: str) -> bytes:
    result = subprocess.run(
        ["git", "-C", str(root), *args], capture_output=True, check=False
    )
    if result.returncode:
        raise ImageError(f"git {args[0]} failed: {result.stderr.decode().strip()}")
    return result.stdout


@dataclass(frozen=True)
class Snapshot:
    """An image's state at a git ref."""

    input_hash: str
    version: str
    smoke: bytes


def snapshot_at(image: Image, ref: str, root: Path = REPO_ROOT) -> Snapshot | None:
    """Return the image as it was at ``ref``, or None if it did not exist."""
    if ref.startswith("-"):
        raise ImageError(f"invalid git ref: {ref!r}")
    ignore = f"{image.dockerfile}.dockerignore"
    listing = _git(
        root, "ls-tree", "-r", "-z", ref, "--", image.context, image.dockerfile, ignore
    )
    blobs: dict[str, tuple[str, str]] = {}
    for record in filter(None, listing.split(b"\0")):
        meta, path = record.split(b"\t", 1)
        mode, _, sha = meta.decode().split()
        blobs[path.decode()] = (mode, sha)

    version_path = f"{image.context}/VERSION"
    if version_path not in blobs or image.dockerfile not in blobs:
        return None

    def content(path: str) -> bytes:
        return _git(root, "cat-file", "blob", blobs[path][1])

    entries = []
    for path, (mode, _) in blobs.items():
        if path == image.dockerfile:
            entries.append(("@dockerfile", mode, content(path)))
        elif path == ignore:
            entries.append(("@dockerignore", mode, content(path)))
        else:
            relative = Path(path).relative_to(image.context)
            if _hashed(relative):
                entries.append((relative.as_posix(), mode, content(path)))
    smoke = f"{image.context}/smoke.sh"
    return Snapshot(
        input_hash=_digest_entries(entries),
        version=content(version_path).decode().strip(),
        smoke=content(smoke) if smoke in blobs else b"",
    )


def unbumped_images(base: str, root: Path = REPO_ROOT) -> list[Image]:
    """Images whose inputs changed since ``base`` without a VERSION change."""
    stale = []
    for image in discover(root):
        before = snapshot_at(image, base, root)
        if (
            before is not None
            and before.version == image.version
            and before.input_hash != input_hash(image, root)
        ):
            stale.append(image)
    return stale


def changed_since(image: Image, base: str, root: Path = REPO_ROOT) -> str | None:
    """Return "inputs", "smoke" or None, for what differs from ``base``."""
    before = snapshot_at(image, base, root)
    if (
        before is None
        or before.version != image.version
        or before.input_hash != input_hash(image, root)
    ):
        return "inputs"
    if before.smoke != (root / image.context / "smoke.sh").read_bytes():
        return "smoke"
    return None


# ----------------------------------------------------------------- registry


@dataclass(frozen=True)
class Response:
    status: int
    headers: Mapping[str, str]  # lower-case names
    body: bytes


Transport = Callable[[str, Mapping[str, str]], Response]


class _StripAuthOnRedirect(urllib.request.HTTPRedirectHandler):
    """Blob downloads redirect to another host, which must not see the token."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # type: ignore[no-untyped-def]
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None and (
            urllib.parse.urlsplit(newurl).netloc
            != urllib.parse.urlsplit(req.full_url).netloc
        ):
            new.remove_header("Authorization")
        return new


def urllib_transport(url: str, headers: Mapping[str, str]) -> Response:
    """GET a URL, retrying rate limits, server errors and network failures."""
    opener = urllib.request.build_opener(_StripAuthOnRedirect)
    for attempt in range(3):
        try:
            with opener.open(
                urllib.request.Request(url, headers=dict(headers)), timeout=30
            ) as reply:
                return Response(
                    reply.status,
                    {k.lower(): v for k, v in reply.headers.items()},
                    reply.read(),
                )
        except urllib.error.HTTPError as error:
            if (error.code != 429 and error.code < 500) or attempt == 2:
                return Response(
                    error.code,
                    {k.lower(): v for k, v in error.headers.items()},
                    error.read(),
                )
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            if attempt == 2:
                raise RegistryError(f"network error for {url}: {error}") from error
        time.sleep(2**attempt)
    raise AssertionError("unreachable")


def _error_codes(body: bytes) -> set[str]:
    try:
        return {str(e.get("code")) for e in json.loads(body)["errors"]}
    except (ValueError, KeyError, TypeError, AttributeError):
        return set()


class NotPublished(Exception):
    """The registry positively says that the manifest does not exist."""


class AccessDenied(RegistryError):
    """GHCR's ambiguous answer: the package is either absent or private."""


class Registry:
    """The few read-only Registry v2 calls needed for planning."""

    def __init__(
        self,
        registry: str = DEFAULT_REGISTRY,
        transport: Transport = urllib_transport,
        username: str | None = None,
        password: str | None = None,
    ) -> None:
        self.host, _, self.namespace = registry.partition("/")
        local = self.host.split(":")[0] in ("localhost", "127.0.0.1")
        self.base = f"{'http' if local else 'https'}://{self.host}"
        self.transport = transport
        self.credentials = (username or "seqnado", password) if password else None
        self._tokens: dict[str, str] = {}

    def repository(self, name: str) -> str:
        return f"{self.namespace}/{name}" if self.namespace else name

    def reference(self, name: str) -> str:
        return f"{self.host}/{self.repository(name)}"

    def _token(self, challenge: str, repository: str) -> str:
        fields = dict(re.findall(r'(\w+)="([^"]*)"', challenge))
        realm = fields.get("realm")
        if not challenge.lower().startswith("bearer") or not realm:
            raise RegistryError(f"unsupported authentication challenge: {challenge!r}")
        query = {"scope": f"repository:{repository}:pull"}
        if "service" in fields:
            query["service"] = fields["service"]
        headers = {}
        # Never send credentials to a host other than the registry itself.
        if self.credentials and urllib.parse.urlsplit(realm).netloc == self.host:
            pair = ":".join(self.credentials).encode()
            headers["Authorization"] = f"Basic {base64.b64encode(pair).decode()}"
        reply = self.transport(f"{realm}?{urllib.parse.urlencode(query)}", headers)
        if reply.status == 403 and "DENIED" in _error_codes(reply.body):
            raise AccessDenied(f"{repository}: token request denied (403)")
        if reply.status != 200:
            raise RegistryError(
                f"{repository}: authentication failed with HTTP {reply.status}"
            )
        data = json.loads(reply.body)
        return str(data.get("token") or data["access_token"])

    def _get(self, repository: str, path: str, accept: Sequence[str] = ()) -> Response:
        url = f"{self.base}/v2/{repository}/{path}"
        headers = {"Accept": ", ".join(accept)} if accept else {}
        if repository in self._tokens:
            headers["Authorization"] = f"Bearer {self._tokens[repository]}"
        reply = self.transport(url, headers)
        if reply.status == 401 and repository not in self._tokens:
            challenge = reply.headers.get("www-authenticate", "")
            self._tokens[repository] = self._token(challenge, repository)
            return self._get(repository, path, accept)
        return reply

    def manifest(self, name: str, reference: str) -> tuple[str, dict[str, Any]]:
        """Return (digest, manifest or index) for a tag or digest."""
        repository = self.repository(name)
        reply = self._get(
            repository, f"manifests/{reference}", INDEX_TYPES + MANIFEST_TYPES
        )
        if reply.status == 404 and _error_codes(reply.body) & {
            "MANIFEST_UNKNOWN",
            "NAME_UNKNOWN",
        }:
            raise NotPublished(f"{repository}:{reference}")
        if reply.status in (401, 403) and repository in self._tokens:
            raise AccessDenied(f"{repository}: manifest request denied")
        if reply.status != 200:
            raise RegistryError(
                f"{repository}:{reference}: unexpected HTTP {reply.status}"
            )
        digest = f"sha256:{hashlib.sha256(reply.body).hexdigest()}"
        return digest, json.loads(reply.body)

    def config_labels(self, name: str, manifest_digest: str) -> dict[str, str]:
        repository = self.repository(name)
        try:
            _, manifest = self.manifest(name, manifest_digest)
        except NotPublished as error:
            raise RegistryError(
                f"index refers to a missing manifest: {error}"
            ) from None
        reply = self._get(repository, f"blobs/{manifest['config']['digest']}")
        if reply.status != 200:
            raise RegistryError(f"{repository}: config blob HTTP {reply.status}")
        return json.loads(reply.body).get("config", {}).get("Labels") or {}


# ----------------------------------------------------------------- planning


@dataclass(frozen=True)
class Decision:
    action: str  # skip, build or fail
    reason: str
    digest: str | None = None  # OCI index digest when published and correct


def declared_unpublished(root: Path = REPO_ROOT) -> frozenset[str]:
    path = root / "containers" / "unpublished.txt"
    if not path.is_file():
        return frozenset()
    lines = (line.split("#")[0].strip() for line in path.read_text().splitlines())
    return frozenset(filter(None, lines))


def check_published(
    registry: Registry,
    image: Image,
    expected: str,
    unpublished: frozenset[str] = frozenset(),
) -> Decision:
    """Compare one image with what is published under its version tag."""
    tag = f"{image.name}:{image.version}"
    try:
        digest, index = registry.manifest(image.name, image.version)
    except NotPublished:
        return Decision("build", f"{tag} is not published")
    except AccessDenied as error:
        if image.name in unpublished:
            return Decision(
                "build", f"{image.name} is declared new in unpublished.txt ({error})"
            )
        raise RegistryError(
            f"{error}. The package is private, or has never been published. If it "
            f"is new, add {image.name} to containers/unpublished.txt; otherwise "
            "make the package public or fix the credentials."
        ) from None

    if index.get("mediaType") not in INDEX_TYPES and "manifests" not in index:
        return Decision("fail", f"{tag} is a single image, not a multi-platform index")
    platforms = {}
    for entry in index.get("manifests", []):
        platform = entry.get("platform", {})
        platforms[f"{platform.get('os')}/{platform.get('architecture')}"] = entry
    missing = [p for p in PLATFORMS if p not in platforms]
    if missing:
        return Decision("fail", f"{tag} is incomplete: no {', '.join(missing)}")
    for platform in PLATFORMS:
        labels = registry.config_labels(image.name, platforms[platform]["digest"])
        if labels.get(HASH_LABEL) != expected:
            return Decision(
                "fail",
                f"{tag} ({platform}) was published from different inputs; "
                "raise VERSION",
            )
    return Decision("skip", f"{tag} is already published", digest)


def plan(
    registry: Registry, root: Path = REPO_ROOT, base: str | None = None
) -> list[tuple[Image, str, Decision]]:
    """Decide what to do with every image.

    With ``base`` (pull requests), images untouched since then are skipped
    without asking the registry, and a changed smoke test is run even when the
    image itself is already published.
    """
    results = []
    unpublished = declared_unpublished(root)
    for image in discover(root):
        digest = input_hash(image, root)
        changed = changed_since(image, base, root) if base else None
        if base and changed is None:
            decision = Decision("skip", "not changed by this pull request")
        else:
            try:
                decision = check_published(registry, image, digest, unpublished)
            except RegistryError as error:
                decision = Decision("fail", str(error))
            if decision.action == "skip" and changed == "smoke":
                decision = Decision("build", "smoke test changed (test only)")
        results.append((image, digest, decision))
    return results


# -------------------------------------------------------------- size report


def archive_info(archive: Path) -> tuple[str, int]:
    """Return (manifest digest, compressed bytes) for a one-platform OCI tar."""
    with tarfile.open(archive) as tar:

        def load(name: str) -> dict[str, Any]:
            member = tar.extractfile(name)
            if member is None:
                raise ImageError(f"{archive}: {name} is not a file")
            return json.load(member)

        manifests = load("index.json")["manifests"]
        if len(manifests) != 1 or manifests[0]["mediaType"] not in MANIFEST_TYPES:
            raise ImageError(f"{archive}: expected exactly one image manifest")
        digest = manifests[0]["digest"]
        manifest = load(f"blobs/{digest.replace(':', '/')}")
    size = manifest["config"]["size"] + sum(x["size"] for x in manifest["layers"])
    return digest, size


def size_report(name: str, arch: str, size: int, baseline: Path) -> tuple[bool, str]:
    """Return (within the growth limit, one line of text)."""
    data = json.loads(baseline.read_text()) if baseline.is_file() else {}
    before = data.get(name, {}).get(arch)
    text = f"{name} {arch}: {size / 1e6:.1f} MB compressed ({size} bytes)"
    if not before:
        return True, f"{text}; no baseline recorded"
    growth = size / before - 1
    text += f"; baseline {before / 1e6:.1f} MB, {growth:+.1%}"
    return size - before <= before * SIZE_GROWTH_LIMIT, text


# ---------------------------------------------------------------------- CLI


def _append(variable: str, text: str) -> None:
    """Append to a GitHub Actions file such as GITHUB_OUTPUT, if set."""
    path = os.environ.get(variable)
    if path:
        with open(path, "a") as handle:
            handle.write(text + "\n")


def _registry(args: argparse.Namespace) -> Registry:
    return Registry(
        args.registry,
        username=os.environ.get("REGISTRY_USERNAME"),
        password=os.environ.get("REGISTRY_TOKEN"),
    )


def _entry(image: Image, digest: str) -> dict[str, str]:
    return {**asdict(image), "hash": digest}


def cmd_matrix(args: argparse.Namespace) -> int:
    images = discover(args.root)
    print(json.dumps([_entry(i, input_hash(i, args.root)) for i in images]))
    return 0


def cmd_hash(args: argparse.Namespace) -> int:
    print(input_hash(find_image(discover(args.root), args.image), args.root))
    return 0


def cmd_plan(args: argparse.Namespace) -> int:
    results = plan(_registry(args), args.root, args.base)
    rows = ["| Image | Version | Action | Reason |", "|---|---|---|---|"]
    for image, _, decision in results:
        rows.append(
            f"| {image.name} | {image.version} | {decision.action} "
            f"| {decision.reason} |"
        )
    print("\n".join(rows))
    _append("GITHUB_STEP_SUMMARY", "\n".join(rows))
    build = [_entry(i, h) for i, h, d in results if d.action == "build"]
    _append("GITHUB_OUTPUT", f"images={json.dumps(build)}")
    return int(any(d.action == "fail" for _, _, d in results))


def cmd_decide(args: argparse.Namespace) -> int:
    image = find_image(discover(args.root), args.image)
    decision = check_published(
        _registry(args),
        image,
        input_hash(image, args.root),
        declared_unpublished(args.root),
    )
    print(f"{decision.action}: {decision.reason}")
    _append("GITHUB_OUTPUT", f"action={decision.action}")
    return int(decision.action == "fail")


def cmd_verify(args: argparse.Namespace) -> int:
    """Require the image to be published completely and report its digest."""
    image = find_image(discover(args.root), args.image)
    registry = _registry(args)
    # No unpublished list: after publishing, "denied" is never acceptable.
    decision = check_published(registry, image, input_hash(image, args.root))
    if decision.action != "skip":
        print(f"error: {decision.reason}", file=sys.stderr)
        return 1
    reference = f"{registry.reference(image.name)}@{decision.digest}"
    print(reference)
    _append(
        "GITHUB_STEP_SUMMARY",
        f"**{image.name} {image.version}** (for the pin PR):\n\n```\n{reference}\n```",
    )
    return 0


def cmd_check_versions(args: argparse.Namespace) -> int:
    stale = unbumped_images(args.base, args.root)
    for image in stale:
        print(
            f"error: {image.name}: inputs changed but VERSION is still "
            f"{image.version}. Run: python containers/update.py {image.key} "
            f"--base <base branch>",
            file=sys.stderr,
        )
    return int(bool(stale))


def cmd_digest(args: argparse.Namespace) -> int:
    print(archive_info(args.archive)[0])
    return 0


def cmd_archive(args: argparse.Namespace) -> int:
    """Report digest and size of a built image; fail on excessive growth."""
    digest, size = archive_info(args.archive)
    baseline = args.root / "containers" / "size_baseline.json"
    ok, text = size_report(args.name, args.arch, size, baseline)
    print(f"{digest}\n{text}")
    _append("GITHUB_STEP_SUMMARY", text)
    _append("GITHUB_OUTPUT", f"digest={digest}")
    if not ok:
        print(
            f"error: more than {SIZE_GROWTH_LIMIT:.0%} larger than the baseline. "
            "If intended, update containers/size_baseline.json.",
            file=sys.stderr,
        )
    return int(not ok)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n")[0])
    parser.add_argument("--root", type=Path, default=REPO_ROOT)
    parser.add_argument(
        "--registry",
        default=os.environ.get("SEQNADO_IMAGE_REGISTRY", DEFAULT_REGISTRY),
        help="registry and namespace (default: %(default)s)",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("matrix", help="JSON list of images").set_defaults(func=cmd_matrix)
    for name, func, text in (
        ("hash", cmd_hash, "input hash of one image"),
        ("decide", cmd_decide, "skip, build or fail for one image"),
        ("verify", cmd_verify, "check a published image and print its digest"),
    ):
        command = sub.add_parser(name, help=text)
        command.add_argument("image")
        command.set_defaults(func=func)
    command = sub.add_parser("plan", help="skip, build or fail for every image")
    command.add_argument("--base", help="only consider images changed since this ref")
    command.set_defaults(func=cmd_plan)
    command = sub.add_parser("check-versions", help="changed inputs need a new VERSION")
    command.add_argument("--base", required=True)
    command.set_defaults(func=cmd_check_versions)
    command = sub.add_parser("digest", help="manifest digest of an OCI tar")
    command.add_argument("archive", type=Path)
    command.set_defaults(func=cmd_digest)
    command = sub.add_parser("archive", help="digest and size of an OCI tar")
    command.add_argument("archive", type=Path)
    command.add_argument("--name", required=True)
    command.add_argument("--arch", required=True)
    command.set_defaults(func=cmd_archive)

    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (ImageError, RegistryError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
