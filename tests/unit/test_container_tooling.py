"""
Unit tests for the image build tooling in containers/: input hashes, the
skip/build/fail decision against a registry, VERSION bumps and discovery.

No network, pixi or real image folders: repositories are built in tmp_path and
the registry is faked at the HTTP transport.
"""

from __future__ import annotations

import hashlib
import io
import json
import subprocess
import sys
import tarfile
from collections.abc import Mapping, Sequence
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[2] / "containers"))

import images  # noqa: E402
import outdated  # noqa: E402
import update  # noqa: E402

pytestmark = pytest.mark.unit

MANIFEST = """\
[workspace]
name = "x"
platforms = ["linux-64", "linux-aarch64"]

[dependencies]
python = "3.11.*"
# >>> synced from pyproject.toml
click = "<=8"
# <<< synced from pyproject.toml
salmon = "==1.10.3"  # hold
samtools = "==1.22.1"
{tool} = "=={version}"
"""


def write_image(
    root: Path, relative: str, version: str, tool: str = "star", pin: str = "2.7"
) -> Path:
    folder = root / "containers" / relative
    folder.mkdir(parents=True)
    (folder / "pixi.toml").write_text(MANIFEST.format(tool=tool, version=pin))
    (folder / "pixi.lock").write_text("version: 6\n")
    (folder / "VERSION").write_text(f"{version}\n")
    (folder / "smoke.sh").write_text("true\n")
    if relative in ("core", "r"):
        (folder / "Dockerfile").write_text("FROM debian:1\n")
    return folder


def git(root: Path, *args: str) -> None:
    identity = ["-c", "user.name=t", "-c", "user.email=t@example.com"]
    subprocess.run(
        ["git", "-C", str(root), *identity, "-c", "commit.gpgsign=false", *args],
        check=True,
        capture_output=True,
    )


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    write_image(tmp_path, "core", "1.0.0")
    write_image(tmp_path, "tools/macs3", "3.0.3-0", "macs3", "3.0.3")
    write_image(tmp_path, "tools/meme", "5.5.9-0", "meme", "5.5.9")
    (tmp_path / "containers/tools/Dockerfile").write_text("FROM debian:1\n")
    git(tmp_path, "init", "-q")
    git(tmp_path, "add", "-A")
    git(tmp_path, "commit", "-qm", "base")
    return tmp_path


def image(root: Path, key: str) -> images.Image:
    return images.find_image(images.discover(root), key)


def hashes(root: Path) -> dict[str, str]:
    return {i.key: images.input_hash(i, root) for i in images.discover(root)}


# ---------------------------------------------------------------- discovery


def test_discovery(repo: Path):
    found = images.discover(repo)
    assert [i.name for i in found] == [
        "seqnado-core",
        "seqnado-macs3",
        "seqnado-meme",
    ]
    macs3 = image(repo, "seqnado-macs3")
    assert macs3.context == "containers/tools/macs3"
    assert macs3.dockerfile == "containers/tools/Dockerfile"
    assert image(repo, "core").dockerfile == "containers/core/Dockerfile"


def test_incomplete_folder_is_an_error(repo: Path):
    (repo / "containers/tools/meme/pixi.lock").unlink()
    with pytest.raises(images.ImageError, match="pixi.lock"):
        images.discover(repo)


@pytest.mark.parametrize(
    "key,version",
    [("core", "1.0"), ("core", "1.0.0-0"), ("macs3", "3.0.3"), ("macs3", "1;rm -0")],
)
def test_bad_versions_are_rejected(key: str, version: str):
    with pytest.raises(images.ImageError):
        images.parse_version(key, version)


# ------------------------------------------------------------------ hashing


def test_hash_ignores_version_smoke_and_pixi_env(repo: Path):
    before = hashes(repo)
    folder = repo / "containers/core"
    (folder / "VERSION").write_text("2.0.0\n")
    (folder / "smoke.sh").write_text("false\n")
    (folder / ".pixi").mkdir()
    (folder / ".pixi/junk").write_text("x")
    assert hashes(repo) == before


@pytest.mark.parametrize(
    "path,changed",
    [
        ("core/pixi.lock", {"core"}),
        ("core/Dockerfile", {"core"}),
        ("core/extra.yaml", {"core"}),
        ("tools/macs3/pixi.toml", {"macs3"}),
        ("tools/Dockerfile", {"macs3", "meme"}),
    ],
)
def test_hash_changes_only_for_affected_images(
    repo: Path, path: str, changed: set[str]
):
    before = hashes(repo)
    with open(repo / "containers" / path, "a") as handle:
        handle.write("# changed\n")
    assert {k for k, v in hashes(repo).items() if v != before[k]} == changed


def test_hash_includes_the_executable_bit(repo: Path):
    before = hashes(repo)["core"]
    (repo / "containers/core/pixi.lock").chmod(0o755)
    assert hashes(repo)["core"] != before


def test_hash_at_ref_matches_the_working_tree(repo: Path):
    for found in images.discover(repo):
        snapshot = images.snapshot_at(found, "HEAD", repo)
        assert snapshot is not None
        assert snapshot.input_hash == images.input_hash(found, repo)


def test_changed_inputs_need_a_new_version(repo: Path):
    assert images.unbumped_images("HEAD", repo) == []
    (repo / "containers/tools/macs3/pixi.lock").write_text("version: 7\n")
    assert [i.key for i in images.unbumped_images("HEAD", repo)] == ["macs3"]
    (repo / "containers/tools/macs3/VERSION").write_text("3.0.3-1\n")
    assert images.unbumped_images("HEAD", repo) == []


def test_new_image_needs_no_bump(repo: Path):
    write_image(repo, "r", "1.0.0")
    assert images.unbumped_images("HEAD", repo) == []


# ----------------------------------------------------------------- registry


def error(status: int, code: str) -> images.Response:
    return images.Response(
        status, {}, json.dumps({"errors": [{"code": code}]}).encode()
    )


class FakeRegistry:
    """A GHCR-like Registry v2 API: token auth, 403 for unknown packages."""

    def __init__(self) -> None:
        self.tags: dict[tuple[str, str], bytes] = {}
        self.objects: dict[str, bytes] = {}
        self.private: set[str] = set()
        self.override: images.Response | None = None
        self.calls: list[str] = []

    def add(self, body: dict) -> str:
        data = json.dumps(body).encode()
        digest = f"sha256:{hashlib.sha256(data).hexdigest()}"
        self.objects[digest] = data
        return digest

    def publish(
        self,
        name: str,
        tag: str,
        input_hash: str,
        archs: Sequence[str] = ("amd64", "arm64"),
    ) -> str:
        entries = []
        for arch in archs:
            labels = {images.HASH_LABEL: input_hash}
            config = self.add({"architecture": arch, "config": {"Labels": labels}})
            manifest = self.add({"config": {"digest": config}, "layers": []})
            platform = {"os": "linux", "architecture": arch}
            entries.append({"digest": manifest, "platform": platform})
        index = {"mediaType": images.INDEX_TYPES[0], "manifests": entries}
        digest = self.add(index)
        self.tags[name, tag] = self.objects[digest]
        return digest

    def __call__(self, url: str, headers: Mapping[str, str]) -> images.Response:
        self.calls.append(url)
        if self.override:
            return self.override
        path = url.split("ghcr.test", 1)[1]
        known = {name for name, _ in self.tags}
        if path.startswith("/token"):
            name = path.split("repository%3Aorg%2F")[1].split("%3Apull")[0]
            if name not in known or name in self.private:
                return error(403, "DENIED")
            return images.Response(200, {}, b'{"token": "t"}')
        if "Authorization" not in headers:
            challenge = 'Bearer realm="https://ghcr.test/token",service="ghcr.test"'
            return images.Response(401, {"www-authenticate": challenge}, b"")
        _, _, _, name, _, reference = path.split("/")
        body = (
            self.objects.get(reference)
            if reference.startswith("sha256:")
            else self.tags.get((name, reference))
        )
        if body is None:
            return error(404, "MANIFEST_UNKNOWN")
        return images.Response(200, {}, body)


def client(fake: images.Transport) -> images.Registry:
    return images.Registry("ghcr.test/org", transport=fake)


@pytest.fixture
def fake() -> FakeRegistry:
    return FakeRegistry()


def decide(fake, unpublished=frozenset(), version="3.0.3-0", digest="abc"):
    found = images.Image("macs3", "seqnado-macs3", "c", "d", version)
    return images.check_published(client(fake), found, digest, unpublished)


def test_published_and_matching_is_skipped(fake: FakeRegistry):
    digest = fake.publish("seqnado-macs3", "3.0.3-0", "abc")
    decision = decide(fake)
    assert (decision.action, decision.digest) == ("skip", digest)


def test_missing_tag_is_built(fake: FakeRegistry):
    fake.publish("seqnado-macs3", "3.0.3-0", "abc")
    assert decide(fake, version="3.0.3-1").action == "build"


def test_different_inputs_fail(fake: FakeRegistry):
    fake.publish("seqnado-macs3", "3.0.3-0", "old")
    decision = decide(fake)
    assert decision.action == "fail"
    assert "raise VERSION" in decision.reason


def test_missing_platform_fails(fake: FakeRegistry):
    fake.publish("seqnado-macs3", "3.0.3-0", "abc", archs=["amd64"])
    decision = decide(fake)
    assert decision.action == "fail"
    assert "linux/arm64" in decision.reason


def test_single_image_under_the_tag_fails(fake: FakeRegistry):
    fake.publish("seqnado-macs3", "3.0.3-0", "abc")
    fake.tags["seqnado-macs3", "3.0.3-0"] = json.dumps(
        {"mediaType": images.MANIFEST_TYPES[0], "config": {}}
    ).encode()
    assert decide(fake).action == "fail"


@pytest.mark.parametrize("private", [False, True])
def test_denied_is_an_error_unless_declared_new(fake: FakeRegistry, private: bool):
    if private:
        fake.publish("seqnado-macs3", "3.0.3-0", "abc")
        fake.private.add("seqnado-macs3")
    with pytest.raises(images.RegistryError, match="unpublished.txt"):
        decide(fake)
    assert decide(fake, frozenset({"seqnado-macs3"})).action == "build"


@pytest.mark.parametrize(
    "response",
    [
        error(401, "UNAUTHORIZED"),
        error(429, "TOOMANYREQUESTS"),
        error(500, "UNKNOWN"),
        images.Response(404, {}, b"<html>not found</html>"),
    ],
)
def test_other_errors_are_never_missing(response: images.Response):
    with pytest.raises(images.RegistryError):
        decide(lambda url, headers: response, frozenset({"seqnado-macs3"}))


def test_bad_credentials_are_an_error():
    def transport(url: str, headers: Mapping[str, str]) -> images.Response:
        if "/token" in url:
            return error(401, "UNAUTHORIZED")
        challenge = 'Bearer realm="https://ghcr.test/token"'
        return images.Response(401, {"www-authenticate": challenge}, b"")

    with pytest.raises(images.RegistryError, match="authentication failed"):
        decide(transport, frozenset({"seqnado-macs3"}))


def test_credentials_only_go_to_the_registry_host():
    seen: list[Mapping[str, str]] = []

    def transport(url: str, headers: Mapping[str, str]) -> images.Response:
        seen.append(headers)
        if url.startswith("https://elsewhere"):
            return images.Response(200, {}, b'{"token": "t"}')
        if "Authorization" not in headers:
            challenge = 'Bearer realm="https://elsewhere/token"'
            return images.Response(401, {"www-authenticate": challenge}, b"")
        return error(404, "MANIFEST_UNKNOWN")

    registry = images.Registry("ghcr.test/org", transport, "u", "secret")
    with pytest.raises(images.NotPublished):
        registry.manifest("seqnado-macs3", "1")
    assert not any(h.get("Authorization", "").startswith("Basic") for h in seen)


def publish_all(fake: FakeRegistry, root: Path) -> None:
    for found in images.discover(root):
        fake.publish(found.name, found.version, images.input_hash(found, root))


def actions(fake: FakeRegistry, root: Path, base: str | None) -> dict[str, str]:
    return {i.key: d.action for i, _, d in images.plan(client(fake), root, base)}


def test_untouched_images_build_nothing_on_a_pull_request(
    repo: Path, fake: FakeRegistry
):
    (repo / "README.md").write_text("docs only\n")
    assert set(actions(fake, repo, "HEAD").values()) == {"skip"}
    assert not fake.calls


def test_plan_builds_only_the_bumped_image(repo: Path, fake: FakeRegistry):
    publish_all(fake, repo)
    folder = repo / "containers/tools/macs3"
    (folder / "pixi.lock").write_text("version: 7\n")
    assert actions(fake, repo, None)["macs3"] == "fail"
    (folder / "VERSION").write_text("3.0.3-1\n")
    for base in (None, "HEAD"):
        assert actions(fake, repo, base) == {
            "core": "skip",
            "macs3": "build",
            "meme": "skip",
        }


def test_changed_smoke_test_is_run_on_pull_requests_only(
    repo: Path, fake: FakeRegistry
):
    publish_all(fake, repo)
    (repo / "containers/core/smoke.sh").write_text("echo new\n")
    assert actions(fake, repo, "HEAD")["core"] == "build"
    assert actions(fake, repo, None)["core"] == "skip"


# ------------------------------------------------------------- size report


def oci_archive(path: Path, size: int) -> str:
    manifest = json.dumps(
        {"config": {"size": 10}, "layers": [{"size": size - 10}]}
    ).encode()
    digest = hashlib.sha256(manifest).hexdigest()
    entry = {"mediaType": images.MANIFEST_TYPES[0], "digest": f"sha256:{digest}"}
    files = {
        "index.json": json.dumps({"manifests": [entry]}).encode(),
        f"blobs/sha256/{digest}": manifest,
    }
    with tarfile.open(path, "w") as tar:
        for name, data in files.items():
            member = tarfile.TarInfo(name)
            member.size = len(data)
            tar.addfile(member, io.BytesIO(data))
    return f"sha256:{digest}"


@pytest.mark.parametrize("size,ok", [(1100, True), (1101, False), (500, True)])
def test_size_growth_limit(tmp_path: Path, size: int, ok: bool):
    digest = oci_archive(tmp_path / "image.tar", size)
    assert images.archive_info(tmp_path / "image.tar") == (digest, size)
    baseline = tmp_path / "baseline.json"
    baseline.write_text(json.dumps({"seqnado-r": {"amd64": 1000}}))
    assert images.size_report("seqnado-r", "amd64", size, baseline)[0] is ok
    assert images.size_report("seqnado-r", "arm64", size, baseline)[0]


# ------------------------------------------------------------------ updates


def fake_pixi(command: Sequence[str]) -> None:
    """Stand in for `pixi lock`: the lock file follows the manifest."""
    manifest = Path(command[command.index("--manifest-path") + 1])
    digest = hashlib.sha256(manifest.read_bytes()).hexdigest()
    (manifest.parent / "pixi.lock").write_text(f"version: 6\n# {digest}\n")


@pytest.fixture
def locked(repo: Path) -> Path:
    for found in images.discover(repo):
        fake_pixi(["pixi", "--manifest-path", str(repo / found.context / "pixi.toml")])
    git(repo, "commit", "-qam", "lock")
    return repo


def run_update(root: Path, key: str, *changes: str, **kwargs) -> str:
    kwargs.setdefault("run", fake_pixi)
    return update.update(key, changes, root=root, **kwargs)[1]


def test_new_tool_version_starts_at_build_zero(locked: Path):
    assert run_update(locked, "macs3", "3.1.1") == "3.1.1-0"
    assert (
        'macs3 = "==3.1.1"' in (locked / "containers/tools/macs3/pixi.toml").read_text()
    )
    assert run_update(locked, "macs3") == "3.1.1-0"


def test_other_tool_change_increments_the_build_once(locked: Path):
    assert run_update(locked, "macs3", "samtools=1.25") == "3.0.3-1"
    assert run_update(locked, "macs3", "samtools=1.26") == "3.0.3-1"


def test_shared_dockerfile_change_increments_the_build(locked: Path):
    (locked / "containers/tools/Dockerfile").write_text("FROM debian:2\n")
    assert run_update(locked, "meme") == "5.5.9-1"


def test_core_dependency_change_is_a_minor_bump(locked: Path):
    assert run_update(locked, "core", "samtools=1.25") == "1.1.0"


def test_core_relock_is_a_patch_bump_and_no_change_is_none(locked: Path):
    assert run_update(locked, "core") == "1.0.0"
    (locked / "containers/core/pixi.lock").write_text("version: 7\n")
    assert run_update(locked, "core", run=lambda command: None) == "1.0.1"


def test_edit_made_before_update_is_noticed(locked: Path):
    """generate_environments.py edits pixi.toml, then `update.py core` follows."""
    manifest = locked / "containers/core/pixi.toml"
    manifest.write_text(manifest.read_text().replace('"<=8"', '"<=9"'))
    assert run_update(locked, "core") == "1.1.0"


def test_upgrade_all_excludes_held_packages(locked: Path):
    commands: list[Sequence[str]] = []
    run_update(locked, "core", upgrade_all=True, run=commands.append)
    upgrade = commands[0]
    excluded = {upgrade[i + 1] for i, a in enumerate(upgrade) if a == "--exclude"}
    assert upgrade[:2] == ["pixi", "upgrade"]
    assert excluded == {"python", "click", "salmon"}


def test_failed_lock_changes_nothing(locked: Path):
    def fail(command: Sequence[str]) -> None:
        raise subprocess.CalledProcessError(1, command)

    before = hashes(locked)
    with pytest.raises(images.ImageError, match="nothing changed"):
        run_update(locked, "core", "samtools=9", run=fail)
    assert hashes(locked) == before


def test_unknown_package_is_rejected(locked: Path):
    with pytest.raises(images.ImageError, match="not a dependency"):
        run_update(locked, "core", "samtoolz=1")


def test_set_dependency_handles_tables_and_comments():
    manifest = (
        '[target.linux-64.pypi-dependencies]\nfoo = { version = "==1", x = 1 }\n'
        '[dependencies]\n"Bar_baz" = "1"  # hold\n[workspace]\nfoo = "keep"\n'
    )
    result = update.set_dependency(manifest, "foo", "2")
    result = update.set_dependency(result, "bar-baz", ">=3")
    assert 'foo = { version = "==2", x = 1 }' in result
    assert '"Bar_baz" = ">=3"  # hold' in result
    assert 'foo = "keep"' in result


# ----------------------------------------------------------------- outdated


def test_outdated_requires_both_architectures(repo: Path):
    def fetch(url: str):
        package = url.rsplit("/", 1)[-1]
        if "bioconda" not in url or package not in ("macs3", "samtools", "salmon"):
            return None
        files = [
            ("3.1.0", "linux-64"),
            ("3.1.0", "linux-aarch64"),
            ("3.2.0", "linux-64"),
            ("4.0.0rc1", "noarch"),
        ]
        return {"files": [{"version": v, "attrs": {"subdir": s}} for v, s in files]}

    rows = outdated.outdated(repo, fetch)
    assert ("macs3", "macs3", "3.0.3", "3.1.0") in rows
    assert not any(row[1] == "salmon" for row in rows)
    assert "`python containers/update.py macs3 3.1.0`" in outdated.report(rows)
