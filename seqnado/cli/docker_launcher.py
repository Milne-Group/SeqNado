"""Run SeqNado workflow commands with ``--preset ld`` inside the launcher image.

Apptainer does not run on macOS. When the effective preset is ``ld`` and the host
has neither Apptainer nor Singularity, ``pipeline`` and ``genomes build`` re-run
themselves (:class:`LauncherCommand`, :func:`dispatch_to_launcher`) in
an image that holds SeqNado and Apptainer (``containers/seqnado/Dockerfile``).
Docker only delivers a Linux host: rules still run in their Apptainer images.

Every host path the run needs is mounted at the same path, both in the Docker
container and (through ``APPTAINER_BINDPATH``) in the rule containers inside it.
"""

from __future__ import annotations

import csv
import getpass
import json
import os
import pwd
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from importlib.metadata import version as package_version
from pathlib import Path
from typing import Iterator, Mapping, Sequence

import typer
import yaml
from loguru import logger
from typer.core import TyperCommand

from seqnado.config.configs import UserFriendlyError

IMAGE_REPOSITORY = "ghcr.io/milne-group/seqnado"
#: Selects a locally built launcher image (required for unreleased versions).
IMAGE_ENV = "SEQNADO_LAUNCHER_IMAGE"
#: Overrides the named volume that holds the launcher HOME and Apptainer cache.
VOLUME_ENV = "SEQNADO_LAUNCHER_VOLUME"
#: Set inside the launcher so that it never starts another one.
IN_LAUNCHER_ENV = "SEQNADO_IN_LAUNCHER"
CONTAINER_HOME = "/seqnado-home"

#: Docker's default seccomp profile plus the system calls Apptainer needs to
#: create user namespaces and mount images (see the NOTICE.md beside it).
SECCOMP_PROFILE = Path(__file__).resolve().parents[1] / "data" / "seccomp" / "launcher.json"
#: What Apptainer needs from Docker to run SIF images as an unprivileged user:
#: the profile above and FUSE. No capabilities and no ``--privileged``. Verified
#: on Docker Desktop (engine 29.10.1, linux/arm64, kernel 7.0.14-linuxkit) with
#: Apptainer 1.6.1; not verified on amd64. The image also sets
#: ``enable underlay = preferred`` in apptainer.conf.
DOCKER_SECURITY_ARGS: tuple[str, ...] = (
    "--security-opt",
    f"seccomp={SECCOMP_PROFILE}",
    "--device",
    "/dev/fuse",
)

#: Host environment variables copied into the launcher. Nothing else is passed.
_FORWARDED_ENV = ("SEQNADO_CONFIG", "SEQNADO_MCC_VIEWPOINTS")
_RELEASE_VERSION = re.compile(r"\d+(\.\d+)*((a|b|rc)\d+)?(\.post\d+)?")
#: Directories of the launcher image that a host mount must not hide.
_IMAGE_DIRS = tuple(
    Path(p)
    for p in (
        "/bin", "/boot", "/dev", "/etc", "/lib", "/lib64", "/proc", "/root",
        "/run", "/sbin", "/sys", "/usr", CONTAINER_HOME,
    )
)
#: Directories too wide to expose because one file in them is needed.
_WIDE_DIRS = tuple(
    Path(p)
    for p in (
        "/", "/Users", "/Volumes", "/home", "/private", "/tmp", "/private/tmp",
        "/var", "/private/var",
    )
)
_SCANNED_SUFFIXES = {".yaml", ".yml", ".json", ".csv", ".conf"}
_MAX_SCANNED_BYTES = 5 * 1024 * 1024

#: Source path -> writable. The destination is always the source path.
Mounts = dict[Path, bool]


def should_dispatch(preset: str | None, profile: Path | None) -> bool:
    """Whether this ``pipeline`` call has to run inside the launcher image."""
    return (
        profile is None
        and (preset or "").lower() == "ld"
        and not os.environ.get(IN_LAUNCHER_ENV)
        and not shutil.which("apptainer")
        and not shutil.which("singularity")
    )


def resolve_image() -> str:
    """Return the launcher image for the installed SeqNado version."""
    override = os.environ.get(IMAGE_ENV)
    if override:
        return override
    version = package_version("seqnado")
    if not _RELEASE_VERSION.fullmatch(version):
        raise UserFriendlyError(
            f"SeqNado {version} is not a release, so no launcher image is published "
            f"for it. Build one from your checkout and select it with {IMAGE_ENV}:\n"
            "  uv build --wheel --out-dir dist/launcher .\n"
            "  docker build -f containers/seqnado/Dockerfile "
            "--build-context wheel=dist/launcher -t seqnado:candidate .\n"
            f"  export {IMAGE_ENV}=seqnado:candidate"
        )
    return f"{IMAGE_REPOSITORY}:{version}"


# -------------------------------- Mounts --------------------------------------


def _account_home() -> Path:
    """The user's home directory according to the system, not ``$HOME``."""
    try:
        return Path(pwd.getpwuid(os.getuid()).pw_dir)
    except KeyError:
        return Path.home()


def _is_wide(path: Path) -> bool:
    """Whether mounting ``path`` would expose the home directory or more."""
    homes = {_account_home(), Path(os.path.realpath(_account_home()))}
    return path in _WIDE_DIRS or any(home.is_relative_to(path) for home in homes)


class _MountCollector:
    """Find the host paths a pipeline run reads from outside its project."""

    def __init__(self, project: Path):
        self.project = project
        self.mounts: Mounts = {project: True}
        self._scanned: set[Path] = set()
        self._walked: set[Path] = set()
        self._followed: set[tuple[Path, bool]] = set()

    def _mount(self, path: Path, writable: bool) -> None:
        if path == Path("/") or any(path.is_relative_to(d) for d in _IMAGE_DIRS):
            logger.debug(f"Not mounting {path}: the launcher image has its own")
            return
        self.mounts[path] = writable or self.mounts.get(path, False)

    def follow(self, path: Path, writable: bool = False) -> None:
        """Mount ``path`` and, if it is a symlink, every step to its target."""
        path = Path(os.path.abspath(path))
        if (path, writable) in self._followed or not path.exists():
            return
        self._followed.add((path, writable))

        steps = [path]
        while steps[-1].is_symlink() and len(steps) < 40:
            target = os.path.join(steps[-1].parent, os.readlink(steps[-1]))
            steps.append(Path(os.path.normpath(target)))
        real = Path(os.path.realpath(path))
        if real not in steps:
            steps.append(real)

        for step in steps:
            # Another name for something inside the project stays writable
            step_writable = writable or Path(os.path.realpath(step)).is_relative_to(
                self.project
            )
            if step.is_dir():
                if _is_wide(step):
                    logger.debug(f"Not mounting {step}: it contains too much")
                else:
                    self._mount(step, step_writable)
            else:
                # The directory, so that companions (.fai, .bai) come with it
                parent = step.parent
                self._mount(step if _is_wide(parent) else parent, step_writable)

        if real.is_dir() and not _is_wide(real):
            self.walk_links(real, writable)

    def walk_links(self, directory: Path, writable: bool = False) -> None:
        """Follow every symlink below ``directory``."""
        if directory in self._walked:
            return
        self._walked.add(directory)
        for root, dirs, files in os.walk(directory):
            root_path = Path(root)
            dirs[:] = [
                d
                for d in dirs
                if d != ".git"
                and not (d == "conda" and root_path.name == ".snakemake")
                # Virtualenvs link to host interpreters that are no use in Linux
                and not (root_path / d / "pyvenv.cfg").exists()
            ]
            for name in (*dirs, *files):
                link = root_path / name
                if not link.is_symlink():
                    continue
                # Linked output directories (e.g. to scratch) have to be writable
                is_output = link.is_dir() and link.is_relative_to(self.project) and (
                    link.relative_to(self.project).parts[0]
                    in ("seqnado_output", ".snakemake")
                )
                self.follow(link, writable or is_output)

    def add_value(self, value: str) -> None:
        """Mount the paths named in a config value or command-line token."""
        if self._add_path(value):
            return
        try:
            tokens = shlex.split(value)
        except ValueError:
            tokens = value.split()
        for token in tokens:
            if token.startswith("-") and "=" in token:
                token = token.split("=", 1)[1]
            if not self._add_path(token):
                for part in re.split("[:,]", token):
                    self._add_path(part)

    def _add_path(self, value: str) -> bool:
        """Mount ``value`` if it is a path or an index prefix that exists."""
        # Relative paths that stay inside the project are already mounted
        if not (value.startswith(("/", "~", "..")) or "/../" in value):
            return False
        try:
            path = Path(value).expanduser()
            if not path.is_absolute():
                path = self.project / path
            path = Path(os.path.abspath(path))
            if path.exists():
                self.follow(path)
                self.scan(path)
                return True
            # A prefix such as a Bowtie2 index: hg38 -> hg38.1.bt2, ...
            if not path.name or not path.parent.is_dir():
                return False
            matches = [
                p for p in path.parent.iterdir() if p.name.startswith(f"{path.name}.")
            ]
            for match in matches:
                self.follow(match)
            return bool(matches)
        except (OSError, RuntimeError):  # not a usable path
            return False

    def scan(self, path: Path) -> None:
        """Mount the paths listed inside a config, sample sheet or profile."""
        if path.suffix.lower() not in _SCANNED_SUFFIXES or path in self._scanned:
            return
        self._scanned.add(path)
        try:
            if not path.is_file() or path.stat().st_size > _MAX_SCANNED_BYTES:
                return
            values = list(_strings_in(path))
        except (OSError, ValueError, yaml.YAMLError, csv.Error) as exc:
            logger.debug(f"Could not look for paths in {path}: {exc}")
            return
        for value in values:
            self.add_value(value)


def _strings_in(path: Path) -> Iterator[str]:
    """Yield the strings held by a YAML, JSON, CSV or ``.conf`` file."""
    text = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".csv":
        for row in csv.reader(text.splitlines()):
            yield from row
        return
    if suffix == ".conf":
        for line in text.splitlines():
            if line.startswith("DATABASE"):  # DATABASE <name> <index path>
                yield line.split(maxsplit=2)[-1].strip()
            elif not line.startswith("#"):
                yield line
        return

    if suffix == ".json":
        data = json.loads(text)
    else:
        # SeqNado configs may carry Python tags that safe_load rejects
        loader = type("_AnyTagLoader", (yaml.SafeLoader,), {})
        loader.add_multi_constructor("", lambda *_: None)
        data = yaml.load(text, Loader=loader)

    pending = [data]
    while pending:
        item = pending.pop()
        if isinstance(item, dict):
            pending.extend(item.values())
        elif isinstance(item, (list, tuple)):
            pending.extend(item)
        elif isinstance(item, str):
            yield item


def _without_nested(mounts: Mounts) -> Mounts:
    """Drop mounts already covered by a parent; parents come first."""
    kept: Mounts = {}
    for path in sorted(mounts, key=lambda p: (len(p.parts), str(p))):
        parent = next((p for p in path.parents if p in kept), None)
        if parent is None or (mounts[path] and not kept[parent]):
            kept[path] = mounts[path]
    return kept


def collect_mounts(
    project: Path, args: Sequence[str], writable: Sequence[Path] = ()
) -> Mounts:
    """Return the paths to mount (at the same place) and whether each is writable.

    The project is writable; everything outside it is read-only, apart from
    linked output directories, a ``--directory`` given by the user and the
    ``writable`` directories (which have to exist).
    """
    if _is_wide(project):
        raise UserFriendlyError(
            f"Run SeqNado from a project directory, not from {project}: the launcher "
            "does not mount your home directory or anything above it."
        )
    if any(project.is_relative_to(d) for d in _IMAGE_DIRS):
        raise UserFriendlyError(f"The launcher image has its own {project}: use another project directory.")

    collector = _MountCollector(project)
    collector.walk_links(project)

    for pattern in ("config_*.yaml", "metadata*.csv"):
        for path in sorted(project.glob(pattern)):
            collector.scan(path)

    outputs = [Path(os.path.abspath(path)) for path in writable]
    for index, token in enumerate(args):
        if index and args[index - 1] in ("--directory", "-d"):
            outputs.append(Path(os.path.abspath(project / Path(token).expanduser())))
    for output in outputs:
        real = Path(os.path.realpath(output))
        # A directory left out of the mounts would lose everything written to it
        if any(
            _is_wide(p) or any(p.is_relative_to(d) for d in _IMAGE_DIRS)
            for p in (output, real)
        ):
            raise UserFriendlyError(
                f"Cannot write to {output} from the launcher: it is your home "
                "directory, contains it, or is a system directory. Choose a "
                "subdirectory."
            )
        collector.follow(output, writable=True)

    for index, token in enumerate(args):
        previous = args[index - 1] if index else ""
        if previous in ("--configfile", "--configfiles", "--workflow-profile"):
            # Relative paths included, so that their contents are read
            path = project / Path(token).expanduser()
            collector.follow(path)
            for found in [path, *sorted(path.glob("*.yaml"))]:
                collector.scan(found)
        if token.startswith("--") and "=" in token:
            token = token.split("=", 1)[1]
        collector.add_value(token)

    # Genome config, FastQ Screen config and user profile
    config_home = Path(os.path.abspath(os.getenv("SEQNADO_CONFIG") or Path.home()))
    for directory in {config_home, Path.home()}:
        seqnado_dir = directory / ".config" / "seqnado"
        collector.follow(seqnado_dir)
        for name in ("genome_config.json", "fastq_screen.conf"):
            collector.scan(seqnado_dir / name)
    profile = _user_profile()
    if profile:
        collector.follow(profile)
        for path in sorted(profile.glob("*.yaml")):
            collector.scan(path)

    if os.environ.get("SEQNADO_MCC_VIEWPOINTS"):
        collector.add_value(os.path.abspath(os.environ["SEQNADO_MCC_VIEWPOINTS"]))

    return _without_nested(collector.mounts)


def _user_profile() -> Path | None:
    """The ``ld`` profile installed by ``seqnado init``, if there is one."""
    profile = Path.home() / ".config" / "snakemake" / "profile_local_docker"
    return profile if profile.is_dir() else None


def _seqnado_dir() -> Path:
    return Path.home() / ".config" / "seqnado"


def _home_mounts(write_config: bool = False) -> list[tuple[Path, str, bool]]:
    """Host config directories that SeqNado looks for under HOME in the launcher."""
    mounts = []
    if _seqnado_dir().is_dir():
        mounts.append(
            (_seqnado_dir(), f"{CONTAINER_HOME}/.config/seqnado", write_config)
        )
    profile = _user_profile()
    if profile:
        target = f"{CONTAINER_HOME}/.config/snakemake/profile_local_docker"
        mounts.append((profile, target, False))
    return mounts


def _prepare_genome_config() -> None:
    """Make sure a new genome config written in the launcher reaches the host."""
    directory = _seqnado_dir()
    directory.mkdir(parents=True, exist_ok=True)
    config = directory / "genome_config.json"
    if config.is_symlink() and not os.path.isabs(os.readlink(config)):
        # It would dangle in the launcher, and be replaced by a new, empty config
        raise UserFriendlyError(
            f"{config} is a relative symlink, which the launcher cannot follow. "
            "Replace it with the file itself or with an absolute symlink."
        )


def _check_mountable(path: str) -> None:
    """Reject paths that ``--mount`` or ``APPTAINER_BINDPATH`` cannot express."""
    if any(char in path for char in ',:"'):
        raise UserFriendlyError(
            f"Cannot mount '{path}': paths containing a comma, colon or double quote "
            "cannot be passed to Docker and Apptainer. Rename it, or link to it "
            "from a path without these characters and use that path."
        )


def _mount_arg(source: Path, target: str, writable: bool) -> str:
    _check_mountable(str(source))
    _check_mountable(target)
    return f"type=bind,source={source},target={target}" + ("" if writable else ",readonly")


def bind_path(mounts: Mounts) -> str:
    """``APPTAINER_BINDPATH`` giving rule containers the same view."""
    for path in mounts:
        _check_mountable(str(path))
    return ",".join(
        f"{path}:{path}" + ("" if writable else ":ro")
        for path, writable in mounts.items()
    )


# -------------------------------- Docker --------------------------------------


def build_run_argv(
    image: str,
    args: Sequence[str],
    project: Path,
    mounts: Mounts,
    identity_dir: Path,
    volume: str,
    tty: bool,
    write_config: bool = False,
) -> list[str]:
    """Build the ``docker run`` command. ``args`` are passed on unchanged."""
    env = {
        "HOME": CONTAINER_HOME,
        "APPTAINER_CACHEDIR": f"{CONTAINER_HOME}/.apptainer/cache",
        "APPTAINER_TMPDIR": f"{CONTAINER_HOME}/.apptainer/tmp",
        "APPTAINER_BINDPATH": bind_path(mounts),
        IN_LAUNCHER_ENV: "1",
        "USER": _username(),
        "LOGNAME": _username(),
    }
    env.update({k: os.environ[k] for k in _FORWARDED_ENV if os.environ.get(k)})
    if env.get("SEQNADO_CONFIG"):
        env["SEQNADO_CONFIG"] = os.path.abspath(env["SEQNADO_CONFIG"])

    command = ["docker", "run", "--rm", "--init", *DOCKER_SECURITY_ARGS]
    if tty:
        command.append("-it")
    command += ["--user", f"{os.getuid()}:{os.getgid()}"]
    command += ["--mount", f"type=volume,source={volume},target={CONTAINER_HOME}"]
    for name in ("passwd", "group"):
        command += ["--mount", _mount_arg(identity_dir / name, f"/etc/{name}", False)]
    for path, writable in mounts.items():
        command += ["--mount", _mount_arg(path, str(path), writable)]
    for source, target, writable in _home_mounts(write_config):
        command += ["--mount", _mount_arg(source, target, writable)]
    for key, value in env.items():
        command += ["-e", f"{key}={value}"]
    command += ["-w", str(project), image, *args]
    return command


def _username() -> str:
    try:
        return getpass.getuser()
    except (KeyError, OSError):
        return "seqnado"


def _write_identity(directory: Path) -> None:
    """Apptainer needs a passwd entry for the user it runs as."""
    uid, gid = os.getuid(), os.getgid()
    passwd = "root:x:0:0:root:/root:/bin/sh\n"
    group = "root:x:0:\n"
    if uid:
        passwd += f"seqnado:x:{uid}:{gid}::{CONTAINER_HOME}:/bin/bash\n"
    if gid:
        group += f"seqnado:x:{gid}:\n"
    (directory / "passwd").write_text(passwd)
    (directory / "group").write_text(group)


def _docker(*args: str, capture: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(["docker", *args], capture_output=capture, text=True)


def _require_docker() -> None:
    if not shutil.which("docker"):
        raise UserFriendlyError(
            "`--preset ld` needs Apptainer, Singularity or Docker, and none was found. "
            "On macOS, install Docker Desktop "
            "(https://docs.docker.com/desktop/setup/install/mac-install/) and start it."
        )
    result = _docker("version", "--format", "{{.Server.Version}}")
    if result.returncode != 0:
        raise UserFriendlyError(
            "Cannot reach the Docker daemon. Start Docker Desktop, wait until it says "
            f"it is running, and try again.\n{result.stderr.strip()}"
        )


def _ensure_image(image: str) -> None:
    if _docker("image", "inspect", image).returncode == 0:
        return
    logger.info(f"Pulling the SeqNado launcher image {image}")
    if _docker("pull", image, capture=False).returncode != 0:
        raise UserFriendlyError(
            f"Could not pull {image}. Check your network connection, or set "
            f"{IMAGE_ENV} to a launcher image you have built."
        )


def _prepare_volume(image: str, volume: str) -> None:
    """New named volumes belong to root: hand the launcher HOME to the user."""
    script = (
        'cd "$2" && mkdir -p .apptainer/cache .apptainer/tmp .cache '
        ".config/seqnado .config/snakemake "
        '&& chown "$1" . .apptainer .apptainer/cache .apptainer/tmp .cache '
        ".config .config/seqnado .config/snakemake"
    )
    result = _docker(
        "run", "--rm", "--network", "none", "--user", "0:0",
        "--mount", f"type=volume,source={volume},target={CONTAINER_HOME}",
        "--entrypoint", "/bin/sh", image,
        "-c", script, "sh", f"{os.getuid()}:{os.getgid()}", CONTAINER_HOME,
    )
    if result.returncode != 0:
        raise UserFriendlyError(
            f"Could not prepare the Docker volume {volume}:\n{result.stderr.strip()}"
        )


def memory_advice(total_bytes: int | None) -> str:
    """Explain a likely out-of-memory kill and how to give Docker more memory."""
    limit = (
        f" Docker has {total_bytes / 1024**3:.1f} GiB of memory."
        if total_bytes
        else ""
    )
    return (
        f"A process was killed, probably because it ran out of memory.{limit} "
        "Raise the limit in Docker Desktop under Settings > Resources > Memory, "
        "then apply and restart. Fewer cores (-c) also lowers peak memory. STAR "
        "needs about as much memory as the size of its index, around 30 GB for a "
        "full human genome."
    )


def report_out_of_memory(
    events: Path = Path("/sys/fs/cgroup/memory.events"),
) -> None:
    """Inside the launcher, after a failed run: report any out-of-memory kill."""
    if not os.environ.get(IN_LAUNCHER_ENV):
        return
    try:
        if not re.search(r"^oom_kill [1-9]", events.read_text(), re.MULTILINE):
            return
    except OSError:
        return
    total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    logger.error(memory_advice(total))


def _wait(command: list[str]) -> int:
    process = subprocess.Popen(command)
    while True:
        try:
            code = process.wait()
            break
        except KeyboardInterrupt:
            # Docker receives Ctrl-C as well and passes it on to Snakemake,
            # which needs time to shut down cleanly
            continue
    return 128 - code if code < 0 else code


def launch(
    args: Sequence[str],
    writable: Sequence[Path] = (),
    write_config: bool = False,
) -> int:
    """Run ``seqnado <args>`` in the launcher image and return its exit code.

    ``writable`` are output directories outside the project. ``write_config``
    lets the run update ``~/.config/seqnado`` (the genome config).
    """
    _require_docker()
    image = resolve_image()
    project = Path.cwd().resolve()
    if write_config:
        _prepare_genome_config()
    mounts = collect_mounts(project, args, writable)
    bind_path(mounts)  # fail on unusable paths before pulling anything
    _ensure_image(image)
    volume = os.environ.get(VOLUME_ENV) or f"seqnado-launcher-{os.getuid()}"
    _prepare_volume(image, volume)

    logger.info(f"Apptainer not found: running in Docker with {image}")
    for path, writable in mounts.items():
        logger.debug(f"Mounting {path} ({'read-write' if writable else 'read-only'})")

    with tempfile.TemporaryDirectory(prefix="seqnado-launcher-") as tmp:
        identity = Path(tmp).resolve()
        _write_identity(identity)
        command = build_run_argv(
            image=image,
            args=args,
            project=project,
            mounts=mounts,
            identity_dir=identity,
            volume=volume,
            tty=sys.stdin.isatty() and sys.stdout.isatty(),
            write_config=write_config,
        )
        logger.debug(shlex.join(command))
        code = _wait(command)

    if code == 137:  # the launcher itself was killed
        info = _docker("info", "--format", "{{.MemTotal}}")
        total = info.stdout.strip()
        logger.error(memory_advice(int(total) if total.isdigit() else None))
    return code


# ------------------------------ CLI commands ----------------------------------

_ORIGINAL_ARGS = "seqnado.original_args"


class LauncherCommand(TyperCommand):
    """A command that can run in the launcher.

    Keeps the tokens as typed, so that :func:`dispatch_to_launcher` can run the
    same command there, and reports out-of-memory kills when a run fails there.
    """

    def parse_args(self, ctx, args):
        ctx.meta[_ORIGINAL_ARGS] = list(args)
        return super().parse_args(ctx, args)

    def invoke(self, ctx):
        try:
            return super().invoke(ctx)
        except typer.Exit as exc:
            if exc.exit_code:
                report_out_of_memory()
            raise


def dispatch_to_launcher(
    ctx: typer.Context,
    preset: str | None,
    profile: Path | None,
    *,
    writable: Sequence[Path] = (),
    write_config: bool = False,
) -> None:
    """Without Apptainer/Singularity, run this ``--preset ld`` command in Docker.

    Returns if the command should run here. Otherwise runs it in the launcher
    and raises ``typer.Exit`` with its exit code. The command must use
    ``cls=LauncherCommand``.
    """
    if not should_dispatch(preset, profile):
        return

    names: list[str] = []
    current = ctx
    while current.parent is not None:  # the root is the `seqnado` program itself
        names.insert(0, current.info_name)
        current = current.parent

    try:
        code = launch(
            [*names, *ctx.meta[_ORIGINAL_ARGS]],
            writable=writable,
            write_config=write_config,
        )
    except UserFriendlyError as exc:
        logger.error(str(exc))
        raise typer.Exit(code=1) from exc
    raise typer.Exit(code=code)
