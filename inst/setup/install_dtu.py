#!/usr/bin/env python3
"""Install an operator-supplied DTU archive without changing its contents."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shlex
import shutil
import stat
import subprocess
import tarfile
import tempfile
import zipfile


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def archive_path(root, name):
    relative = PurePosixPath(name)
    if relative.is_absolute() or ".." in relative.parts or "\\" in name:
        raise ValueError(f"Unsafe archive path: {name!r}")
    return root.joinpath(*relative.parts)


def extract(source, root):
    root.mkdir()
    links = []
    if zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as archive:
            for item in archive.infolist():
                mode = item.external_attr >> 16
                if stat.S_IFMT(mode) not in (0, stat.S_IFREG, stat.S_IFDIR):
                    raise ValueError(f"Unsupported ZIP member: {item.filename}")
                target = archive_path(root, item.filename)
                if item.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(item) as src, target.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
                target.chmod(0o600 | (mode & 0o100))
    else:
        with tarfile.open(source) as archive:
            for item in archive:
                target = archive_path(root, item.name)
                if item.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                elif item.issym():
                    links.append((target, item.linkname))
                elif item.isfile():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with archive.extractfile(item) as src, target.open("xb") as dst:
                        shutil.copyfileobj(src, dst)
                    target.chmod(0o600 | (item.mode & 0o100))
                else:
                    raise ValueError(f"Unsupported tar member: {item.name}")
    # Create relative symlinks only after all ordinary files exist. The target
    # must already be inside this archive and cannot traverse a link chain.
    for target, link in links:
        relative = PurePosixPath(link)
        intended = target.parent / link
        if (relative.is_absolute() or "\\" in link
                or not intended.resolve().is_relative_to(root.resolve())
                or not intended.exists() or intended.is_symlink()
                or target.parent.resolve() != target.parent.absolute()):
            raise ValueError(f"Unsafe tar symlink: {target.name}")
        target.symlink_to(link)


def vendor_launcher(archive, stage, program):
    unpacked = stage / "archive"
    extract(archive, unpacked)
    launchers = list(unpacked.rglob(program))
    launchers = [path for path in launchers if path.is_file() and not path.is_symlink()]
    if not launchers:
        nested = [path for path in unpacked.rglob("*") if path.is_file()
                  and path.name.lower().endswith((".tar", ".tar.gz", ".tgz"))]
        if len(nested) == 1:
            unpacked = stage / "nested"
            extract(nested[0], unpacked)
            launchers = [path for path in unpacked.rglob(program)
                         if path.is_file() and not path.is_symlink()]
    if len(launchers) != 1:
        raise ValueError(f"Expected one {program} vendor launcher")
    return launchers[0]


def install(args):
    program = {"netmhcpan": "netMHCpan", "netmhciipan": "netMHCIIpan"}[args.provider]
    system = platform.system()
    machine = platform.machine()
    if system not in ("Linux", "Darwin"):
        raise ValueError(f"Unsupported OS: {system}")
    shell = shutil.which("tcsh")
    if not shell:
        raise ValueError("tcsh is required")
    archive = args.archive.resolve(strict=True)
    models = args.models.resolve(strict=True) if args.models else None
    identity = dict(provider=args.provider, version=args.version, platform=f"{system}_{machine}",
                    archive_sha256=sha256(archive), models_sha256=sha256(models) if models else None,
                    installer_sha256=sha256(Path(__file__)))
    if models and identity["models_sha256"] != args.models_sha256:
        raise ValueError("The separate model archive needs its expected SHA256")
    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    destination = root / f"{program}-{args.version}-{key}"
    receipt = destination / "installation.json"
    if destination.exists():
        record = json.loads(receipt.read_text())
        if any(record.get(k) != v for k, v in identity.items()):
            raise ValueError("Installation receipt identity mismatch")
        if (Path(record["executable"]) != destination / program
                or Path(record["model_path"]) != destination / "vendor" / "data"):
            raise ValueError("Installation receipt path mismatch")
        for relative, expected in record["files"].items():
            file = archive_path(destination, relative)
            if not file.resolve().is_relative_to(destination) or sha256(file) != expected:
                raise ValueError(f"Existing installation file changed: {relative}")
        return record

    if args.existing_only:
        raise ValueError("DTU archive is configured but setup is missing; run prepare")
    with tempfile.TemporaryDirectory(prefix=".neo-dtu-", dir=root) as temporary:
        stage = Path(temporary)
        launcher = vendor_launcher(archive, stage, program)
        app = launcher.parent
        prepared = stage / "ready"
        prepared.mkdir()
        home = prepared / "vendor"
        shutil.move(app, home)
        if models:
            model_stage = stage / "model-archive"
            extract(models, model_stage)
            choices = [p for p in model_stage.rglob("data") if p.is_dir() and not p.is_symlink()]
            if len(choices) != 1 or (home / "data").exists():
                raise ValueError("Model archive must provide a single missing data directory")
            shutil.move(choices[0], home / "data")
        if not (home / "data").is_dir() or not any(p.is_file() for p in (home / "data").iterdir()):
            raise ValueError("Vendor model data directory is missing or empty")
        # DTU launchers select native binaries. The II launcher derives a
        # platform directory, while some pan distributions include Linux/ or bin/.
        for platform_dir in (home / f"{system}_{machine}", home / system, home):
            bindir = platform_dir / "bin"
            if bindir.is_dir() and any(bindir.iterdir()):
                for binary in bindir.iterdir():
                    if binary.is_file() and not binary.is_symlink():
                        binary.chmod(binary.stat().st_mode | stat.S_IXUSR)
                if platform_dir != home and not (platform_dir / "data").exists():
                    (platform_dir / "data").symlink_to("../data")
        version_file = home / "data" / "version"
        if version_file.is_file():
            model_version = re.search(r"\b([0-9]+\.[0-9]+[a-z])\b", version_file.read_text())
            if model_version and model_version[1] != args.version:
                raise ValueError(f"Model version {model_version[1]} differs from {args.version}")
        original = (home / program).read_text()
        if not re.match(r"^#![^\n]*\b(?:tcsh|csh)\b", original):
            raise ValueError("Expected a DTU csh/tcsh launcher")
        site = r"(?m)^[ \t]*setenv[ \t]+(NMHOME|NETMHCpanHOME|NETMHCPANHOME)[ \t]+[^\n]+$"
        configured, count = re.subn(site, r'setenv \1 "$NEO_DTU_HOME"', original)
        if count != 1:
            raise ValueError("Unrecognized DTU launcher home assignment")
        # Use per-invocation short paths, including for long commands with a
        # work directory containing spaces. Preserve each original argument.
        configured = re.sub(r"(?m)^([ \t]*setenv[ \t]+TMPDIR[ \t]+)[^\n]+$",
                            r'\1"$NEO_DTU_TMP"', configured)
        configured = configured.replace("$*", "$argv:q")
        (home / "neo-launch.csh").write_text(configured)
        wrapper = prepared / program
        wrapper.write_text(f"""#!/bin/sh
# Installer and vendor archive identity: {key}
set -eu
origin=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
sandbox=$(mktemp -d /tmp/neo-dtu.XXXXXXXX)
trap 'rm -rf -- "$sandbox"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
ln -s -- "$origin/vendor" "$sandbox/vendor"
export NEO_DTU_HOME="$sandbox/vendor" NEO_DTU_TMP="$sandbox" TMPDIR="$sandbox"
{shlex.quote(shell)} -f "$NEO_DTU_HOME/neo-launch.csh" "$@"
""")
        wrapper.chmod(0o700)
        result = subprocess.run([wrapper, "-h"], capture_output=True, text=True, timeout=45)
        probe = result.stdout + result.stderr
        # Usage paths often show the major version before the full build.
        version_pattern = rf"(?i)\b{program}\b[^\n]*?\b{re.escape(args.version)}\b"
        if not re.search(version_pattern, probe):
            peptide = stage / "smoke.pep"
            peptide.write_text("ACDEFGHIKLMNPQR\n" if program == "netMHCIIpan" else "ACDEFGHIK\n")
            query = ["-inptype", "1", "-f", str(peptide), "-a", "DRB1_0101"] if program == "netMHCIIpan" else [
                "-p", str(peptide), "-a", "HLA-A02:01"]
            smoke = subprocess.run([wrapper, *query, "-BA"], capture_output=True,
                                   text=True, timeout=90)
            probe += smoke.stdout + smoke.stderr
            if smoke.returncode or not re.search(version_pattern, smoke.stdout):
                raise ValueError(f"{program} {args.version} not detected on {system}_{machine}: {smoke.stderr.strip()}")
        record = dict(identity, executable=str(destination / program), model_path=str(destination / "vendor" / "data"),
                      launcher_sha256=sha256(wrapper), vendor_launcher_sha256=sha256(home / program),
                      files={str(p.relative_to(prepared)): sha256(p) for p in sorted(prepared.rglob("*"))
                             if p.is_file() and not p.is_symlink()},
                      probe_exit=result.returncode)
        (prepared / "installation.json").write_text(json.dumps(record, indent=2) + "\n")
        (prepared / "help.log").write_text(probe)
        try:
            prepared.rename(destination)
        except OSError:
            if not receipt.exists():
                raise
            return install(args)
        return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("provider", choices=("netmhcpan", "netmhciipan"))
    parser.add_argument("version")
    parser.add_argument("archive", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("--models", type=Path)
    parser.add_argument("--models-sha256")
    parser.add_argument("--existing-only", action="store_true")
    arguments = parser.parse_args()
    if not re.fullmatch(r"[0-9]+\.[0-9]+[a-z]", arguments.version):
        parser.error("A full DTU build version is required")
    try:
        print(json.dumps(install(arguments)))
    except (OSError, ValueError, subprocess.SubprocessError, tarfile.TarError, zipfile.BadZipFile) as error:
        parser.exit(1, f"{error}\n")
