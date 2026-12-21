"""Assemble the corresponding source for a qualified ePC-SAFT release."""

import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
from pathlib import Path

from check_wheel_sources import inventory, source_hashes, verify
from wheel_compliance import cargo_sources, checkout_inputs, rust_inputs

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "packaging/conda-forge"))
from render_recipe import render

ROOT = Path(__file__).resolve().parents[1]


def pins(root: Path) -> dict[str, tuple[str, str]]:
    lock = (root / "engine/rust/Cargo.lock").read_bytes()
    checksums = cargo_sources(lock)
    sources = {}
    for package in tomllib.loads(lock.decode())["package"]:
        if "source" in package:
            name = package["name"]
            file = f"{name}-{package['version']}.crate"
            sources[file] = (f"https://static.crates.io/crates/{name}/{file}", checksums[file])
    return sources


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(url: str, path: Path) -> None:
    subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(path), url], check=True)


def member_bytes(archive: tarfile.TarFile, name: str) -> bytes:
    stream = archive.extractfile(name)
    if stream is None or not (data := stream.read()):
        raise ValueError(f"missing or empty {name}")
    return data


def pack(tree: Path, output: Path, epoch: int) -> None:
    paths = sorted(tree.rglob("*"))
    manifest = tree / "SHA256SUMS"
    manifest.write_text(
        "".join(f"{sha(p)}  {p.relative_to(tree).as_posix()}\n" for p in paths if p.is_file())
    )
    with (
        output.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz,
        tarfile.open(fileobj=gz, mode="w|") as tar,
    ):
        for p in [tree, *sorted([*paths, manifest])]:
            info = tar.gettarinfo(str(p), p.relative_to(tree.parent).as_posix())
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            info.mtime = epoch
            info.mode = 0o755 if p.is_dir() or info.mode & 0o111 else 0o644
            if p.is_dir():
                tar.addfile(info)
            else:
                with p.open("rb") as stream:
                    tar.addfile(info, stream)


def check_archive_sums(archive: Path, source_set: Path) -> str:
    digest = sha(source_set)
    expected = f"{sha(archive)}  {archive.name}\n{digest}  {source_set.name}\n"
    if (archive.parent / "SHA256SUMS").read_bytes() != expected.encode("ascii"):
        raise ValueError("outer SHA256SUMS differs from the release archives")
    return digest


def build(
    archive: Path,
    revision: str,
    wheels: list[Path],
    output_dir: Path,
    source_date_epoch: int,
    download_cache: Path | None,
) -> None:
    sources = pins(ROOT)
    version = (ROOT / "engine/VERSION.txt").read_text().strip()
    prefix = f"epcsaft-{version}"
    if archive.name != prefix + ".tar.gz" or not re.fullmatch("[a-f0-9]{40}", revision):
        raise ValueError("unexpected candidate filename or revision")
    records = inventory(wheels)
    with tarfile.open(archive) as tar:
        if (
            tar.pax_headers.get("comment") != revision
            or any(m.name.split("/")[0] != prefix for m in tar)
            or member_bytes(tar, prefix + "/engine/VERSION.txt").decode().strip() != version
        ):
            raise ValueError("candidate archive differs from checkout version or revision")
        lock = member_bytes(tar, prefix + "/engine/rust/Cargo.lock")
        pin = member_bytes(tar, prefix + "/engine/rust-toolchain.toml")
        if rust_inputs(lock, pin) != checkout_inputs():
            raise ValueError("release archive differs from checked Cargo inputs")
    if any(row["version"] != version or row.get("commit", revision) != revision for row in records.values()):
        raise ValueError("wheel version or revision differs from candidate")
    corresponding = source_hashes(records)
    if corresponding and corresponding.pop(archive.name) != sha(archive):
        raise ValueError("wheel source SHA-256 differs from candidate archive")
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output_dir) as temp:
        tree = Path(temp) / "source-set"
        tree.mkdir()
        shutil.copyfile(archive, tree / archive.name)
        cache = download_cache or Path(temp) / "downloads"
        cache.mkdir(parents=True, exist_ok=True)
        for name, (url, digest) in sources.items():
            cached = cache / name
            if not cached.exists():
                download(url, cached)
            if sha(cached) != digest:
                raise ValueError(f"incorrect SHA-256 for {name}")
            shutil.copyfile(cached, tree / name)
        if corresponding != cargo_sources(lock):
            raise ValueError("wheel crate sources differ from release Cargo.lock")
        (tree / "wheels.json").write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
        (tree / "Cargo.lock").write_bytes(lock)
        (tree / "rust-toolchain.toml").write_bytes(pin)
        for name in ("LICENSE", "NOTICE", "engine/data/superancillary/LICENSE-NIST.md"):
            if not (ROOT / name).stat().st_size:
                raise ValueError(f"empty notice: {name}")
            shutil.copyfile(ROOT / name, tree / Path(name).name)
        shutil.copytree(
            ROOT / "packaging/conda-forge",
            tree / "recipe",
            ignore=shutil.ignore_patterns(
                "__pycache__", "*.pyc", "qualification-recipe.yaml", "build-recipe.yaml"
            ),
        )
        recipe = tree / "recipe/recipe.yaml"
        digest = sha(archive)
        recipe.write_text(render(recipe.read_text(), release_sha256=digest))
        (tree / "candidate-revision.txt").write_text(revision + "\n")
        (tree / "README.md").write_text(
            f"# ePC-SAFT {version}\n\nRevision {revision}\n\n"
            + "\n".join(sorted(sources))
            + "\n\nBuild on the matching platform using rattler-build 0.79.0.\n\n"
            + "\n".join(
                f"- {platform}: `rattler-build build --recipe recipe/recipe.yaml --target-platform {platform} "
                f"--variant-config recipe/variants.yaml --variant-config recipe/variants-{platform}.yaml "
                "-c conda-forge`"
                for platform in ("linux-64", "win-64", "osx-arm64", "osx-64")
            )
            + "\n"
        )
        bundle = Path(temp) / f"{prefix}-source-set.tar.gz"
        pack(tree, bundle, source_date_epoch)
        verify(bundle, wheels)
        shutil.copyfile(tree / "wheels.json", output_dir / "wheels.json")
        if archive.resolve() != (output_dir / archive.name).resolve():
            shutil.copyfile(archive, output_dir / archive.name)
        shutil.copyfile(recipe, output_dir / "rendered-recipe.yaml")
        bundle_digest = sha(bundle)
        bundle.replace(output_dir / bundle.name)
        manifest = output_dir / "SHA256SUMS"
        manifest.write_text(f"{digest}  {archive.name}\n{bundle_digest}  {bundle.name}\n", newline="\n")
        check_archive_sums(output_dir / archive.name, output_dir / bundle.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--wheels", type=Path, required=True, nargs="+")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--source-date-epoch", type=int, default=os.environ.get("SOURCE_DATE_EPOCH"))
    parser.add_argument("--download-cache", type=Path)
    args = parser.parse_args()
    if args.source_date_epoch is None:
        args.source_date_epoch = int(
            subprocess.check_output(["git", "log", "-1", "--format=%ct", args.revision], cwd=ROOT)
        )
    build(**vars(args))
