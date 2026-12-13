"""Assemble the corresponding source for a qualified ePC-SAFT release."""

import argparse
import configparser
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
from email.parser import Parser
from pathlib import Path
from urllib.parse import unquote, urlencode, urlsplit
from urllib.request import urlopen

from check_wheel_sources import inventory, source_hashes, ubuntu_sources, verify

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "packaging/conda-forge"))
from render_recipe import render

ROOT = Path(__file__).resolve().parents[1]

HOST_PINNED_SOURCES = {
    ("eigen", "3.4.0"): (
        "eigen-3.4.0.tar.gz",
        "https://github.com/eigen-mirror/eigen/archive/refs/tags/3.4.0.tar.gz",
        "8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72",
    ),
    ("nanobind", "2.12.0"): (
        "nanobind-2.12.0.tar.gz",
        "https://files.pythonhosted.org/packages/source/n/nanobind/nanobind-2.12.0.tar.gz",
        "0ae77c1a88f27153fa57045ee00f7b0a7b06b1cd3df942e95a34b38c5d0a5bee",
    ),
    ("libboost-headers", "1.89.0"): (
        "libboost-headers-1.89.0-h57928b3_3.conda",
        "https://conda.anaconda.org/conda-forge/win-64/libboost-headers-1.89.0-h57928b3_3.conda",
        "4d93e7b933f8dd23f9085e2cbfa96fcdcd45176f9d95b914139ecf95a866f53a",
    ),
}


def recipe_sources(recipe: str) -> list[dict[str, str]]:
    """Read the recipe's source list of flat scalar mappings, rejecting unsupported syntax."""
    lines = iter(recipe.splitlines())
    if not any(line.rstrip() == "source:" for line in lines):
        raise ValueError("missing recipe source list")
    entries: list[dict[str, str]] = []
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if re.fullmatch(r"[\w-]+:.*", line):
            break
        field = re.fullmatch(r"(  - |    )([\w-]+): +(.+)", line)
        if field is None:
            raise ValueError(f"unsupported recipe source field: {line}")
        indent, key, value = field.groups()
        if indent == "  - ":
            entries.append({})
        if not entries or key in entries[-1]:
            raise ValueError(f"misplaced or duplicate recipe source field: {key}")
        entries[-1][key] = re.split(r"\s+#", value, maxsplit=1)[0].strip().strip("\"'")
    if not entries or any("url" not in entry or "sha256" not in entry for entry in entries):
        raise ValueError("each recipe source requires a URL and SHA-256")
    return entries


def pins(root: Path) -> dict[str, tuple[str, str]]:
    recipe = (root / "packaging/conda-forge/recipe.yaml").read_text()
    entries = recipe_sources(recipe)
    if entries[0]["sha256"] != "${{ source_sha256 }}":
        raise ValueError("expected candidate archive as the first source")
    sources = {}
    for entry in entries[1:]:
        url, digest = entry["url"], entry["sha256"]
        if url in sources or not re.fullmatch("[0-9a-f]{64}", str(digest)):
            raise ValueError(f"duplicate or invalid recipe source: {url}")
        sources[url] = digest
    result = {}
    for name in ("ipopt", "ceres", "mumps"):
        script = (root / f"tools/build-{name}.sh").read_text()
        values = dict(re.findall(r'^(version|digest|url)="?([^"\n]+)"?$', script, re.MULTILINE))
        version, digest = values["version"], values["digest"]
        if name == "ipopt":
            url = f"https://github.com/coin-or/Ipopt/archive/refs/tags/releases/{version}.tar.gz"
            if sources.pop(url, None) != digest:
                raise ValueError("Ipopt recipe disagrees with build script")
            filename = f"Ipopt-releases-{version}.tar.gz"
        else:
            url = values["url"].replace("$version", version)
            filename = f"ceres-solver-{version}.tar.gz" if name == "ceres" else f"MUMPS_{version}.tar.gz"
        result[filename] = url, digest
    for name in ("cppad", "highs"):
        config = configparser.ConfigParser()
        config.read(root / f"engine/build/subprojects/{name}.wrap")
        wrap = config["wrap-file"]
        url, digest = wrap["source_url"], wrap["source_hash"]
        if sources.pop(url, None) != digest:
            raise ValueError(f"{name} wrap disagrees with recipe")
        result[wrap["directory"] + ".tar.gz"] = url, digest
    for name in ("eigen", "nanobind", "libboost-headers"):
        (version,) = set(re.findall(rf"\b{name} ==(\S+)", recipe))
        if (name, version) not in HOST_PINNED_SOURCES:
            raise ValueError(f"no corresponding source pinned for {name} {version}")
        filename, url, digest = HOST_PINNED_SOURCES[name, version]
        result[filename] = url, digest
        if name == "eigen":
            license_url = f"https://raw.githubusercontent.com/eigen-mirror/eigen/{version}/COPYING.MPL2"
            result["Eigen-COPYING.MPL2"] = license_url, sources.pop(license_url)
        if name == "nanobind":
            project = tomllib.loads((root / "engine/pyproject.toml").read_text())
            if f"nanobind=={version}" not in project["build-system"]["requires"]:
                raise ValueError("nanobind build requirement disagrees with recipe")
    if sources:
        raise ValueError(f"unhandled recipe sources: {sources}")
    return result


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(url: str, path: Path) -> None:
    subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(path), url], check=True)


def ubuntu(source: str, version: str, directory: Path, supplied: Path | None) -> None:
    if not re.fullmatch(r"[0-9A-Za-z.+:~-]+", version):
        raise ValueError(f"invalid Ubuntu version {version!r}")
    with tempfile.TemporaryDirectory() as tmp:
        location = supplied or Path(tmp)
        if supplied is None:
            proc = subprocess.run(
                ["apt-get", "source", "--download-only", "--only-source", f"{source}={version}"], cwd=location, check=False
            )
            if proc.returncode:
                query = urlencode(
                    {
                        "ws.op": "getPublishedSources",
                        "source_name": source,
                        "version": version,
                        "exact_match": "true",
                        "distro_series": "https://api.launchpad.net/1.0/ubuntu/noble",
                    }
                )
                with urlopen("https://api.launchpad.net/1.0/ubuntu/+archive/primary?" + query) as response:
                    entries = json.load(response)["entries"]
                publication = next(e for e in entries if e["source_package_version"] == version)
                with urlopen(publication["self_link"] + "?ws.op=sourceFileUrls") as response:
                    urls = json.load(response)
                for url in urls:
                    filename = Path(unquote(urlsplit(url).path)).name
                    download(url, location / filename)
        dsc = location / f"{source}_{version.split(':')[-1]}.dsc"
        control = re.search(r"^Format: .*", dsc.read_text(), re.MULTILINE | re.DOTALL)
        if control is None:
            raise ValueError(f"missing control fields in {dsc.name}")
        fields = Parser().parsestr(control[0])
        if (fields["Source"], fields["Version"]) != (source, version):
            raise ValueError(f"incorrect descriptor {dsc.name}")
        shutil.copyfile(dsc, directory / dsc.name)
        for row in fields["Checksums-Sha256"].strip().splitlines():
            digest, size, name = row.split()
            if Path(name).name != name:
                raise ValueError(f"invalid descriptor filename {name}")
            file = location / name
            if file.stat().st_size != int(size) or sha(file) != digest:
                raise ValueError(f"incorrect descriptor member {name}")
            shutil.copyfile(file, directory / name)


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
    ubuntu_sources_dir: Path | None,
    download_cache: Path | None,
) -> None:
    sources = pins(ROOT)
    version = (ROOT / "engine/VERSION.txt").read_text().strip()
    prefix = f"epcsaft-{version}"
    if archive.name != prefix + ".tar.gz" or not re.fullmatch("[a-f0-9]{40}", revision):
        raise ValueError("unexpected candidate filename or revision")
    records = inventory(wheels)
    required = sorted(ubuntu_sources(records))
    with tarfile.open(archive) as tar:
        if (
            tar.pax_headers.get("comment", revision if required else None) != revision
            or any(m.name.split("/")[0] != prefix for m in tar)
            or member_bytes(tar, prefix + "/engine/VERSION.txt").decode().strip() != version
        ):
            raise ValueError("candidate archive differs from checkout version or revision")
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
        for name, digest in corresponding.items():
            if name in sources:
                if sources[name][1] != digest:
                    raise ValueError(f"source pin differs for {name}")
                continue
            cached = cache / name
            if not cached.is_file() or sha(cached) != digest:
                raise ValueError(f"missing or incorrect corresponding source in --download-cache: {name}")
            shutil.copyfile(cached, tree / name)
        if not required:
            (tree / "wheels.json").write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
        (tree / "ubuntu-sources").mkdir()
        for source, v in required:
            ubuntu(source, v, tree / "ubuntu-sources", ubuntu_sources_dir)
        for name in ("LICENSE", "NOTICE", "engine/data/superancillary/LICENSE-NIST.md"):
            if not (ROOT / name).stat().st_size:
                raise ValueError(f"empty notice: {name}")
            shutil.copyfile(ROOT / name, tree / Path(name).name)
        for pattern, notices in [
            (
                "HiGHS-*.tar.gz",
                {
                    "extern/pdqsort/license.txt": "pdqsort-license.txt",
                    "highs/io/filereaderlp/LICENSE": "LP-reader-LICENSE",
                },
            ),
            (
                "nanobind-*.tar.gz",
                {"LICENSE": "nanobind-LICENSE", "ext/robin_map/include/tsl/robin_map.h": "robin-map-LICENSE"},
            ),
        ]:
            (dependency,) = tree.glob(pattern)
            with tarfile.open(dependency) as tar:
                for suffix, dest in notices.items():
                    (entry,) = (m for m in tar.getmembers() if m.name.partition("/")[2] == suffix)
                    data = member_bytes(tar, entry.name)
                    if suffix.endswith(".h"):
                        comment = re.match(rb"/\*.*?\*/", data, re.DOTALL)
                        if comment is None:
                            raise ValueError("missing robin-map license header")
                        data = comment[0] + b"\n"
                    (tree / dest).write_bytes(data)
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
            + "\n".join(sorted(sources.keys() | corresponding.keys()) + [f"{s} {v}" for s, v in required])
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
        if not required:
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
    parser.add_argument("--ubuntu-sources-dir", type=Path)
    parser.add_argument("--download-cache", type=Path)
    args = parser.parse_args()
    if args.source_date_epoch is None:
        args.source_date_epoch = int(
            subprocess.check_output(["git", "log", "-1", "--format=%ct", args.revision], cwd=ROOT)
        )
    build(**vars(args))
