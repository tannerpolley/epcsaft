"""Check the tested Conda archives against the rendered build and retain their identities."""

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "engine/tools"))
from stage_bundled_packets import notice_paths, selection

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from wheel_native import engine_members, native_image

ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_package(info, filename, platform, recipe):
    index = json.loads((info / "index.json").read_text())
    version = recipe["context"]["version"]
    build = index["build"]
    if (index["name"], index["version"], index["subdir"], filename) != (
        "epcsaft",
        version,
        platform,
        f"epcsaft-{version}-{build}.conda",
    ):
        raise ValueError(f"wrong package identity: {filename}, {index}")
    (abi,) = (dep for dep in index["depends"] if dep.startswith("python_abi "))
    python = abi.split()[1].removesuffix(".*")
    digits = python.replace(".", "")
    if abi != f"python_abi {python}.* *_cp{digits}" or not build.startswith(
        f"py{digits}h"
    ):
        raise ValueError(f"inconsistent Python ABI: {abi}, {build}")

    rendered = yaml.safe_load(
        (info / "recipe/rendered_recipe.yaml").read_text(encoding="utf-8")
    )
    env = rendered["recipe"]["build"]["script"]["env"]
    expected = recipe["build"]["script"]["env"]
    revision = expected["EPCSAFT_SOURCE_REVISION"].replace("${{ version }}", version)
    archive = recipe["context"]["source_sha256"]
    if (env["EPCSAFT_SOURCE_REVISION"], env["EPCSAFT_SOURCE_SHA256"]) != (
        revision,
        archive,
    ):
        raise ValueError(f"source mismatch: {filename}")

    target = {
        "win-64": "win_amd64",
        "linux-64": "manylinux_2_28_x86_64",
        "osx-64": "macosx_x86_64",
        "osx-arm64": "macosx_arm64",
    }[platform]
    site = (
        "Lib/site-packages"
        if platform == "win-64"
        else f"lib/python{python}/site-packages"
    )
    images = {}
    for path in info.parent.rglob("*"):
        if not path.is_file() or info in path.parents:
            continue
        with path.open("rb") as stream:
            if native_image(path.name, stream.read(4)):
                relative = path.relative_to(info.parent).as_posix()
                if not relative.startswith(site + "/"):
                    raise ValueError(
                        f"native payload outside site-packages: {relative}"
                    )
                images[relative.removeprefix(site + "/")] = digest(path)
    engine_members(list(images), target, f"cp{digits}", rust=True)

    if index["license"] != recipe["about"]["license"]:
        raise ValueError(f"wrong license: {index['license']}")
    licenses = info / "licenses"
    required = set(recipe["about"]["license_file"])
    required.remove("licenses/bundled-packets/**")
    for name in required:
        if (licenses / name).read_text(encoding="utf-8") != (ROOT / name).read_text(
            encoding="utf-8"
        ):
            raise ValueError(f"altered {name}")
    for notice in notice_paths(selection()):
        name = f"licenses/bundled-packets/{notice.as_posix()}"
        required.add(name)
        if (licenses / name).read_text(encoding="utf-8") != (
            ROOT / "data/packets" / notice
        ).read_text(encoding="utf-8"):
            raise ValueError(f"altered packet notice: {name}")
    hashes = {}
    for name in sorted(required):
        path = licenses / name
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"missing or empty license: {name}")
        hashes[name] = digest(path)
    return dict(
        filename=filename,
        version=version,
        platform=platform,
        python=python,
        revision=revision,
        archive_sha256=archive,
        license=index["license"],
        licenses=hashes,
        images=images,
    )


def record(directory, recipe, expected):
    # Keep the bytes identifiable even if a package fails inspection.
    packages = {path: digest(path) for path in sorted(directory.glob("*.conda"))}
    (directory / "SHA256SUMS").write_text(
        "".join(f"{sha}  {path.name}\n" for path, sha in packages.items()),
        encoding="ascii",
        newline="\n",
    )
    records = []
    for package, sha in packages.items():
        with tempfile.TemporaryDirectory() as target:
            subprocess.run(
                ["./rattler-build", "package", "extract", package, "--dest", target],
                check=True,
            )
            row = check_package(
                Path(target) / "info", package.name, directory.name, recipe
            )
        records.append(dict(**row, sha256=sha))
    actual = [row["python"] for row in records]
    if sorted(actual) != sorted(expected):
        raise ValueError(f"expected Python {expected}, found {actual}")
    (directory / "packages.json").write_text(
        json.dumps(records, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("recipe", type=Path)
    parser.add_argument("--python", nargs="+", required=True)
    args = parser.parse_args()
    record(
        args.directory,
        yaml.safe_load(args.recipe.read_text(encoding="utf-8")),
        args.python,
    )
