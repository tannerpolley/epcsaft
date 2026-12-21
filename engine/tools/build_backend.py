"""Build the two native images and the standalone Engine source distribution."""

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tomllib
from contextlib import ExitStack, chdir, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve
from zipfile import ZipFile

ENGINE = Path(__file__).resolve().parents[1]
PACKAGE = Path("src/epcsaft")
EXAMPLE = Path("tests/cases/li-bicarbonate")
EXAMPLE_FILES = ("model.py", "parameters.json", "reactions.json", "README.md")
ASL = {"win32": "epcsaft_asl.dll", "darwin": "libepcsaft_asl.dylib"}.get(sys.platform, "libepcsaft_asl.so")
SYSROOTS = {
    "x86_64": (
        "sysroot_linux-64-2.28-he3f20f0_9.conda",
        "e2c4c08188bc543756ce2cf596b9547a241398b0ddce1cef77aa93847f22a97e",
    ),
    "aarch64": (
        "sysroot_linux-aarch64-2.28-h585391f_9.conda",
        "1bd2db6b2e451247bab103e4a0128cf6c7595dd72cb26d70f7fadd9edd1d1bc3",
    ),
}


def linux_link_args(stage: Path, target: str) -> list[str]:
    """Link both cdylibs against glibc 2.28 without changing host build tools."""
    arch = target.split("-")[0]
    name, checksum = SYSROOTS[arch]
    path = stage / name
    urlretrieve(f"https://conda.anaconda.org/conda-forge/noarch/{name}", path)
    if digest(path) != checksum:
        raise ValueError("Linux sysroot checksum mismatch")
    with ZipFile(path) as archive:
        (payload,) = (
            n
            for n in archive.namelist()
            if n.startswith("pkg-") and n.endswith(".tar.zst")
        )
        archive.extract(payload, stage)
    subprocess.run(["tar", "--zstd", "-xf", payload], cwd=stage, check=True)
    root = stage / f"{arch}-conda-linux-gnu/sysroot"
    return ["--", f"-Lnative={root}/usr/lib64", f"-Clink-arg=--sysroot={root}"]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources(root):
    """The build inputs, relative to engine, independent of Git and prior builds."""
    for name in (
        "VERSION.txt", "pyproject.toml", "PYPI_README.md", "LICENSE", "NOTICE", "asl.def",
        "rust-toolchain.toml", "rust/Cargo.toml", "rust/Cargo.lock", "tools/build_backend.py",
        "tools/stage_bundled_packets.py", "data/bundled-packets.json", "data/superancillary/LICENSE-NIST.md",
    ):
        yield Path(name)
    for name in EXAMPLE_FILES:
        yield EXAMPLE / name
    for path in (root / PACKAGE).rglob("*"):
        rel = path.relative_to(root / PACKAGE)
        if rel.parts[0] not in ("data", "examples") and path.suffix in (".py", ".pyi", ".typed"):
            yield PACKAGE / rel
    workspace = tomllib.loads((root / "rust/Cargo.toml").read_text(encoding="utf-8"))["workspace"]
    for member in workspace["members"]:
        if Path(member).name == "epcsaft-oracle":
            continue
        crate = root / "rust" / member
        for path in crate.rglob("*"):
            if set(path.relative_to(crate).parts) & {"candidate", "target", "__pycache__", "tests"}:
                continue
            if path.name == "Cargo.toml" or path.suffix in {".rs", ".map", ".def", ".h"}:
                yield path.relative_to(root)


def packets(*args):
    subprocess.run([sys.executable, "-B", ENGINE / "tools/stage_bundled_packets.py", *args],
                   check=True, stdout=subprocess.DEVNULL)


def stage(root):
    for rel in sources(ENGINE):
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        # Both link wrappers embed CARGO_MANIFEST_DIR. A shared target dir
        # must never reuse a wrapper pointing at a previous temporary tree.
        copy = shutil.copyfile if rel.name == "build.rs" else shutil.copy2
        copy(ENGINE / rel, root / rel)
    validator = ENGINE / "tools/validate_packets.py"
    shutil.copyfile(validator if validator.is_file() else ENGINE.parent / "data/tools/validate_packets.py",
                    root / "tools/validate_packets.py")
    # Migration checkouts can still have the private oracle workspace member.
    manifest = root / "rust/Cargo.toml"
    if "crates/epcsaft-oracle" in manifest.read_text(encoding="utf-8"):
        for path, pattern in (
            (manifest, r'(?m)^ *"crates/epcsaft-oracle",\n'),
            (root / "rust/Cargo.lock", r'(?s)\[\[package\]\]\nname = "epcsaft-oracle"\n.*?\n\n'),
        ):
            path.write_text(re.sub(pattern, "", path.read_text(encoding="utf-8")), encoding="utf-8", newline="\n")


@contextmanager
def toolchain():
    pin = tomllib.loads((ENGINE / "rust-toolchain.toml").read_text(encoding="utf-8"))["toolchain"]["channel"]
    if tomllib.loads((ENGINE / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"] != (
        ENGINE / "VERSION.txt"
    ).read_text(encoding="utf-8").strip():
        raise ValueError("project version differs from VERSION.txt")
    before = {name: os.environ.get(name) for name in ("RUSTUP_TOOLCHAIN", "CARGO_TARGET_DIR")}
    try:
        os.environ["RUSTUP_TOOLCHAIN"] = pin
        os.environ["CARGO_TARGET_DIR"] = str(Path(os.environ.get("CARGO_TARGET_DIR", ENGINE / "rust/target")).resolve())
        for tool in ("rustc", "cargo"):
            command = os.environ.get(tool.upper(), tool)
            output = subprocess.check_output([command, "-vV"], cwd=ENGINE, text=True)
            if f"release: {pin}" not in output.splitlines():
                raise ValueError(f"{command} must use Rust {pin}")
            if tool == "rustc":
                compiler = output
        yield compiler
    finally:
        for name, value in before.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value


def prepare_metadata_for_build_wheel(metadata_directory, config_settings=None):
    import maturin

    with toolchain():
        return maturin.prepare_metadata_for_build_wheel(metadata_directory, config_settings)


prepare_metadata_for_build_editable = prepare_metadata_for_build_wheel


def build_sdist(sdist_directory, config_settings=None):
    version = (ENGINE / "VERSION.txt").read_text(encoding="utf-8").strip()
    name = f"epcsaft-{version}"
    output = Path(sdist_directory).resolve() / f"{name}.tar.gz"
    with TemporaryDirectory() as tmp:
        root = Path(tmp) / name
        stage(root)
        packets("stage", root / "data/bundled")
        info = prepare_metadata_for_build_wheel(tmp, config_settings)
        shutil.copyfile(Path(tmp) / info / "METADATA", root / "PKG-INFO")
        epoch = int(os.environ.get("SOURCE_DATE_EPOCH", "0"))
        with output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=epoch) as gz, \
                tarfile.open(fileobj=gz, mode="w|") as archive:
            for path in sorted(root.rglob("*")):
                if path.is_file():
                    entry = tarfile.TarInfo(path.relative_to(tmp).as_posix())
                    entry.size = path.stat().st_size
                    entry.mtime = epoch
                    with path.open("rb") as stream:
                        archive.addfile(entry, stream)
        unpacked = Path(tmp) / "unpacked"
        with tarfile.open(output) as archive:
            archive.extractall(unpacked, filter="data")
        packets("verify", unpacked / name / "data/bundled", "--archive-root", unpacked)
    return output.name


def compile_asl(target, link):
    command = ["cargo", "rustc", "--manifest-path", "rust/Cargo.toml", "-p", "epcsaft-asl",
               "--locked", "--release", "--message-format=json-render-diagnostics"]
    if target:
        command.extend(["--target", target])
    output = subprocess.check_output([*command, *link], text=True)
    images = [Path(filename) for row in map(json.loads, output.splitlines())
              if row["reason"] == "compiler-artifact" and row["target"]["name"] == "epcsaft_asl"
              for filename in row["filenames"] if Path(filename).name == ASL]
    image, = images
    return image


def verify_wheel(wheel, package, asl_sha256):
    with ZipFile(wheel) as archive:
        names = [n for n in archive.namelist() if n.startswith("epcsaft/") and not n.endswith("/")]
        core, = [n for n in names if re.fullmatch(r"epcsaft/_core\.[^/]+\.(so|pyd)", n)]
        expected = {p.relative_to(package.parent).as_posix(): p for p in package.rglob("*") if p.is_file()}
        if sorted(names) != sorted([core, *expected]):
            raise ValueError(f"unexpected wheel inventory: {set(names) ^ {core, *expected}}")
        if digest(package / ASL) != asl_sha256:
            raise ValueError("ASL image differs from the Cargo artifact")
        for name, path in expected.items():
            if archive.read(name) != path.read_bytes():
                raise ValueError(f"wheel content differs from build: {name}")


def fingerprint(root, compiler, target):
    """Image and input hashes are keyed by basename and Engine-relative path respectively."""
    git = ["git", "-C", str(root)]
    record = dict(
        schema=1, rustc=compiler, target=target, profile="release", features=["extension-module"],
        inputs={p.as_posix(): digest(root / p) for p in sorted(sources(root))},
        cargo_lock_sha256=digest(root / "rust/Cargo.lock"),
        environment={k: v for k, v in os.environ.items() if k in {
            "RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CC", "CXX", "LDFLAGS", "MACOSX_DEPLOYMENT_TARGET",
            "EPCSAFT_LINUX_DISTRIBUTION",
        } or k.startswith("CARGO_PROFILE_RELEASE_") or (
            k.startswith("CARGO_TARGET_") and k.endswith(("_LINKER", "_RUSTFLAGS"))
        )},
    )
    if (root.parent / "uv.lock").exists():
        record["uv_lock_sha256"] = digest(root.parent / "uv.lock")
    if (root.parent / ".git").exists():
        record["commit"] = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
        record["diff_sha256"] = hashlib.sha256(subprocess.check_output([*git, "diff", "--binary", "HEAD"])).hexdigest()
    return record


def install_editable(wheel, package, receipt):
    """Maturin wrote into a clean tree. Publish its files and retarget its .pth to the checkout."""
    core, = [p for p in package.glob("_core.*") if p.suffix in (".so", ".pyd")]
    if receipt["inputs"] != {p.as_posix(): digest(ENGINE / p) for p in sources(ENGINE)}:
        raise ValueError("Engine inputs changed during the editable build")
    receipt["images"] = {p.name: digest(p) for p in [core, package / ASL]}
    destination = ENGINE / PACKAGE
    with TemporaryDirectory(dir=destination.parent) as tmp:
        staged = Path(tmp)
        with ZipFile(wheel) as archive, ZipFile(staged / wheel.name, "w") as result:
            pth, = [n for n in archive.namelist() if n.endswith(".pth")]
            record, = [n for n in archive.namelist() if n.endswith(".dist-info/RECORD")]
            data = (str(destination.parent) + "\n").encode()
            rows = list(csv.reader(io.StringIO(archive.read(record).decode())))
            for row in rows:
                if row[0] == pth:
                    value = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
                    row[1:] = ["sha256=" + value, str(len(data))]
            buffer = io.StringIO()
            csv.writer(buffer, lineterminator="\n").writerows(rows)
            replacements = {pth: data, record: buffer.getvalue().encode()}
            for entry in archive.infolist():
                result.writestr(entry, replacements.get(entry.filename, archive.read(entry)))
        shutil.copyfile(staged / wheel.name, wheel)
        for name in ("data", "examples/li_bicarbonate", ASL, core.name):
            path = destination / name
            path.parent.mkdir(exist_ok=True)
            source = package / name
            new = staged / path.name
            if source.is_dir():
                shutil.copytree(source, new)
                if path.exists():
                    if name == "data":
                        if not (path / "bundled-packets.json").is_file():
                            raise ValueError(f"refusing to replace unrecognized {path}")
                    elif any(p.name not in (*EXAMPLE_FILES, "__pycache__") for p in path.iterdir()):
                        raise ValueError(f"unexpected files under {path}")
                    path.replace(staged / ("old-" + path.name))
            else:
                shutil.copy2(source, new)
            new.replace(path)
        stamp = staged / "_editable_build.json"
        stamp.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        stamp.replace(destination / stamp.name)


@contextmanager
def target_lock():
    # Cargo protects a single invocation. Keep both invocations and their
    # wrappers together when several frontends share a target directory.
    target = Path(os.environ["CARGO_TARGET_DIR"])
    target.mkdir(parents=True, exist_ok=True)
    with (target / ".epcsaft-build.lock").open("wb") as stream:
        if os.name == "nt":
            import msvcrt

            msvcrt.locking(stream.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def build(wheel_directory, settings, metadata_directory, *, editable):
    import maturin

    output = Path(wheel_directory).resolve()
    metadata = str(Path(metadata_directory).resolve()) if metadata_directory else None
    args = maturin.get_maturin_pep517_args(settings)
    with TemporaryDirectory() as tmp, toolchain() as compiler, ExitStack() as stack:
        root = Path(tmp) / "engine"
        host = next(line.split()[1] for line in compiler.splitlines() if line.startswith("host:"))
        parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        parser.add_argument("--target", default=os.environ.get("CARGO_BUILD_TARGET"))
        parser.add_argument("--target-dir", type=Path)
        parser.add_argument("--compatibility", "--manylinux")
        parser.add_argument("--profile", choices=["release"])
        options, other = parser.parse_known_args(args)
        if "--" in other or "--debug" in other:
            raise ValueError("both images require the same release profile and final linker arguments")
        target = options.target
        if target:
            other.extend(["--target", target])
        if options.target_dir:
            os.environ["CARGO_TARGET_DIR"] = str(options.target_dir.resolve())
        stack.enter_context(target_lock())
        receipt = fingerprint(ENGINE, compiler, target or host) if editable else None
        stage(root)
        package = root / PACKAGE
        packets("stage", package / "data")
        packets("verify", package / "data", "--archive-root", package)
        example = package / "examples/li_bicarbonate"
        example.mkdir(parents=True)
        for name in EXAMPLE_FILES:
            shutil.copyfile(root / EXAMPLE / name, example / name)
        compatibility = options.compatibility
        link = []
        if os.environ.get("EPCSAFT_LINUX_DISTRIBUTION") == "1" or compatibility == "manylinux_2_28":
            if compatibility not in (None, "manylinux_2_28"):
                raise ValueError("Linux distribution wheels require manylinux_2_28")
            compatibility = "manylinux_2_28"
            link = linux_link_args(Path(tmp), target or host)
        if compatibility:
            other.extend(["--compatibility", compatibility])
        with chdir(root):
            binary = compile_asl(target, link)
            # Cargo may replace the shared target path during another build.
            asl_sha256 = digest(binary)
            shutil.copy2(binary, package / ASL)
            hook = maturin.build_editable if editable else maturin.build_wheel
            name = hook(str(output), {"maturin.build-args": [*other, *link]}, metadata)
            if editable:
                install_editable(output / name, package, receipt)
            else:
                verify_wheel(output / name, package, asl_sha256)
    return name


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    return build(wheel_directory, config_settings, metadata_directory, editable=False)


def build_editable(wheel_directory, config_settings=None, metadata_directory=None):
    return build(wheel_directory, config_settings, metadata_directory, editable=True)
