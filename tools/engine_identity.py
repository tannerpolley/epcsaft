"""Identify the loaded Engine images in an installed or prepared environment."""

import base64
import hashlib
import json
import os
import re
import stat
import subprocess
import sys
from email.parser import Parser
from functools import lru_cache
from importlib import import_module, metadata
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import url2pathname
from zipfile import ZipFile

NATIVE, ASL = (('{}.dll' if os.name == 'nt' else 'lib{}.dylib' if sys.platform == 'darwin' else 'lib{}.so').format(name)
               for name in ('epcsaft_native', 'epcsaft_asl'))
ONE_THREAD = {'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepared_python(value, environment=None):
    """Resolve a Python path, venv, or prepared root without creating an environment."""
    env = dict(os.environ if environment is None else environment)
    if os.name == "nt":
        env["PYTHONUTF8"] = "1"
    path = Path(value).expanduser().absolute()
    if path.is_dir():
        root = path
        marker = root / "python"
        if marker.is_file() and not marker.is_symlink():
            target = Path(marker.read_text().strip())
            path = target if target.is_absolute() else root / target
        else:
            path = next((p for p in (root / "python.exe", root / "Scripts/python.exe", root / "venv/Scripts/python.exe", root / "venv/bin/python", root / "bin/python") if p.is_file()), path)
    path = Path(os.path.abspath(path))
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f"prepared input must name a Python interpreter or root: {value}")
    return path, env


def prepared(value):
    """Resolve one prepared interpreter and validate the same evidence used by offline replay."""
    python, env = prepared_python(value, {**os.environ, **ONE_THREAD, "PYTHONNOUSERSITE": "1", "PYTHONPATH": ""})
    identity = json.loads(subprocess.check_output([str(python), __file__], env=env))
    verify_identity(identity)
    return python, env, identity


def _source_root(direct):
    selected = os.environ.get("EPCSAFT_SOURCE_ROOT")
    if selected:
        return Path(selected).expanduser().resolve(strict=True)
    url = urlparse(direct.get("url", ""))
    if direct.get("dir_info", {}).get("editable") and url.scheme == "file":
        path = Path(url2pathname(url.path)).resolve(strict=True)
        return path.parent if path.name == "engine" else path
    return None


def _source_identity(root):
    if root is None:
        return None, None
    if not (root / '.git').exists():
        record = json.loads((root / 'source-identity.json').read_text())
        return record['revision'], None
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    diff = subprocess.check_output(["git", "diff", "--binary", "HEAD"], cwd=root)
    untracked = subprocess.check_output(
        ["git", "ls-files", "--others", "--exclude-standard", "-z"], cwd=root
    ).split(b"\0")
    digestor = hashlib.sha256(diff)
    for name in filter(None, untracked):
        path = root / os.fsdecode(name)
        if path.is_file():
            digestor.update(name + b"\0" + path.read_bytes())
    return revision, digestor.hexdigest()


def verify_identity(identity):
    """Check a captured identity without needing access to the original machine."""
    def sha(key):
        return re.fullmatch("[a-f0-9]{64}", identity.get(key) or "")

    if identity.get("backend") != "rust" or not re.fullmatch("(?:[a-f0-9]{40}|[a-f0-9]{64})", identity.get("source_revision") or ""):
        raise ValueError("missing Rust Engine source revision")
    for key in ("extension", "native_library", "asl_library"):
        if not identity.get(key) or not sha(key + "_sha256"):
            raise ValueError(f"missing Engine {key} path or hash")
    core = Path(identity["extension"])
    asl = Path(identity["asl_library"])
    if (core.parent != asl.parent or core == asl or identity["extension"] != identity["native_library"]
            or identity["extension_sha256"] != identity["native_library_sha256"]
            or identity.get("meson_build_dir") or identity.get("meson_configuration_sha256")):
        raise ValueError("inconsistent Rust Engine images")
    direct = identity.get("direct_url", {})
    editable = direct.get("dir_info", {}).get("editable") is True
    if identity.get("prepared_stage") == "editable":
        root = Path(identity.get("source_root") or "") / "engine"
        url = urlparse(direct.get("url", ""))
        config = identity.get("toolchain") or {}
        if (not root.is_absolute() or not editable or url.scheme != "file" or url.netloc not in ("", "localhost")
                or Path(url2pathname(url.path)) != root or core.parent != root / "src/epcsaft"
                or not all(sha(k) for k in ("source_diff_sha256", "lock_sha256", "cargo_lock_sha256",
                                            "build_configuration_sha256"))
                or identity.get("build_configuration") != str(core.parent / "_editable_build.json")
                or not config.get("rustc") or not config.get("target") or config.get("profile") != "release"
                or config.get("features") != ["extension-module"] or not isinstance(config.get("environment"), dict)
                or identity.get("wheel_sha256") or identity.get("source_archive_sha256")):
            raise ValueError("incomplete editable Engine build identity")
        return
    conda = [p for p in identity.get("conda_package", []) if p.get("name") == "epcsaft"]
    wheel = direct.get("archive_info", {}).get("hashes", {}).get("sha256")
    if (identity.get("prepared_stage") != "prepared" or editable or identity.get("build_configuration")
            or identity.get("build_configuration_sha256")
            or not sha("source_archive_sha256") or not (
                sha("wheel_sha256") and wheel == identity["wheel_sha256"]
                or not identity.get("wheel_sha256") and not identity.get("wheel") and len(conda) == 1
                and re.fullmatch("[a-f0-9]{64}", conda[0].get("sha256") or ""))):
        raise ValueError("missing Rust source archive or authenticated package digest")


def _editable(source, direct, package, core, asl, capture):
    root = source / "engine"
    url = urlparse(direct["url"])
    if (url.scheme != "file" or url.netloc not in ("", "localhost") or Path(url2pathname(url.path)) != root
            or package != root / "src/epcsaft/__init__.py" or not (source / ".git").exists()
            or core.parent != package.parent or asl.parent != package.parent):
        raise RuntimeError("editable Engine URL, package and images must match one checkout")
    path = package.parent / "_editable_build.json"
    receipt = json.loads(path.read_text(encoding="utf-8"))
    spec = spec_from_file_location("build_backend", Path(__file__).resolve().parents[1] / "engine/tools/build_backend.py")
    backend = module_from_spec(spec)
    spec.loader.exec_module(backend)
    compiler = subprocess.check_output([os.environ.get("RUSTC", "rustc"), "-vV"], cwd=root, text=True)
    host = next(line.split()[1] for line in compiler.splitlines() if line.startswith("host:"))
    expected = backend.fingerprint(root, compiler, os.environ.get("CARGO_BUILD_TARGET") or host)
    expected["images"] = {p.name: capture(p) for p in (core, asl)}
    if receipt != expected or not expected.get("uv_lock_sha256"):
        raise RuntimeError("stale editable Engine build, run bash tools/build-engine.sh")
    return path, receipt


def _mapped(path, mappings):
    path = path.resolve(strict=True)
    found = []
    for line in mappings:
        fields = line.split(maxsplit=5)
        if len(fields) != 6 or fields[5].endswith(" (deleted)"):
            continue
        mapped = Path(fields[5])
        if mapped.resolve() != path:
            continue
        stat = path.stat()
        major, minor = (int(v, 16) for v in fields[3].split(":"))
        if stat.st_ino != int(fields[4]) or (os.major(stat.st_dev), os.minor(stat.st_dev)) != (major, minor):
            raise RuntimeError(f"loaded Engine image was replaced; identify it in a fresh interpreter: {path}")
        found.append(path)
    if not found:
        raise RuntimeError(f"loaded Engine image is absent from process mappings: {path}")
    return path


def loaded_images():
    """Resolved paths of the images loaded in this process."""
    import ctypes
    if sys.platform == "darwin":
        dyld = ctypes.CDLL(None)
        dyld._dyld_get_image_name.restype = ctypes.c_char_p
        return sorted({Path(os.fsdecode(dyld._dyld_get_image_name(i))).resolve() for i in range(dyld._dyld_image_count())})
    if os.name != "nt":
        fields = (line.split(maxsplit=5) for line in Path("/proc/self/maps").read_text(encoding="utf-8").splitlines())
        return sorted({Path(f[5]).resolve() for f in fields if len(f) == 6 and f[5].startswith("/")})
    from ctypes import wintypes as w
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    psapi = ctypes.WinDLL("psapi", use_last_error=True)
    kernel.GetCurrentProcess.restype = w.HANDLE
    psapi.EnumProcessModules.argtypes = [w.HANDLE, ctypes.POINTER(w.HMODULE), w.DWORD, ctypes.POINTER(w.DWORD)]
    psapi.GetModuleFileNameExW.argtypes = [w.HANDLE, w.HMODULE, w.LPWSTR, w.DWORD]
    handles, needed = (w.HMODULE * 2048)(), w.DWORD()
    process = kernel.GetCurrentProcess()
    if not psapi.EnumProcessModules(process, handles, ctypes.sizeof(handles), ctypes.byref(needed)):
        raise ctypes.WinError(ctypes.get_last_error())
    if needed.value > ctypes.sizeof(handles):
        raise RuntimeError("loaded module inventory exceeds buffer")
    paths = []
    for handle in handles[:needed.value // ctypes.sizeof(w.HMODULE)]:
        name = ctypes.create_unicode_buffer(32768)
        if not psapi.GetModuleFileNameExW(process, handle, name, len(name)):
            raise ctypes.WinError(ctypes.get_last_error())
        paths.append(Path(name.value).resolve(strict=True))
    return sorted(paths)


def _backend(core_module, distribution):
    wheel = Parser().parsestr(distribution.read_text("WHEEL") or "") if distribution else Parser().parsestr("")
    declarations = wheel.get_all("Backend", [])
    if distribution and distribution.metadata.get("Backend"):
        declarations += distribution.metadata.get_all("Backend")
    generators = wheel.get_all("Generator", [])
    if len(generators) > 1 or len(declarations) > 1:
        raise RuntimeError("ambiguous Engine wheel backend")
    maturin = bool(generators and generators[0].lower().startswith("maturin"))
    if (declarations and declarations != ["rust"]) or (generators and not maturin):
        raise RuntimeError("inconsistent Engine backend metadata")
    if not (maturin or declarations) or (core_module is not None and getattr(core_module, "__backend__", None) != "rust"):
        raise RuntimeError("missing Engine Rust backend marker")
    return "rust"


def _file_key(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size


# Keep successful comparisons beside trusted Python bytecode, never in the
# installation or beside the wheel. A caller able to replace verifier code
# (including its bytecode) is outside the artifact verification boundary.
_IMAGE_CACHE = Path(__file__).resolve().parent / "__pycache__" / "engine-identity" / "images-v1"


def _trusted_cache_dir():
    if _IMAGE_CACHE.parent.parent.is_symlink():
        return False
    info = _IMAGE_CACHE.parent.lstat()
    return stat.S_ISDIR(info.st_mode) and info.st_uid == os.geteuid() and not info.st_mode & 0o022


def _cached_comparison(token):
    if os.name != "posix" or sys.dont_write_bytecode:
        return False
    try:
        if not _trusted_cache_dir():
            return False
        info = _IMAGE_CACHE.lstat()
        return (info.st_uid == os.geteuid() and info.st_mode == (stat.S_IFREG | 0o600)
                and info.st_size == len(token) and _IMAGE_CACHE.read_bytes() == token)
    except OSError:
        return False


def _save_comparison(token):
    if os.name != "posix" or sys.dont_write_bytecode:
        return
    from tempfile import TemporaryDirectory

    try:
        _IMAGE_CACHE.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        if not _trusted_cache_dir():
            return
        with TemporaryDirectory(dir=_IMAGE_CACHE.parent) as tmp:
            pending = Path(tmp) / "comparison"
            pending.write_bytes(token)
            pending.chmod(0o600)
            os.replace(pending, _IMAGE_CACHE)
    except OSError:
        pass  # A read-only checkout always uses the full comparison.


@lru_cache(maxsize=1)
def _verify_wheel_images(wheel, wheel_sha256, key, images):
    # Only reuse a successful byte-level check for the same freshly hashed
    # archive and installed images. ZIP metadata alone cannot prove equality.
    token = hashlib.sha256(json.dumps([wheel_sha256, key, images]).encode()).digest()
    if _cached_comparison(token):
        return
    with ZipFile(wheel) as archive:
        for name, expected in images:
            if archive.namelist().count(name) != 1:
                raise RuntimeError(f"Rust wheel image mismatch: {name}")
            with archive.open(name) as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                    raise RuntimeError(f"Rust wheel image mismatch: {name}")
    if _file_key(wheel) != key:
        raise RuntimeError("Rust wheel changed during verification")
    _save_comparison(token)


def _verify_rust_install(distribution, package, core, asl, wheel, direct, digest, verified):
    if not distribution or not package or package.parent != core.parent or asl.parent != core.parent:
        raise RuntimeError("Rust Engine requires one installed package with adjacent _core and ASL")
    files = distribution.files or []
    if any("epcsaft_native" in row.name.lower() or "epcsaft_ipopt_lock" in row.name.lower() for row in files):
        raise RuntimeError("legacy native image in Rust RECORD")
    images = []
    for path in (package, core, asl):
        name = "epcsaft/" + path.name
        rows = [row for row in files if str(row) == name]
        sha256 = digest(path)
        images.append((name, sha256))
        expected = base64.urlsafe_b64encode(bytes.fromhex(sha256)).decode().rstrip("=")
        if (len(rows) != 1 or rows[0].locate().resolve() != path or not rows[0].hash
                or rows[0].hash.mode != "sha256" or rows[0].hash.value != expected):
            raise RuntimeError(f"missing or mismatched Rust RECORD entry: {name}")
    if wheel:
        expected_hash = direct.get("archive_info", {}).get("hashes", {}).get("sha256")
        key = _file_key(wheel)
        if expected_hash != digest(wheel):
            raise RuntimeError("Rust wheel does not match direct_url SHA256")
        # The installation audit already hashed every unique ZIP member.
        if verified and verified[:3] == (wheel, key, expected_hash):
            for name, sha256 in images:
                encoded = base64.urlsafe_b64encode(bytes.fromhex(sha256)).decode().rstrip("=")
                if verified[3].get(name) != "sha256=" + encoded:
                    raise RuntimeError(f"Rust wheel image mismatch: {name}")
        else:
            _verify_wheel_images(wheel, expected_hash, key, tuple(images))


def loaded_identity(*, _verified_wheel=None):
    hashes = {}

    def capture(path):
        key = _file_key(path)
        if path not in hashes or hashes[path][0] != key:
            value = digest(path)
            if _file_key(path) != key:
                raise RuntimeError(f"Engine file changed during hashing: {path}")
            hashes[path] = key, value
        return hashes[path][1]

    epcsaft = import_module("epcsaft")
    _core = import_module("epcsaft._core")

    core = Path(_core.__file__).resolve(strict=True)
    package = Path(epcsaft.__file__).resolve(strict=True) if epcsaft.__file__ else None
    try:
        distribution = metadata.distribution("epcsaft")
        direct = json.loads(distribution.read_text("direct_url.json") or "{}")
        version = metadata.version("epcsaft")
    except metadata.PackageNotFoundError:
        distribution, direct, version = None, {}, None
    backend = _backend(_core, distribution)
    source = _source_root(direct)
    revision, source_diff = _source_identity(source)
    editable = direct.get("dir_info", {}).get("editable") is True
    # dyld names images by path only, so on macOS a replaced image is not detected as on Linux.
    modules = loaded_images()
    if getattr(_core, "__version__", version) != version:
        raise RuntimeError("loaded Engine version differs from distribution metadata")
    if core not in modules:
        raise RuntimeError(f"extension absent from loaded modules: {core}")
    asl = (core.parent / ASL).resolve(strict=True)
    unexpected = [p for p in modules if "epcsaft_native" in p.name.lower() or "epcsaft_ipopt_lock" in p.name.lower()
                  or ("epcsaft_asl" in p.name.lower() and p != asl)
                  or (p.name.startswith("_core.") and p.parent.name == "epcsaft" and p != core)]
    if unexpected:
        raise RuntimeError(f"mixed Rust Engine images: {unexpected}")
    numerical = core
    if sys.platform.startswith("linux"):
        mappings = Path("/proc/self/maps").read_text(encoding="utf-8").splitlines()
        for image in {core, numerical, asl}.intersection(modules):
            _mapped(image, mappings)
    url = urlparse(direct.get("url", ""))
    wheel = Path(url2pathname(url.path)) if url.scheme == "file" and url.path.endswith(".whl") else None
    options, receipt = None, {}
    if editable:
        if not source:
            raise RuntimeError("missing editable source checkout")
        options, receipt = _editable(source, direct, package, core, asl, capture)
    else:
        _verify_rust_install(distribution, package, core, asl, wheel, direct, capture, _verified_wheel)
    return {"backend": backend, "prepared_stage": "editable" if editable else "prepared",
            "interpreter": sys.executable, "python": sys.version, "version": version, "direct_url": direct,
            "wheel": str(wheel) if wheel else None,
            "wheel_sha256": capture(wheel) if wheel and wheel.is_file() else None,
            "conda_package": [json.loads(p.read_text()) for p in (Path(sys.prefix) / "conda-meta").glob("epcsaft-*.json")],
            "loaded_dlls": [{"path": str(p), "sha256": capture(p), "file_id": [p.stat().st_dev, p.stat().st_ino]}
                            for p in modules if p.is_file() and any(n in p.name.lower() for n in ("epcsaft", "ipopt", "mumps", "openblas"))]
                            if os.name == "nt" or sys.platform == "darwin" else [],
            "source_root": str(source) if source else None, "source_revision": revision,
            "source_diff_sha256": source_diff,
            "source_archive_sha256": json.loads((source / 'source-identity.json').read_text())['sha256']
                                     if source and not (source / '.git').exists() else None,
            "lock_sha256": receipt.get("uv_lock_sha256"), "cargo_lock_sha256": receipt.get("cargo_lock_sha256"),
            "toolchain": {k: receipt[k] for k in ("rustc", "target", "profile", "features", "environment")} if receipt else None,
            "build_configuration": str(options) if options and options.is_file() else None,
            "build_configuration_sha256": capture(options) if options and options.is_file() else None,
            "epcsaft": str(package) if package else None,
            "epcsaft_sha256": capture(package) if package and package.is_file() else None,
            "extension": str(core), "extension_sha256": capture(core),
            "native_library": str(numerical), "native_library_sha256": capture(numerical),
            "asl_library": str(asl) if asl else None, "asl_library_sha256": capture(asl) if asl else None}


def asl_library(identity=None):
    identity = identity or loaded_identity()
    path = identity.get("asl_library")
    if not path:
        raise RuntimeError("the selected Engine environment has no built ASL library")
    path = Path(path).resolve(strict=True)
    if digest(path) != identity.get("asl_library_sha256"):
        raise RuntimeError(f"selected ASL library changed after identity capture: {path}")
    return path


if __name__ == "__main__":
    saved_stdout = os.dup(1)
    os.dup2(2, 1)
    try:
        identity = loaded_identity()
        sys.stdout.flush()
    finally:
        os.dup2(saved_stdout, 1)
        os.close(saved_stdout)
    print(json.dumps(identity, sort_keys=True))
