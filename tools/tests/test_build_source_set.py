"""The locked registry and corresponding source must agree byte for byte."""
import io
import sys
import tarfile
from importlib import import_module
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
builder = import_module("build-source-set")


def tarball(path: Path, members: dict[str, bytes], *, commit: str | None = None) -> None:
    with tarfile.open(path, "w:gz", pax_headers={"comment": commit} if commit else None) as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def test_live_pins():
    pins = builder.pins(builder.ROOT)
    assert pins and any(name.startswith("pounce-rs-") for name in pins)
    for name, (url, digest) in pins.items():
        assert url.startswith("https://static.crates.io/crates/") and url.endswith("/" + name)
        assert len(bytes.fromhex(digest)) == 32


@pytest.mark.parametrize("fault", ["foreign", "checksum", "local"])
def test_invalid_cargo_sources(fault):
    package = 'name="external"\nversion="1"\n'
    if fault != "local":
        package += 'source="registry+https://github.com/rust-lang/crates.io-index"\nchecksum="' + "a"*64 + '"'
    if fault == "foreign":
        package = package.replace("registry+", "git+")
    if fault == "checksum":
        package = package.replace("aaaa", "oops")
    with pytest.raises(ValueError, match="Cargo"):
        builder.cargo_sources(("[[package]]\n" + package).encode())
