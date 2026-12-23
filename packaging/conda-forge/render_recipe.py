"""Render the shipped conda recipe against one exact archive."""

import argparse
import hashlib
import json
import re
import tarfile
from pathlib import Path

RECIPE = Path(__file__).with_name("recipe.yaml")
PLACEHOLDER = "  source_sha256: UNSET_FILL_AT_RELEASE\n"
URL = "  - url: https://github.com/tannerpolley/epcsaft/releases/download/v${{ version }}/epcsaft-${{ version }}.tar.gz\n"


def replace_once(text: str, old: str, new: str) -> str:
    if text.count(old) != 1:
        raise ValueError(f"expected exactly one {old.strip()!r}")
    return text.replace(old, new)


def render(
    text: str,
    *,
    local_archive: Path | None = None,
    release_sha256: str | None = None,
    expected_sha256: str | None = None,
    revision: str | None = None,
    cargo_cache: Path | None = None,
    cargo_target_dir: Path | None = None,
) -> str:
    if cargo_target_dir is not None and cargo_cache is None:
        raise ValueError("--cargo-target-dir requires --cargo-cache")
    if (local_archive is None) == (release_sha256 is None):
        raise ValueError("select one archive mode")
    if (
        "outputs:" in text
        or text.count("\nsource:\n" + URL + "    sha256: ${{ source_sha256 }}\n\n") != 1
    ):
        raise ValueError("expected one release URL as the first recipe source")
    if local_archive is not None:
        with local_archive.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if expected_sha256 is not None and digest != expected_sha256:
            raise ValueError("archive SHA-256 mismatch")
        text = replace_once(
            text,
            URL,
            f"  - path: {json.dumps(local_archive.resolve().as_posix())}\n",
        )
        if not re.fullmatch("[0-9a-f]{40}", revision or ""):
            raise ValueError("expected a full commit SHA")
        with tarfile.open(local_archive, "r:gz") as archive:
            if archive.pax_headers.get("comment") != revision:
                raise ValueError("archive revision mismatch")
        text = replace_once(
            text,
            "EPCSAFT_SOURCE_REVISION: v${{ version }}\n",
            f'EPCSAFT_SOURCE_REVISION: "{revision}"\n',
        )
    else:
        if expected_sha256 is not None or revision is not None:
            raise ValueError("expected digest and revision require local archive mode")
        assert release_sha256 is not None
        digest = release_sha256
    if not re.fullmatch("[0-9a-f]{64}", digest):
        raise ValueError("expected 64 lowercase SHA-256 hex digits")
    if cargo_cache is not None:
        cache = cargo_cache.resolve()
        target = cargo_target_dir.resolve() if cargo_target_dir is not None else cache / "target"
        text = replace_once(
            text,
            "    env:\n",
            "    env:\n"
            f"      CARGO_TARGET_DIR: {json.dumps(target.as_posix())}\n"
            f"      CARGO_HOME: {json.dumps((cache / 'home').as_posix())}\n",
        )
    return replace_once(text, PLACEHOLDER, f'  source_sha256: "{digest}"\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--local-archive", type=Path)
    mode.add_argument("--release-sha256")
    parser.add_argument("--expected-sha256")
    parser.add_argument("--revision")
    parser.add_argument("--cargo-cache", type=Path)
    parser.add_argument("--cargo-target-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    options = vars(parser.parse_args())
    output = options.pop("output")
    output.write_text(render(RECIPE.read_text(), **options), encoding="utf-8")
