import hashlib
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "packaging/conda-forge"))
from render_recipe import PLACEHOLDER, RECIPE, URL, render


def test_modes(tmp_path: Path) -> None:
    archive = tmp_path / "candidate with spaces.tar.gz"
    archive.write_bytes(b"candidate")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    revision = "a" * 40
    recipe = RECIPE.read_text()
    released = render(recipe, release_sha256=digest)
    local = render(recipe, local_archive=archive, expected_sha256=digest, revision=revision)
    assert URL in released and URL not in local
    assert f'path: "{archive.resolve().as_posix()}"' in local
    assert f'EPCSAFT_SOURCE_REVISION: "{revision}"' in local
    for text in (released, local):
        assert ("  license: BSD-3-Clause AND EPL-2.0 AND MPL-2.0 AND MIT AND Apache-2.0 "
                "AND Zlib AND LicenseRef-NIST AND LicenseRef-ASL-headers "
                "AND LicenseRef-USGS-PHREEQC AND LicenseRef-IAPWS-2009") in text.splitlines()
        assert any("CppAD-" in line and line.endswith("/epl-2.0.txt") for line in text.splitlines())
        assert f"source_sha256: {digest}" in text and PLACEHOLDER not in text
    with pytest.raises(ValueError, match="mismatch"):
        render(recipe, local_archive=archive, expected_sha256="a" * 64)


@pytest.mark.parametrize("digest", ["abc", "A" * 64, "g" * 64])
def test_invalid_digest(digest: str) -> None:
    with pytest.raises(ValueError, match="64 lowercase"):
        render(RECIPE.read_text(), release_sha256=digest)


@pytest.mark.parametrize("replacement", ["", PLACEHOLDER * 2])
def test_placeholder_must_be_unique(replacement: str) -> None:
    with pytest.raises(ValueError, match="exactly one"):
        render(RECIPE.read_text().replace(PLACEHOLDER, replacement), release_sha256="a" * 64)


def test_missing_release_source() -> None:
    with pytest.raises(ValueError, match="first recipe source"):
        render(RECIPE.read_text().replace(URL, ""), release_sha256="a" * 64)
