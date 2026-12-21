"""Exercise the release archive boundary on every supported format."""
from zipfile import ZipFile

import pytest
from test_wheel_inventory import COMMIT, VERSION, candidate  # noqa: F401
from wheel_compliance import verify_licenses
from wheel_staging import stage


@pytest.mark.parametrize("target", [
    "manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "macosx_11_0_arm64", "macosx_10_15_x86_64", "win_amd64",
])
def test_staging(tmp_path, candidate, target):  # noqa: F811
    wheel = candidate(target, raw=True)
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    with pytest.raises(ValueError, match="filename"):
        stage(wheel, tmp_path / "other.tar.gz", COMMIT, "fixture")
    with pytest.raises(ValueError, match="commit"):
        stage(wheel, archive, "a" * 40, "fixture")
    with pytest.raises(ValueError, match="toolchain"):
        stage(wheel, archive, COMMIT, "")
    stage(wheel, archive, COMMIT, "fixture")
    with ZipFile(wheel) as z:
        record, _ = verify_licenses(z)
        assert record["commit"] == COMMIT and record["toolchain"] == "fixture"
        assert len(record["members"]) == 2
        assert {row["source"] for row in record["members"].values()} == {archive.name}


@pytest.mark.parametrize("target", ["manylinux_2_29_x86_64", "manylinux_2_28_x86_64.linux_x86_64",
                                    "macosx_arm64", "linux_x86_64"])
def test_reject_nonrelease_targets(candidate, target):  # noqa: F811
    with pytest.raises(ValueError, match="target|distribution wheel"):
        candidate(target)

@pytest.mark.parametrize("abi", ["cp311", "cp315", "abi3"])
def test_reject_wrong_abi(candidate, abi):  # noqa: F811
    with pytest.raises(ValueError, match="target|filename"):
        candidate(abi=abi)
