"""Names of the two Engine images in the active interpreter."""

import sys
import sysconfig
from pathlib import Path

ASL = {"win32": "epcsaft_asl.dll", "darwin": "libepcsaft_asl.dylib"}.get(
    sys.platform, "libepcsaft_asl.so"
)
PACKAGE = Path(sysconfig.get_paths()["platlib"]) / "epcsaft"
CORE = "_core" + sysconfig.get_config_var("EXT_SUFFIX")


def check_engine_images(images):
    expected = {(PACKAGE / name).resolve() for name in (CORE, ASL)}
    loaded = {
        p
        for p in images
        if p.parent.name.lower() in {"epcsaft", "epcsaft.libs"}
        or "epcsaft" in p.name.lower()
        or p.name.startswith("_core.")
    }
    if loaded != expected:
        raise ValueError(
            f"Engine image mismatch: missing {expected - loaded}, unexpected {loaded - expected}"
        )
