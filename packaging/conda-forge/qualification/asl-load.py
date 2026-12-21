"""Audit installed package images and load ASL before the Python extension."""

import ctypes
import sys
from pathlib import Path

from platform_names import ASL, CORE, PACKAGE, check_engine_images

sys.path.insert(0, str(Path("tools").resolve()))
from audit_wheel import FORBIDDEN, audit
from engine_identity import loaded_identity, loaded_images

for name in (ASL, CORE):
    audit(PACKAGE / name)

before = set(loaded_images())
adapter = ctypes.CDLL(str(PACKAGE / ASL))
assert "epcsaft" not in sys.modules and adapter.funcadd_ASL
identity = loaded_identity()
assert identity["backend"] == "rust"
images = set(loaded_images())
check_engine_images(images)
if unexpected := [p for p in images - before if FORBIDDEN.search(p.name)]:
    raise ValueError(f"unexpected loaded dependencies: {unexpected}")
print(identity)
