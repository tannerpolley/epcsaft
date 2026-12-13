"""Worker identity includes all public result fields down to the floating-point bits."""

from enum import Enum
from struct import pack
from typing import Any


def signature(value: Any) -> Any:
    if isinstance(value, float):
        return pack("d", value)
    if value is None or isinstance(value, (str, int, Enum)):
        return value
    if isinstance(value, (list, tuple)):
        return tuple(map(signature, value))
    if isinstance(value, dict):
        return {key: signature(item) for key, item in value.items()}
    fields = {name: signature(item) for name in dir(value)
              if not name.startswith("_") and name not in {"iteration_seconds", "elapsed_seconds", "process_id"}
              and not callable(item := getattr(value, name))}
    assert fields, type(value)
    return fields
