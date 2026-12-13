"""Operations shared by the Python adapters for native declarations."""

from collections.abc import Mapping, Sequence
from typing import Any

from . import _core


def supplied(**fields: Any) -> dict[str, Any]:
    """Omit absent arguments so the native constructor owns its defaults."""
    return {name: value for name, value in fields.items() if value is not None}


def set_fields[T](record: T, **fields: object) -> T:
    for name, value in fields.items():
        setattr(record, name, value)
    return record


def mapping(value: object, label: str, *, entries: bool | None = None) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        subject = f"{label} entries" if entries else label
        raise _core.ParameterError(f"{subject} must be {'mappings' if entries else 'a mapping'}")
    return value


def array(value: object, label: str, *, sequence: bool | None = None) -> Sequence[Any]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)):
        raise _core.ParameterError(f"{label} must be {'a sequence' if sequence else 'an array'}")
    return value


def enum_members[T](native: type[T], names: str, *, aliases: Mapping[str, str] | None = None) -> dict[str, T]:
    names_in_native = aliases or {}
    return {name: getattr(native, names_in_native.get(name, name.title().replace("_", ""))) for name in names.split()}
