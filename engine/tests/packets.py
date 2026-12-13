from pathlib import Path
from runpy import run_path

PACKETS = Path(__file__).resolve().parents[2] / "data" / "packets"
_qualification = run_path(str(PACKETS.parent / "tools/qualification_inputs.py"))
PUBLIC_ARCHIVE = _qualification["PUBLIC_ARCHIVE"]


def omitted_packet(ref: str) -> bool:
    return bool(PUBLIC_ARCHIVE and _qualification["private_packet"](ref))


def packet_path(ref: str) -> Path:
    if omitted_packet(ref):
        import pytest

        pytest.skip(f"{ref} is excluded from the public source archive")
    return PACKETS / ref


def parameters_json(packet_id: str, version: int) -> Path:
    return packet_path(f"{packet_id}/{version}") / "parameters" / "parameters.json"
