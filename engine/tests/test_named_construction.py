"""Named selection must reproduce explicit native inputs and refusals."""

import json
from pathlib import Path
from shutil import copytree

import pytest

from epcsaft import (
    DensityActionDirection, Mixture, ParameterError, Parameters, PressureActionDirection,
    PropertyObservable, Pure, installed_packet_root,
)
from epcsaft.eos import ActiveParameter, ParameterFamily, property_asl_record
from tests.packets import PACKETS

BINARY = "feos-gross-sadowski-2002-binary/1"
PURE = "feos-gross-sadowski-2002/1"


def test_named_binary_reverses_source_order_and_retains_packet_evidence() -> None:
    active = [ActiveParameter(ParameterFamily.Kij, [1, 2])]
    model = Mixture.from_names(["cyclohexane", "67-56-1"], packet=BINARY, active_parameters=active)
    ids = ("cyclohexane", "methanol")
    explicit = Parameters.from_packets(installed_packet_root(), [(BINARY, ids)])
    assert model.component_ids == ids
    assert model.active_parameter_values == [0.051]
    assert property_asl_record(model) == property_asl_record(Mixture(explicit, active_parameters=active))
    source, = model.packet_provenance
    assert source["packet"] == BINARY and source["components"] == list(ids)
    assert source["packet_fingerprint"] == "d5ee7ece7d3ae6111c88f3bd99bb43d08e7a9f64d72acddcc6f203ef50c2d742"
    assert any("Gross" in row["citation"] for row in source["sources"])
    assert "nine tabulated pairs" in source["domains"][0]["description"]


def test_alias_in_unlocked_catalog(tmp_path: Path) -> None:
    root = tmp_path / "packets"
    path = copytree(PACKETS / PURE, root / PURE) / "parameters/parameters.json"
    document = json.loads(path.read_text(encoding="utf-8"))
    water = next(row for row in document["components"] if row["component_id"] == "water")
    water["aliases"] = ["aqua"]
    path.write_text(json.dumps(document), encoding="utf-8")
    model = Pure.from_name("AQUA", packet=PURE, root=root)
    assert model.component_ids == ("water",)
    assert model.packet_provenance[0]["packet_fingerprint"] is None
    assert property_asl_record(model) == property_asl_record(Pure(Parameters.from_packets(root, [(PURE, ["water"])])))


def test_named_pure_accepts_omitted_action_increments() -> None:
    model = Pure.from_name("water", packet=PURE)
    density = model.density_actions(300., 20., observables=[PropertyObservable.ResidualEnthalpy],
                                    directions=[DensityActionDirection()])
    pressure = model.pressure_actions(300., 1000., phase="vapor", observables=[],
                                      directions=[PressureActionDirection()])
    assert density.results[0].action == 0.
    assert pressure.density_action == [0.]


def test_pair_overrides_reach_native_slots() -> None:
    pair = ("methanol", "cyclohexane")
    model = Mixture.from_names(pair, packet=BINARY, k_ij={pair: 0.012}, l_ij={pair: -0.003},
                               active_parameters=[ActiveParameter(family, [1, 2])
                                                  for family in (ParameterFamily.Kij, ParameterFamily.Lij)])
    assert model.active_parameter_values == [0.012, -0.003]


@pytest.mark.parametrize(("name", "packet", "error"), [
    ("water", "feos-gross-sadowski-2002", "packet/version"),
    ("watr", PURE, "no exact match"),
    ("water", "pahlavanzadeh-2013-mdea/1", "ambiguous.*water_2B.*water_4C"),
])
def test_refuse_unresolved_names(name: str, packet: str, error: str) -> None:
    with pytest.raises(ParameterError, match=error):
        Pure.from_name(name, packet=packet, root=PACKETS)


def test_missing_pair_and_conflicting_models_stay_refused() -> None:
    with pytest.raises(ParameterError, match="missing pair/ethane/methane/k_ij"):
        Mixture.from_names(["methane", "ethane"], packet="feos-gross-sadowski-2001/1")
    with pytest.raises(ParameterError, match="polar model .* conflicts"):
        Mixture.from_names(["acetone", "hexane"], root=PACKETS, packet=["gross-vrabec-2006/1", "gross-sadowski-2001/3"])


def test_explicit_cross_packet_pair_keeps_both_versions() -> None:
    versions = ["feos-gross-sadowski-2001/1", PURE]
    pair = ("methane", "methanol")
    model = Mixture.from_names(pair, packet=versions, k_ij={pair: 0.0})
    assert [row["packet"] for row in model.packet_provenance] == versions
    assert model.component_ids == pair
    with pytest.raises(ParameterError, match="keep components"):
        Mixture.from_names([*pair, "ethane"], packet=[*versions, versions[0]])


def test_current_directory_keeps_catalog_index_and_fingerprint(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(PACKETS)
    model = Pure.from_name("XLYOFNOQVPJJNP-UHFFFAOYSA-N", packet=PURE, root=".")
    assert model.component_ids == ("water",)
    assert model.packet_provenance[0]["packet_fingerprint"] == Pure.from_name(
        "water", packet=PURE, root=PACKETS
    ).packet_provenance[0]["packet_fingerprint"]
