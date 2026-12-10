"""Loss-aware PC-SAFT format transport through native parameter admission."""

from copy import deepcopy
import csv
from importlib import import_module
import json
from pathlib import Path
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, Pure

ROOT = Path(__file__).resolve().parents[3]
RETAINED = ROOT / "engine/tests/cases/competitor-cross-check/results"

FEOS = [
    {"identifier": {"name": "ethanol", "cas": "64-17-5"}, "molarweight": 46.06844, "m": 2.3827,
     "sigma": 3.1771, "epsilon_k": 198.24,
     "association_sites": [{"na": 1, "nb": 1, "kappa_ab": 0.032384, "epsilon_k_ab": 2653.4}]},
    {"identifier": {"name": "second"}, "molarweight": 75.0, "m": 2.25, "sigma": 5.5, "epsilon_k": 300.0,
     "association_sites": [{"na": 1, "nb": 2, "kappa_ab": 0.024, "epsilon_k_ab": 1850.0}]},
]
BINARY = {"id1": {"name": "second"}, "id2": {"cas": "64-17-5"}, "k_ij": -0.03,
          "association_sites": [{"kappa_ab": 0.041, "epsilon_k_ab": 2100.0}]}
SINGLE = """Clapeyron Database File
PCSAFT [csvtype = single]
species,Mw,segment,sigma,epsilon,n_H,n_e,n_e1,n_e2
donor~|~A,30.0,1.1,3,160,2,0,0,0
acceptor~|~B,75.0,2.2,6,300,0,0,1,3
"""
PAIR = """Clapeyron Database File
PCSAFT Unlike Parameters
species1,species2,k,l
B,A,-0.03,0.08
"""
ASSOC = """Clapeyron Database File
PCSAFT [csvtype = assoc]
species1,site1,species2,site2,epsilon_assoc,bondvol
A,H,B,e2,1700,0.04
"""


@pytest.fixture
def formats(monkeypatch: pytest.MonkeyPatch) -> tuple[Any, Any]:
    monkeypatch.syspath_prepend(str(ROOT))
    return import_module("data.tools.feos_exchange"), import_module("data.tools.clapeyron_exchange")


def _admitted(result: Any) -> dict[str, Any]:
    assert result.rejected == ()
    assert isinstance(result.parameters, dict)
    return result.parameters


def _native_signature(mapping: dict[str, Any]) -> tuple[Any, ...]:
    parameters = Parameters.from_mapping(mapping)
    components = [(c["identifier"], c["fixed"]["molar_mass"]["value"]["unit"],
                   c["fixed"]["molar_mass"]["value"]["magnitude"],
                   [(p["family"], p["value"]["unit"], p["value"]["magnitude"]) for p in c["coefficients"]])
                  for c in mapping["components"]]
    pairs = [(r["component_id_a"], r["component_id_b"], [(p["family"], p["value"]) for p in r["coefficients"]])
             for r in mapping["pairs"]]
    sites = [(s["component_id"], s["site_id"], s["site_role"], s["multiplicity"])
             for s in mapping["topology"]["sites"]]
    return parameters.component_ids, parameters.site_ids, components, pairs, sites


@pytest.mark.parametrize("explicit", [False, True])
def test_feos_exchange_preserves_order_units_and_topology(formats: tuple[Any, Any], explicit: bool) -> None:
    feos, _ = formats
    binary = BINARY if explicit else {k: v for k, v in BINARY.items() if k != "association_sites"}
    original = _admitted(feos.import_feos(json.dumps(FEOS), json.dumps([binary])))
    replay = _admitted(feos.import_feos(*feos.export_feos(original)))
    assert _native_signature(original) == _native_signature(replay)
    assert _native_signature(original)[0:2] == (("ethanol", "second"), (
        ("ethanol", "a"), ("ethanol", "b"), ("second", "a"), ("second", "b"),
    ))
    edges = original["topology"]["edges"]
    replay_edges = replay["topology"]["edges"]
    for source, returned in zip(edges, replay_edges, strict=True):
        assert source["endpoint_a"] == returned["endpoint_a"]
        assert source["endpoint_b"] == returned["endpoint_b"]
        assert source["source"]["kind"] == returned["source"]["kind"]
        if "volume" in source:
            assert source["volume"]["value"]["magnitude"] == pytest.approx(
                returned["volume"]["value"]["magnitude"], rel=1e-14,
            )
    if explicit:
        assert edges[2]["volume"]["value"]["magnitude"] == pytest.approx(0.03667248986030364, rel=1e-12)
    rejected = feos.import_feos(json.dumps(FEOS), json.dumps([binary | {"l_ij": 0.02}]))
    assert rejected.rejected[0].reason == "FeOs binary record: unsupported fields l_ij"
    assert rejected.parameters["pairs"] == []
    with pytest.raises(ValueError, match="l_ij"):
        rejected.select(("ethanol", "second"))


def test_feos_export_refuses_association_energy_correction(formats: tuple[Any, Any]) -> None:
    feos, _ = formats
    native = _admitted(feos.import_feos(json.dumps(FEOS)))
    edge = next(e for e in native["topology"]["edges"] if e["source"]["kind"] == "combining-rule")
    edge["energy_correction"] = {"identity": "energy-correction",
                                 "value": {"magnitude": 0.026, "unit": "dimensionless"}}
    with pytest.raises(ValueError, match="unsupported FeOs association combining law"):
        feos.export_feos(native)


@pytest.mark.parametrize(("field", "family", "unit"), [
    ("mu", "dipole_moment", "debye"), ("q", "quadrupole_moment", "debye * angstrom"),
])
def test_feos_polar_units(formats: tuple[Any, Any], field: str, family: str, unit: str) -> None:
    feos, _ = formats
    native = _admitted(feos.import_feos(json.dumps([FEOS[0] | {field: 1.52}])))
    replay = _admitted(feos.import_feos(*feos.export_feos(native)))
    assert (family, unit, 1.52) in _native_signature(native)[2][0][-1]
    assert _native_signature(native) == _native_signature(replay)
    rejected = feos.import_feos(json.dumps([FEOS[0] | {"mu": 1.52, "q": 1.52}]))
    assert rejected.parameters is None
    with pytest.raises(ValueError, match="combined dipole/quadrupole"):
        rejected.select(("ethanol",))


def test_clapeyron_csv_types_and_round_trip(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    original = _admitted(clapeyron.import_clapeyron(SINGLE, PAIR, ASSOC))
    exported = clapeyron.export_clapeyron(original)
    replay = _admitted(clapeyron.import_clapeyron(*exported))
    assert _native_signature(original) == _native_signature(replay)
    ids, sites, components, pairs, topology = _native_signature(original)
    assert ids == ("donor", "acceptor")
    assert sites == (("donor", "H"), ("acceptor", "e1"), ("acceptor", "e2"))
    assert topology[-1] == ("acceptor", "e2", "acceptor", 3)
    assert components[0][1:] == ("kg / mol", 0.030, [
        ("segment_count", "dimensionless", 1.1),
        ("segment_diameter", "angstrom", 3.0),
        ("dispersion_energy_over_k", "kelvin", 160.0),
    ])
    assert pairs == [("donor", "acceptor", [
        ("k_ij", {"magnitude": -0.03, "unit": "dimensionless"}),
        ("l_ij", {"magnitude": 0.08, "unit": "dimensionless"}),
    ])]
    edge = replay["topology"]["edges"][0]
    assert edge["endpoint_a"] == {"component_id": "donor", "site_id": "H"}
    assert edge["endpoint_b"] == {"component_id": "acceptor", "site_id": "e2"}
    assert edge["volume"]["value"] == {"magnitude": 0.04, "unit": "dimensionless"}
    with pytest.raises(ValueError, match="unsupported association or mixing law"):
        clapeyron.import_clapeyron(SINGLE, PAIR, ASSOC, mixing="esd_runtime")
    with pytest.raises(ValueError, match="wrong CSV type"):
        clapeyron.import_clapeyron(SINGLE, ASSOC, PAIR)


def test_clapeyron_refuses_spcsaft_declaration(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    with pytest.raises(ValueError, match="unsupported Clapeyron model declaration 'sPCSAFT'"):
        clapeyron.import_clapeyron(SINGLE.replace("PCSAFT", "sPCSAFT"), PAIR, ASSOC)
    with pytest.raises(ValueError, match="unsupported Clapeyron model declaration 'sPCSAFT'"):
        clapeyron.import_clapeyron(SINGLE, PAIR, ASSOC.replace("PCSAFT", "sPCSAFT"))


def test_clapeyron_resolves_pair_and_association_alias_lists(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    params = _admitted(clapeyron.import_clapeyron(
        SINGLE, PAIR.replace("B,A,", "acceptor~|~B,A~|~donor,"),
        ASSOC.replace("A,H,B,e2,", "donor~|~A~|~new-name,H,B~|~acceptor,e2,"),
    ))
    assert params["pairs"][0]["coefficients"][0]["value"]["magnitude"] == -0.03
    edge, = params["topology"]["edges"]
    assert edge["endpoint_a"] == {"component_id": "donor", "site_id": "H"}
    assert edge["endpoint_b"] == {"component_id": "acceptor", "site_id": "e2"}


@pytest.mark.parametrize("case", ["FeOs self", "FeOs cross", "Clapeyron cross"])
def test_export_refuses_zero_volume_association(formats: tuple[Any, Any], case: str) -> None:
    feos, clapeyron = formats
    if case == "Clapeyron cross":
        params = _admitted(clapeyron.import_clapeyron(SINGLE, PAIR, ASSOC))
        export = clapeyron.export_clapeyron
    else:
        params = _admitted(feos.import_feos(json.dumps(FEOS), json.dumps([BINARY])))
        export = feos.export_feos
    for edge in params["topology"]["edges"]:
        is_self = edge["endpoint_a"]["component_id"] == edge["endpoint_b"]["component_id"]
        if is_self == (case == "FeOs self"):
            edge["volume"]["value"]["magnitude"] = 0.0
    assert Parameters.from_mapping(params).site_ids
    with pytest.raises(ValueError, match="explicit association energy and volume must be positive"):
        export(params)


@pytest.mark.parametrize("foreign", ["feos", "clapeyron"])
def test_catalog_accounts_for_rejected_rows_and_retains_valid_neighbors(formats: tuple[Any, Any], foreign: str) -> None:
    feos, clapeyron = formats
    if foreign == "feos":
        result = feos.import_feos(json.dumps([
            FEOS[0], FEOS[0] | {"identifier": {"name": "refused"}, "unsupported": 1}, FEOS[1],
        ]))
        selected = ("ethanol", "second")
        expected = ("pure[1]", "unconsumed field unsupported")
    else:
        singles = SINGLE.replace("acceptor~|~B,", "refused,20,1,3,150,1,0,-1,0\nacceptor~|~B,")
        result = clapeyron.import_clapeyron(singles, PAIR, ASSOC)
        selected = ("donor", "acceptor")
        expected = ("like:5", "invalid n_e1")
    refusal, = result.rejected
    assert (refusal.locator, refusal.reason) == expected
    assert result.select(selected).component_ids == selected
    with pytest.raises(ValueError, match=expected[1]):
        result.select(("refused",))


def test_clapeyron_accounts_for_rejected_pair_and_association_rows(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    result = clapeyron.import_clapeyron(SINGLE, PAIR.replace("0.08", "1.08"), ASSOC.replace(",e2,", ",missing,"))
    assert [(row.locator, row.reason) for row in result.rejected] == [
        ("pair:4", "l: size correction must be less than 1"),
        ("assoc:4", "unknown association site"),
    ]
    assert result.parameters["pairs"] == []
    assert result.parameters["topology"]["no_cross_association"] == []
    assert result.select(("donor",)).component_ids == ("donor",)


def test_feos_ambiguous_cas_refusal_blocks_both_candidate_selections(formats: tuple[Any, Any]) -> None:
    feos, _ = formats
    ethanol_b = FEOS[0] | {"identifier": {"name": "ethanol-alt", "cas": "64-17-5"}}
    result = feos.import_feos(json.dumps([FEOS[0], ethanol_b, FEOS[1]]), json.dumps([BINARY]))
    refusal, = result.rejected
    assert refusal.locator == "binary[0]"
    assert ("ethanol", "ethanol-alt") in refusal.endpoints
    assert result.parameters is not None
    assert [(p["component_id_a"], p["component_id_b"]) for p in result.parameters["pairs"]] == [
        ("ethanol", "ethanol-alt"),
    ]
    for candidate in ("ethanol", "ethanol-alt"):
        with pytest.raises(ValueError, match="ambiguous FeOs binary endpoint"):
            result.select((candidate, "second"))
    assert result.select(("ethanol",)).component_ids == ("ethanol",)


def test_feos_duplicate_json_member_rejects_row_and_keeps_neighbors(formats: tuple[Any, Any]) -> None:
    feos, _ = formats
    duplicate_row = json.dumps(FEOS[0]).replace('"m": 2.3827', '"m": 2.3827, "m": 2.5')
    payload = f"[{duplicate_row}, {json.dumps(FEOS[1])}]"
    result = feos.import_feos(payload)
    refusal, = result.rejected
    assert (refusal.locator, refusal.reason) == ("pure[0]", "duplicate FeOs JSON member")
    assert result.select(("second",)).component_ids == ("second",)
    with pytest.raises(ValueError, match="duplicate FeOs JSON member"):
        result.select(("ethanol",))


@pytest.mark.parametrize("binary_payload", [
    '[{"id1": {"name": "ethanol"}, "id1": {"name": "ethanol-alt"}, "id2": {"name": "second"}, "k_ij": -0.03}]',
    '[{"id1": {"name": "ethanol", "name": "ethanol-alt"}, "id2": {"name": "second"}, "k_ij": -0.03}]',
])
def test_feos_duplicate_binary_endpoint_blocks_all_candidates(
    formats: tuple[Any, Any], binary_payload: str,
) -> None:
    feos, _ = formats
    ethanol_b = FEOS[0] | {"identifier": {"name": "ethanol-alt", "cas": "999-99-9"}}
    result = feos.import_feos(json.dumps([FEOS[0], ethanol_b, FEOS[1]]), binary_payload)
    refusal, = result.rejected
    assert (refusal.locator, refusal.reason) == ("binary[0]", "duplicate FeOs JSON member")
    assert result.parameters is not None
    assert [(p["component_id_a"], p["component_id_b"]) for p in result.parameters["pairs"]] == [
        ("ethanol", "ethanol-alt"),
    ]
    for candidate in ("ethanol", "ethanol-alt"):
        with pytest.raises(ValueError, match="duplicate FeOs JSON member"):
            result.select((candidate, "second"))


@pytest.mark.parametrize("bad_row", [
    '{"id1": {"name": "comp-b"}, "id1": {"name": "comp-a"}, "id2": {"name": "comp-b"}, "k_ij": -0.03}',
    '{"id1": {"name": "comp-b", "name": "comp-a"}, "id2": {"name": "comp-b"}, "k_ij": -0.03}',
])
def test_feos_binary_refusal_matches_distinct_components_only(
    formats: tuple[Any, Any], bad_row: str,
) -> None:
    feos, _ = formats
    pure = [
        FEOS[0] | {"identifier": {"name": name, "cas": f"100-00-{i}"}}
        for i, name in enumerate(("comp-a", "comp-b", "comp-c", "comp-d"))
    ]
    valid_bc = '{"id1": {"name": "comp-b"}, "id2": {"name": "comp-c"}, "k_ij": -0.12}'
    result = feos.import_feos(json.dumps(pure), f"[{bad_row}, {valid_bc}]")
    assert len(result.rejected) == 1
    assert result.parameters is not None
    pair_keys = {frozenset((p["component_id_a"], p["component_id_b"])) for p in result.parameters["pairs"]}
    assert frozenset(("comp-a", "comp-b")) not in pair_keys
    assert frozenset(("comp-b", "comp-c")) in pair_keys
    assert frozenset(("comp-b", "comp-d")) in pair_keys
    with pytest.raises(ValueError, match="duplicate FeOs JSON member"):
        result.select(("comp-a", "comp-b"))
    assert result.select(("comp-b",)).component_ids == ("comp-b",)
    assert result.select(("comp-b", "comp-c")).component_ids == ("comp-b", "comp-c")
    assert result.select(("comp-b", "comp-d")).component_ids == ("comp-b", "comp-d")


def test_clapeyron_rejects_dependent_association_when_pair_is_rejected(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    result = clapeyron.import_clapeyron(
        SINGLE,
        PAIR.replace("-0.03", "not-a-number"),
        ASSOC.replace("0.04", "3.0e-30"),
        volume_basis="m3",
    )
    assert [row.locator for row in result.rejected] == ["pair:4", "assoc:4"]
    assert "unresolved binary pair" in result.rejected[1].reason
    assert result.parameters is not None
    assert result.parameters["pairs"] == []
    assert result.parameters["topology"]["edges"] == []
    with pytest.raises(ValueError, match="pair:4"):
        result.select(("donor", "acceptor"))


def test_clapeyron_default_preserves_no_cross_association(formats: tuple[Any, Any]) -> None:
    _, clapeyron = formats
    # Vanilla PCSAFT_like and PCSAFT_assoc at the design's pinned Clapeyron revision.
    like = """Clapeyron Database File
PCSAFT Like Parameters
species,Mw,segment,sigma,epsilon,n_H,n_e
methanol,32.042,1.5255,3.23,188.9,1,1
ethanol,46.069,2.3827,3.1771,198.24,1,1
"""
    assoc = """Clapeyron Database File
PCSAFT Assoc Parameters
species1,site1,species2,site2,epsilon_assoc,bondvol
methanol,H,methanol,e,2899.5,0.035176
ethanol,H,ethanol,e,2653.4,0.032384
"""
    params = _admitted(clapeyron.import_clapeyron(like, assoc_csv=assoc))
    replay = _admitted(clapeyron.import_clapeyron(*clapeyron.export_clapeyron(params)))
    assert _native_signature(params) == _native_signature(replay)
    absent, = replay["topology"]["no_cross_association"]
    assert (absent["component_id_a"], absent["component_id_b"]) == ("methanol", "ethanol")
    assert len(replay["topology"]["edges"]) == 2


@pytest.mark.parametrize(("temperature", "volume", "prefactor"), [
    (260.0, 0.03895040787228737, 2.763840860578926),
    (460.0, 0.0370291018209744, 2.6275089333829995),
])
def test_dimensional_association_prefactor_and_native_fractions(
    formats: tuple[Any, Any], temperature: float, volume: float, prefactor: float,
) -> None:
    _, clapeyron = formats
    # Reference prefactors in Å³ computed from (0.92 * (d_A + d_B) / 2)^3 * 0.04.
    # Use native state calculations with that dimensionful input and the same sigma^3 kernel.
    original = _admitted(clapeyron.import_clapeyron(SINGLE, PAIR, ASSOC, volume_basis="d(T)", at_temperature=temperature))
    direct = _admitted(clapeyron.import_clapeyron(
        SINGLE, PAIR, ASSOC.replace("0.04", str(prefactor * 1e-30)), volume_basis="m3",
    ))
    mapped = original["topology"]["edges"][0]["volume"]["value"]["magnitude"]
    assert mapped == pytest.approx(volume, rel=1e-14)
    assert mapped * 4.14 ** 3 == pytest.approx(prefactor, rel=1e-14)
    with pytest.raises(ValueError, match="temperature-limited.*#467"):
        clapeyron.export_clapeyron(original)
    with pytest.raises(ValueError, match="temperature-limited.*#467"):
        clapeyron.export_clapeyron(original, at_temperature=temperature + 1)
    replay = _admitted(clapeyron.import_clapeyron(*clapeyron.export_clapeyron(original, at_temperature=temperature)))
    assert replay["domains"][0]["temperature_min"] == replay["domains"][0]["temperature_max"] == temperature
    wrong = deepcopy(original)
    wrong["topology"]["edges"][0]["volume"]["value"]["magnitude"] = 0.04 * (volume / 0.04) ** (1 / 3)
    model, reference, returned, wrong_model = (
        Mixture(Parameters.from_mapping(item)) for item in (original, direct, replay, wrong)
    )
    for rho in (250.0, 3500.0):
        test, expected, round_trip, incorrect = (
            eos.state(temperature, rho=rho, x=(0.4, 0.6)) for eos in (model, reference, returned, wrong_model)
        )
        assert test.site_fractions == pytest.approx(expected.site_fractions, rel=1e-12)
        assert test.site_fractions == pytest.approx(round_trip.site_fractions, rel=1e-12)
        assert test.site_fractions[1] == 1.0  # The unused e1 site survives conversion.
        assert abs(test.site_fractions[0] - incorrect.site_fractions[0]) > 1e-5


@pytest.mark.parametrize(("foreign", "case"), [
    ("feos", "ethanol-fixed-373.15-liquid"), ("clapeyron", "C1-fixed-370.0-liquid"),
])
def test_native_helmholtz_against_pinned_foreign_cases(
    formats: tuple[Any, Any], foreign: str, case: str,
) -> None:
    feos, clapeyron = formats
    with (RETAINED / f"{foreign}-neutral-fixed-rows.csv").open(encoding="utf-8", newline="") as stream:
        reference = next(row for row in csv.DictReader(stream) if row["id"] == case and row["quantity"] == "ar")
    if foreign == "feos":
        params = _admitted(feos.import_feos(json.dumps(FEOS[:1])))
    else:
        params = _admitted(clapeyron.import_clapeyron(
            "Clapeyron Database File\nPCSAFT Like Parameters\n"
            "species,Mw,segment,sigma,epsilon\npropane,44.096,2.002,3.6184,208.11\n"
        ))
    state = Pure(Parameters.from_mapping(params)).state(float(reference["temperature_K"]),
                                                        rho=float(reference["density_mol_m3"]))
    assert state.residual_helmholtz == pytest.approx(float(reference["value"]), rel=1e-9)
