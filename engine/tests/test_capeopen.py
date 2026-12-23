"""CAPE-OPEN material, compound, property and equilibrium semantics for issue #362."""

import json
from dataclasses import replace
from math import exp
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K, Mixture, Parameters, PressureActionDirection, PropertyObservable, Pure, StatePoint,
    _core, capeopen, equilibrium as eq, find_packets,
)
from epcsaft.capeopen import CapePhaseStatus as Status
from epcsaft.equilibrium import Phase
from tests.equilibrium.test_declared_starts import _mea_flash
from tests.equilibrium.test_molar_targets import benzene as benzene
from tests.native_inputs import MEA, decode, halite_in_water, held, mea_cp, mea_mapping
from tests.packets import PACKETS, parameters_json

GROSS_SADOWSKI_PACKET = "feos-gross-sadowski-2001/1"


@pytest.fixture(scope="module")
def gross_sadowski_packet_root(tmp_path_factory: pytest.TempPathFactory) -> Path:
    # Fresh packages still resolve compound metadata. Limit each lookup to the supplying packet.
    data = tmp_path_factory.mktemp("capeopen-data")
    root = data / "packets"
    version = root / GROSS_SADOWSKI_PACKET
    version.parent.mkdir(parents=True)
    version.symlink_to(PACKETS / GROSS_SADOWSKI_PACKET, target_is_directory=True)
    (data / "packet-index.json").symlink_to(PACKETS.parent / "packet-index.json")
    return root


@pytest.fixture(scope="module")
def benzene_toluene(gross_sadowski_packet_root: Path) -> Mixture:
    return Mixture(Parameters.from_packets(
        gross_sadowski_packet_root,
        [(GROSS_SADOWSKI_PACKET, ["benzene", "toluene"])],
        k_ij={("benzene", "toluene"): 0.0},
    ))


@pytest.fixture(scope="module")
def ethane(gross_sadowski_packet_root: Path) -> Pure:
    return Pure(Parameters.from_packets(gross_sadowski_packet_root, [(GROSS_SADOWSKI_PACKET, ["ethane"])]))


@pytest.fixture
def package(benzene_toluene: Mixture) -> capeopen.PropertyPackage:
    return capeopen.PropertyPackage(
        benzene_toluene, phases=[Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")]
    )


def test_material_store_and_basis(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)
    assert material.GetPresentPhases() == (None, None)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^GetOverallProp:"):
        material.GetOverallProp("temperature", None)
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^GetSinglePhaseProp:"):
        material.GetSinglePhaseProp("density", "Liquid", "Mole")
    material.SetSinglePhaseProp("Density", "liquid", "MOLE", [25])
    assert material.GetPresentPhases() == (("Liquid",), (Status.Cape_UnknownPhaseStatus,))
    assert material.GetSinglePhaseProp("density", "LIQUID", "Mole") == (25.0,)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetSinglePhaseProp("density", "Liquid", "Mass")
    material.SetSinglePhaseProp("density", "Liquid", "Mass", [2.5])
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetSinglePhaseProp("density", "Liquid", "Mole")
    assert material.GetSinglePhaseProp("density", "Liquid", "mass") == (2.5,)


def test_status_array_and_invalidation(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)
    labels = ("Vapor", "Liquid")
    statuses = (Status.Cape_Estimates, Status.Cape_AtEquilibrium)
    material.SetPresentPhases(labels, statuses)
    assert material.GetPresentPhases() == (labels, (2, 1))
    assert all(isinstance(status, Status) for status in material.GetPresentPhases()[1] or ())
    material.SetOverallProp("pressure", None, (1e5,))
    material.SetSinglePhaseProp("density", "Liquid", "Mole", (25.0,))
    assert material.GetPresentPhases() == (labels, statuses)
    material.SetSinglePhaseProp("pressure", "Liquid", None, (2e5,))
    assert material.GetPresentPhases() == (labels, (Status.Cape_Estimates, Status.Cape_UnknownPhaseStatus))
    assert material.GetSinglePhaseProp("density", "Liquid", "Mole") == (25.0,)
    for bad_statuses in ((1, 7), (1,)):
        with pytest.raises(capeopen.ECapeInvalidArgument, match="^SetPresentPhases:"):
            material.SetPresentPhases(labels, bad_statuses)
    assert material.GetPresentPhases() == (labels, (2, 0))


def test_two_phase_store_removes_pairs(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)
    material.SetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None, [2.0, 0.25])
    assert material.GetPresentPhases() == (("Vapor", "Liquid"), (0, 0))
    assert material.GetTwoPhaseProp("KVALUE", ("vapor", "liquid"), None) == (2.0, 0.25)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetTwoPhaseProp("kvalue", ("Liquid", "Vapor"), None)
    material.SetSinglePhaseProp("pressure", "Vapor", None, (1e5,))
    material.SetPresentPhases(("Liquid",), (Status.Cape_Estimates,))
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        material.GetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None)
    material.SetPresentPhases(("Vapor", "Liquid"), (0, 0))
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetSinglePhaseProp("pressure", "Vapor", None)


def test_material_validation(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)
    with pytest.raises(capeopen.ECapeOutOfBounds, match="^SetSinglePhaseProp:"):
        material.SetSinglePhaseProp("temperature", "Vapor", None, (float("nan"),))
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.SetOverallProp("fraction", "Mole", (1.0,))
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.SetOverallProp(None, None, (1.0,))
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.SetOverallProp("enthalpy", "Unknown", (1.0,))
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.SetSinglePhaseProp("pressure", "Solid9", None, (1e5,))
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.SetTwoPhaseProp("kvalue", ("Vapor",), None, (2.0, 0.25))
    assert material.GetPresentPhases() == (None, None)


def test_create_copy_and_clear(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)
    tpf = (450.0, 1e5, (0.5, 0.5))
    for prop, basis, values in [
        ("temperature", None, (450.0,)),
        ("pressure", None, (1e5,)),
        ("fraction", "Mole", (0.5, 0.5)),
    ]:
        material.SetOverallProp(prop, basis, values)
        material.SetSinglePhaseProp(prop, "Liquid", basis, values)
    material.SetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None, (2.0, 0.25))
    material.SetPresentPhases(("Liquid", "Vapor"), (1, 2))
    empty = material.CreateMaterial()
    assert empty.GetCompoundList() == material.GetCompoundList()
    assert empty.GetPhaseList() == material.GetPhaseList()
    assert empty.GetPresentPhases() == (None, None)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        empty.GetOverallTPFraction()
    empty.CopyFromMaterial(material)
    assert empty.GetPresentPhases() == material.GetPresentPhases()
    assert empty.GetOverallTPFraction() == empty.GetTPFraction("Liquid") == tpf
    assert empty.GetTwoPhaseProp("kvalue", ("Vapor", "Liquid"), None) == (2.0, 0.25)
    empty.ClearAllProps()
    assert empty.GetPresentPhases() == (None, None)
    assert empty.GetCompoundList() == material.GetCompoundList()
    assert material.GetOverallTPFraction() == tpf
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        empty.GetOverallProp("temperature", None)
    other = capeopen.PropertyPackage(
        package._model, phases=[Phase("Vapor", kind="vapor"), Phase("Liquid", kind="liquid")]
    )
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CopyFromMaterial:"):
        empty.CopyFromMaterial(capeopen.MaterialObject(other))


def test_material_context_and_forwarding(package: capeopen.PropertyPackage) -> None:
    material = capeopen.MaterialObject(package)

    class ForeignMaterial:
        def __getattr__(self, name: str) -> Any:
            return getattr(material, name)

    foreign = ForeignMaterial()
    package.SetMaterial(foreign)
    assert package._material is foreign
    with pytest.raises(capeopen.ECapeInvalidArgument, match="^SetMaterial:"):
        package.SetMaterial(object())
    assert package._material is foreign
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        material.CopyFromMaterial(foreign)
    package.UnsetMaterial()
    assert package._material is None
    package.SetMaterial(material)
    assert package._material is material
    assert material.GetNumCompounds() == 2
    assert material.GetConstPropList() == (
        "charge", "molecularWeight", "casRegistryNumber", "chemicalFormula", "iupacName", "SMILESformula"
    )
    assert material.GetCompoundConstant(["charge"], None) == (0, 0)
    assert material.GetNumPhases() == 2
    assert material.GetPhaseList() == (("Liquid", "Vapor"), ("Liquid", "Vapor"), (None, None))
    assert material.GetPhaseInfo("vapor", "STATEOFAGGREGATION") == "Vapor"
    assert material.GetPhaseInfo("Liquid", "TypeOfSolid") is None
    assert material.GetUniversalConstantList() == ("molarGasConstant",)
    assert material.GetUniversalConstant("MOLARGASCONSTANT") == GAS_CONSTANT_J_PER_MOL_K
    with pytest.raises(capeopen.ECapeInvalidArgument):
        material.GetUniversalConstant("avogadroConstant")
    assert not hasattr(material, "CalcEquilibrium")
    assert not hasattr(material, "SetMaterial")


def test_compound_list_and_constants(package: capeopen.PropertyPackage) -> None:
    compounds, _, _, boil_temps, masses, _ = package.GetCompoundList()
    assert (compounds, boil_temps, masses) == (("benzene", "toluene"), None, (78.114, 92.141))
    assert package.GetCompoundConstant(["molecularWeight"], None) == (78.114, 92.141)
    assert package.GetCompoundConstant(["MOLECULARWEIGHT", "charge"], ["Toluene", "benzene"]) == (92.141, 78.114, 0, 0)
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^GetCompoundConstant:"):
        package.GetCompoundConstant(["normalBoilingPoint"], None)
    with pytest.raises(capeopen.ECapeInvalidArgument):
        package.GetCompoundConstant(None, None)
    with pytest.raises(capeopen.ECapeInvalidArgument):
        package.GetCompoundConstant(["charge"], ["water"])
    assert "vaporPressure" in package.GetTDependentPropList()
    assert package.GetPDependentPropList() == ("boilingPointTemperature",)


def test_packet_compound_identifiers_use_supplying_version(tmp_path: Path) -> None:
    packet = "feos-gross-sadowski-2002"
    filename = "parameters/parameters.json"
    document = json.loads((PACKETS / packet / "1" / filename).read_text(encoding="utf-8"))
    root = tmp_path / "packets"
    water = next(record for record in document["components"] if record["component_id"] == "water")
    methanol = next(record for record in document["components"] if record["component_id"] == "methanol")
    del methanol["identifier"]["cas"]
    # The older version omits water SMILES so selecting the first matching row fails.
    for version in ("2", "1"):
        if version == "1":
            del water["identifier"]["smiles"]
        path = root / packet / version / filename
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps(document), encoding="utf-8")

    selection = [(f"{packet}/2", ["water", "methanol"])]
    params = Parameters.from_packets(root, selection, k_ij={("water", "methanol"): 0.0})
    selection[0][1].reverse()
    assert params.packet_selection == (root, ((f"{packet}/2", ("water", "methanol")),))
    package = capeopen.PropertyPackage(Mixture(params), phases=[Phase("Liquid", kind="liquid")])
    older, water_row = find_packets("water", root)
    assert (older.packet, older.smiles) == (f"{packet}/1", None)
    assert (water_row.packet, water_row.cas, water_row.smiles) == (f"{packet}/2", "7732-18-5", "O")
    methanol_row = next(row for row in find_packets("methanol", root) if row.packet == water_row.packet)
    rows = (water_row, methanol_row)
    compounds, formulae, names, _, _, casnos = package.GetCompoundList()
    assert compounds == ("water", "methanol")
    assert formulae == tuple(row.formula for row in rows)
    assert names == tuple(row.iupac_name for row in rows)
    assert casnos == (water_row.cas, methanol_row.cas) == ("7732-18-5", None)
    identifiers = ["chemicalFormula", "iupacName", "casRegistryNumber", "SMILESformula"]
    assert package.GetCompoundConstant(identifiers, ["water"]) == (
        water_row.formula, water_row.iupac_name, water_row.cas, water_row.smiles
    )
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as unavailable:
        package.GetCompoundConstant(identifiers, None)
    assert unavailable.value.propVals == (
        water_row.formula, methanol_row.formula, water_row.iupac_name, methanol_row.iupac_name,
        water_row.cas, methanol_row.cas, water_row.smiles, methanol_row.smiles,
    )


def test_mea_native_charges_and_partial_constants(package: capeopen.PropertyPackage) -> None:
    params = Parameters.from_mapping(mea_cp()["parameters"])
    mea = capeopen.PropertyPackage(Mixture(params), phases=[Phase("Liquid", kind="liquid")])
    charge = mea.GetCompoundConstant(["charge"], None)
    assert charge == tuple(params._native.charge_number)
    assert sum(z != 0 for z in charge) == 6
    ions = [c for c, z in zip(params.component_ids, charge, strict=True) if z]
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as missing:
        mea.GetPDependentProperty(["boilingPointTemperature"], 1e5, ions)
    assert missing.value.propVals == (None,) * 6
    compounds, formulae, names, boil_temps, masses, casnos = mea.GetCompoundList()
    assert (formulae, names, boil_temps, casnos) == (None, None, None, None)
    assert len(compounds) == 9
    assert masses == tuple(mass * 1000 for mass in params.molar_masses)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^GetCompoundConstant:") as unavailable:
        mea.GetCompoundConstant(["molecularWeight", "casRegistryNumber"], None)
    assert unavailable.value.propVals == masses + (None,) * 9
    with pytest.raises(capeopen.ECapeInvalidArgument):
        package.SetMaterial(capeopen.MaterialObject(mea))


def test_setter_vector_length_validation(package: capeopen.PropertyPackage) -> None:
    from collections.abc import Callable

    material = capeopen.MaterialObject(package)
    calls: tuple[Callable[[], None], ...] = (
        lambda: material.SetSinglePhaseProp("logFugacityCoefficient", "Liquid", None, (1.0,) * 5),
        lambda: material.SetTwoPhaseProp("logKvalue", ("Liquid", "Vapor"), None, (1.0,)),
        lambda: material.SetOverallProp("enthalpy", "Mole", ()),
        lambda: material.SetOverallProp("volume", "Mole", (1.0, 2.0)),
        lambda: material.SetSinglePhaseProp("density", "Liquid", "Mole", (1.0, 2.0, 3.0)),
    )
    for call in calls:
        with pytest.raises(capeopen.ECapeInvalidArgument):
            call()
    assert material.GetPresentPhases() == (None, None)


def liquid_material(package: capeopen.PropertyPackage, temperature: float, pressure: float,
                    x: tuple[float, ...]) -> capeopen.MaterialObject:
    material = capeopen.MaterialObject(package)
    material.SetSinglePhaseProp("temperature", "Liquid", None, (temperature,))
    material.SetSinglePhaseProp("pressure", "Liquid", None, (pressure,))
    material.SetSinglePhaseProp("fraction", "Liquid", "Mole", x)
    package.SetMaterial(material)
    return material


def test_single_phase_properties_and_basis(benzene: Pure) -> None:
    phase = Phase("Liquid", kind="liquid")
    package = capeopen.PropertyPackage(benzene, phases=[phase])
    material = liquid_material(package, 450.0, 3e6, (1.0,))
    point = StatePoint(benzene, temperature=450.0, pressure=3e6, fraction=(1.0,), phase=phase)
    state = benzene.state(450.0, P=3e6, phase="liquid", derived_properties=True)
    rows = (
        ("density", "Mole", state.molar_density, ".3f", "8930.250"),
        ("enthalpy", "Mole", state.total_enthalpy, ".2f", "72349.70"),
        ("heatCapacityCp", "Mole", state.total_isobaric_heat_capacity, ".4f", "177.3721"),
        ("compressibility", None, state.isothermal_compressibility, ".6e", "4.410684e-09"),
    )
    package.CalcSinglePhaseProp([name for name, *_ in rows] + ["Enthalpy.Dtemperature", "volume.Dmoles"], "liquid")
    for name, basis, native, precision, reference in rows:
        actual, = material.GetSinglePhaseProp(name, "Liquid", basis)
        assert actual == point[name] == native
        assert format(actual, precision) == reference
    assert material.GetSinglePhaseProp("enthalpy.Dtemperature", "Liquid", "Mole") == (point["enthalpy.Dtemperature"],)
    assert material.GetSinglePhaseProp("volume.Dmoles", "Liquid", "Mole") == tuple(point["volume.Dmoles"])
    for name, basis in (("density", None), ("compressibility", "Mole")):
        with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^GetSinglePhaseProp:"):
            material.GetSinglePhaseProp(name, "Liquid", basis)


def test_property_capabilities_without_material(package: capeopen.PropertyPackage) -> None:
    offered = set(package.GetSinglePhasePropList())
    assert {"enthalpy", "logFugacityCoefficient.Dpressure", "volume.Dtemperature", "volume.Dpressure", "volume.Dmoles"} <= offered
    assert offered.isdisjoint({"temperature", "pressure", "fraction", "phaseFraction", "volume", "kvalue",
                               "compressibility.Dpressure"})
    assert package.CheckSinglePhasePropSpec("ENTHALPY", "liquid")
    for name, phase in (("notAProperty", "Liquid"), ("enthalpy", "Solid9"), ("gibbsEnergy", "Liquid")):
        assert not package.CheckSinglePhasePropSpec(name, phase)
    for prop, label in ((None, "Liquid"), ("enthalpy", None)):
        with pytest.raises(capeopen.ECapeInvalidArgument, match="^CheckSinglePhasePropSpec:"):
            package.CheckSinglePhasePropSpec(prop, label)
    assert "logKvalue.Dpressure" in package.GetTwoPhasePropList()
    assert package.CheckTwoPhasePropSpec("kvalue", ("Liquid", "Vapor"))
    for prop, labels in (("kvalue", ("Liquid",)), ("kvalue", None), ("kvalue", "LV"), (None, ("Liquid", "Vapor"))):
        with pytest.raises(capeopen.ECapeInvalidArgument, match="^CheckTwoPhasePropSpec:"):
            package.CheckTwoPhasePropSpec(prop, labels)
    with pytest.raises(capeopen.ECapeBadInvOrder, match="^CalcTwoPhaseProp:"):
        package.CalcTwoPhaseProp(("kvalue",), ("Liquid", "Vapor"))
    with pytest.raises(capeopen.ECapeBadInvOrder, match="^CalcSinglePhaseProp:"):
        package.CalcSinglePhaseProp(["density"], "Liquid")


def test_ln_phi_native_parity_and_no_material_io(package: capeopen.PropertyPackage) -> None:
    x = (0.5, 0.5)
    with pytest.raises(capeopen.ECapeBadInvOrder, match="^CalcAndGetLnPhi:"):
        package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, x, 1)
    empty = capeopen.MaterialObject(package)
    package.SetMaterial(empty)
    ln_phi, *unrequested = package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, x, 1)
    assert unrequested == [None, None, None]
    assert empty.GetPresentPhases() == (None, None)
    material = liquid_material(package, 450.0, 3e6, x)
    package.CalcSinglePhaseProp(["logFugacityCoefficient"], "Liquid")
    assert ln_phi == material.GetSinglePhaseProp("logFugacityCoefficient", "Liquid", None)
    model = package._model
    state = model.state(450.0, P=3e6, x=x, phase="liquid", derived_properties=True)
    assert state.log_fugacity_coefficient is not None
    assert ln_phi == tuple(state.log_fugacity_coefficient)
    before = material._values.copy(), material.GetPresentPhases()
    dt, dp = (
        tuple(row.action for row in model.pressure_actions(
            450.0, 3e6, x=x, phase="liquid", anchor=state, observables=[PropertyObservable.LogFugacityCoefficient],
            directions=[direction],
        ).results)
        for direction in (PressureActionDirection(composition=(0.0, 0.0), temperature=1.0),
                          PressureActionDirection(composition=(0.0, 0.0), pressure=1.0))
    )
    for flags, expected in ((2, (None, dt, None, None)), (4, (None, None, dp, None)), (6, (None, dt, dp, None)),
                            (7, (ln_phi, dt, dp, None))):
        assert package.CalcAndGetLnPhi("liquid", 450.0, 3e6, x, flags) == expected
    assert (material._values, material.GetPresentPhases()) == before


def test_ln_phi_validates_before_native_calls(package: capeopen.PropertyPackage, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("refused or empty request reached StatePoint")

    package.SetMaterial(capeopen.MaterialObject(package))
    monkeypatch.setattr(capeopen, "StatePoint", unexpected)
    x = (0.5, 0.5)
    assert package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, x, 0) == (None,) * 4
    for label, flags in (("absent", 1), (None, 1), ("Liquid", -1), ("Liquid", 16), ("Liquid", True)):
        with pytest.raises(capeopen.ECapeInvalidArgument, match="^CalcAndGetLnPhi:"):
            package.CalcAndGetLnPhi(label, 450.0, 3e6, x, flags)
    for fraction in ((1.0,), None):
        with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcAndGetLnPhi:"):
            package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, fraction, 8)


def test_density_branch_mismatch_leaves_material_unchanged(ethane: Pure) -> None:
    package = capeopen.PropertyPackage(ethane, phases=[Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")])
    material = liquid_material(package, 300.0, 100.0, (1.0,))
    for name, basis in (("temperature", None), ("pressure", None), ("fraction", "Mole")):
        material.SetSinglePhaseProp(name, "Vapor", basis, material.GetSinglePhaseProp(name, "Liquid", basis))
    state = ethane.state(300.0, P=100.0, phase="liquid")
    assert state.density_branch_mismatch and state.returned_density_branch == _core.DensityBranch.Vapor
    assert f"{state.molar_density:.6f}" == "0.040091"
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcTwoPhaseProp: density_branch_mismatch"):
        package.CalcTwoPhaseProp(["kvalue"], ("Vapor", "Liquid"))
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcSinglePhaseProp: density_branch_mismatch"):
        package.CalcSinglePhaseProp(["density", "logFugacityCoefficient"], "Liquid")
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcAndGetLnPhi: density_branch_mismatch"):
        package.CalcAndGetLnPhi("Liquid", 300.0, 100.0, (1.0,), 1)
    assert (material._values, material.GetPresentPhases()) == before


def test_failed_single_phase_batch_leaves_material_unchanged(package: capeopen.PropertyPackage) -> None:
    material = liquid_material(package, 450.0, 3e6, (0.5, 0.5))
    before = material._values.copy(), material.GetPresentPhases()
    for prop, reason in (
        ("gibbsEnergy", "no native state field"),
        ("massDensity", "only the Mole basis is supported"),
        ("volume", "no native molar-volume state field"),
        ("density.DmolFraction", "native composition directions keep total and charge fixed"),
        ("CompressibilityFactor.Dtemperature", "no native derivative observable"),
        ("notAProperty", "no native state-point property route"),
    ):
        with pytest.raises(capeopen.ECapeLimitedImpl, match=f"^CalcSinglePhaseProp: .*: {reason}$"):
            package.CalcSinglePhaseProp(["density", prop, "compressibility"], "Liquid")
        assert (material._values, material.GetPresentPhases()) == before
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcSinglePhaseProp: enthalpy .*MissingRecord"):
        package.CalcSinglePhaseProp(["density", "compressibility", "enthalpy"], "Liquid")
    assert (material._values, material.GetPresentPhases()) == before


def test_invalid_mole_fractions_preserve_native_cause(package: capeopen.PropertyPackage) -> None:
    fraction = (0.4, 0.4)
    material = liquid_material(package, 450.0, 3e6, fraction)
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeSolvingError, match="^CalcSinglePhaseProp: mole fractions must sum to one") as stored:
        package.CalcSinglePhaseProp(["density"], "Liquid")
    assert isinstance(stored.value.__cause__, _core.ParameterError)
    # Explicit amounts are normalized by the native feed route, stored fractions are strict.
    assert package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, fraction, 1) == package.CalcAndGetLnPhi(
        "Liquid", 450.0, 3e6, (0.5, 0.5), 1
    )
    assert (material._values, material.GetPresentPhases()) == before


def test_unavailable_vector_and_exception_translation(package: capeopen.PropertyPackage, monkeypatch: pytest.MonkeyPatch) -> None:
    x = (0.5, 0.5)
    material = liquid_material(package, 450.0, 3e6, x)
    before = material._values.copy(), material.GetPresentPhases()

    def unavailable(*args: Any, **kwargs: Any) -> SimpleNamespace:
        return SimpleNamespace(results=[SimpleNamespace(action=1.0, status="Available"),
                                        SimpleNamespace(action=None, status="Unavailable")])

    monkeypatch.setattr(Mixture, "pressure_actions", unavailable)
    prop = "logFugacityCoefficient.Dtemperature"
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcSinglePhaseProp: .*Unavailable"):
        package.CalcSinglePhaseProp(["density", prop], "Liquid")
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcAndGetLnPhi: .*Unavailable"):
        package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, x, 3)
    assert (material._values, material.GetPresentPhases()) == before

    def fail(*args: Any, **kwargs: Any) -> Any:
        raise failure

    monkeypatch.setattr(Mixture, "state", fail)
    failure: Exception = _core.EosError("density solve failed")
    with pytest.raises(capeopen.ECapeSolvingError, match="^CalcSinglePhaseProp: density solve failed") as solving:
        package.CalcSinglePhaseProp(["density"], "Liquid")
    assert solving.value.__cause__ is failure
    failure = TypeError("programming error")
    with pytest.raises(TypeError) as programming:
        package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, x, 1)
    assert programming.value is failure
    assert (material._values, material.GetPresentPhases()) == before


def test_single_phase_property_on_a_foreign_material(package: capeopen.PropertyPackage) -> None:
    material = liquid_material(package, 450.0, 3e6, (0.5, 0.5))
    calls = []
    failure = capeopen.ECapeOutOfBounds("foreign setter rejected value")

    class ForeignMaterial:
        reject_compressibility = False

        def __getattr__(self, name: str) -> Any:
            return getattr(material, name)

        def SetSinglePhaseProp(self, prop: str, label: str, basis: str | None, values: tuple[float, ...]) -> None:
            if self.reject_compressibility and prop == "compressibility":
                raise failure
            calls.append((prop, label, basis, values))

    foreign = ForeignMaterial()
    package.SetMaterial(foreign)
    package.CalcSinglePhaseProp(["dEnSiTy", "compressibility"], "liquid")
    state = package._model.state(450.0, P=3e6, x=(0.5, 0.5), phase="liquid", derived_properties=True)
    assert calls == [("density", "Liquid", "Mole", (state.molar_density,)),
                     ("compressibility", "Liquid", None, (state.isothermal_compressibility,))]

    foreign.reject_compressibility = True
    first_write = calls[0]
    calls.clear()
    with pytest.raises(capeopen.ECapeOutOfBounds, match="^CalcSinglePhaseProp: foreign setter rejected value$") as error:
        package.CalcSinglePhaseProp(["density", "compressibility"], "Liquid")
    assert error.value.__cause__ is failure
    assert calls == [first_write]


def test_single_phase_missing_material_phase_and_unknown_branch_derivative(
    package: capeopen.PropertyPackage, benzene: Pure,
) -> None:
    vapor_only_pkg = capeopen.PropertyPackage(package._model, phases=[Phase("Vapor", kind="vapor")])
    vapor_only = capeopen.MaterialObject(vapor_only_pkg)
    vapor_only.SetPresentPhases(("Vapor",), (Status.Cape_UnknownPhaseStatus,))
    package.SetMaterial(vapor_only)
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcSinglePhaseProp:"):
        package.CalcSinglePhaseProp(["density"], "Liquid")

    benzene_pkg = capeopen.PropertyPackage(benzene, phases=[Phase("Liquid", kind="liquid")])
    material = liquid_material(benzene_pkg, 600.0, 3e6, (1.0,))
    benzene_pkg.SetMaterial(material)
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcSinglePhaseProp:.*pressure chart"):
        benzene_pkg.CalcSinglePhaseProp(["volume.Dpressure"], "Liquid")


_TEMPERATURE = ("temperature", None, "Overall")
_PRESSURE = ("pressure", None, "Overall")
_QUALITY = ("phaseFraction", "Mole", "Vapor")
_LV = ("Liquid", "Vapor")


def flash_material(
    package: capeopen.PropertyPackage, labels: tuple[str, ...] = _LV, fraction: tuple[float, ...] = (0.5, 0.5),
) -> capeopen.MaterialObject:
    material = capeopen.MaterialObject(package)
    material.SetPresentPhases(labels, (Status.Cape_Estimates,) * len(labels))
    material.SetOverallProp("fraction", "Mole", fraction)
    package.SetMaterial(material)
    return material


def assert_flash(material: capeopen.MaterialObject, point: StatePoint, labels: tuple[str, ...]) -> None:
    assert point.success, point.result.message if point.result is not None else "no solved phase"
    assert material.GetPresentPhases() == (labels, (Status.Cape_AtEquilibrium,) * len(labels))
    assert material.GetOverallProp("temperature", None) == (point.temperature,)
    assert material.GetOverallProp("pressure", None) == (point.pressure,)
    for label, native in zip(labels, point.phaseLabels, strict=True):
        view = point.phase(native)
        for name, basis, expected in (
            ("temperature", None, (view.temperature,)), ("pressure", None, (view.pressure,)),
            ("fraction", "Mole", view.fraction), ("phaseFraction", "Mole", (view.phaseFraction,)),
        ):
            assert material.GetSinglePhaseProp(name, label, basis) == expected


@pytest.mark.parametrize(("pressure", "labels"), ((692155.28, _LV), (3e6, ("Liquid",)), (1e5, ("Vapor",))))
def test_tp_flash(package: capeopen.PropertyPackage, pressure: float, labels: tuple[str, ...], evidence: Any) -> None:
    material = flash_material(package)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (pressure,))
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "unspecified")
    point = StatePoint(package._model, fraction=(0.5, 0.5), temperature=450.0, pressure=pressure,
                       phase=eq.Discover(trials=tuple(package._phases.values())))
    assert_flash(material, point, labels)
    assert material.GetOverallProp("fraction", "Mole") == (0.5, 0.5)
    shares = tuple(material.GetSinglePhaseProp("phaseFraction", label, "Mole")[0] for label in labels)
    evidence.observe(f"capeopen/TP/{pressure:g}", labels=labels, phase_fractions=shares)
    if labels == _LV:
        toluene = material.GetSinglePhaseProp("fraction", "Vapor", "Mole")[1]
        evidence.observe("capeopen/TP/vapor-toluene", value=toluene)
        assert shares == pytest.approx((0.6, 0.4), abs=5e-7)
        assert format(toluene, ".6f") == "0.413937"


@pytest.mark.parametrize("labels", (_LV, ("Vapor",)))
def test_flash_refuses_restricted_support(
    package: capeopen.PropertyPackage, labels: tuple[str, ...], monkeypatch: pytest.MonkeyPatch,
) -> None:
    restricted = capeopen.PropertyPackage(package._model, phases=[
        Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor", support=["benzene"]),
    ])
    material = flash_material(restricted, labels)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (692155.28,))
    before = material._values.copy(), material.GetPresentPhases()

    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("restricted support reached StatePoint")

    monkeypatch.setattr(capeopen, "StatePoint", unexpected)
    assert restricted.CheckEquilibriumSpec(_TEMPERATURE, _PRESSURE, "Unspecified") is False
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcEquilibrium: explicit phase support"):
        restricted.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before


def test_reflash_removes_phase_and_client_edit_resets_status(package: capeopen.PropertyPackage) -> None:
    material = flash_material(package)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (692155.28,))
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    material.SetOverallProp("pressure", None, (3e6,))
    assert material.GetPresentPhases() == (_LV, (Status.Cape_AtEquilibrium,) * 2)
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    point = StatePoint(package._model, fraction=(0.5, 0.5), temperature=450.0, pressure=3e6,
                       phase=eq.Discover(trials=tuple(package._phases.values())))
    assert_flash(material, point, ("Liquid",))
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^GetSinglePhaseProp:"):
        material.GetSinglePhaseProp("phaseFraction", "Vapor", "Mole")
    material.SetSinglePhaseProp("temperature", "Liquid", None, (451.0,))
    assert material.GetPresentPhases() == (("Liquid",), (Status.Cape_UnknownPhaseStatus,))


def test_discovery_uses_identified_state_and_present_label_order(package: capeopen.PropertyPackage) -> None:
    trials = (Phase("Gas", kind="vapor"), Phase("Overhead", kind="vapor"))
    gas_labels = capeopen.PropertyPackage(package._model, phases=trials)
    material = flash_material(gas_labels, ("Overhead", "Gas"))
    material.SetOverallProp("temperature", None, (600.0,))
    material.SetOverallProp("pressure", None, (6e6,))
    point = StatePoint(package._model, fraction=(0.5, 0.5), temperature=600.0, pressure=6e6,
                       phase=eq.Discover(trials=trials[::-1]))
    assert point.stateOfAggregation == ("Unknown",)
    gas_labels.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert_flash(material, point, ("Overhead",))

    material.SetPresentPhases(("Overhead", "Gas"), (Status.Cape_Estimates,) * 2)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (3e6,))
    point = StatePoint(package._model, fraction=(0.5, 0.5), temperature=450.0, pressure=3e6,
                       phase=eq.Discover(trials=trials[::-1]))
    assert point.success and point.stateOfAggregation == ("Liquid",)
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeSolvingError, match=rf"^CalcEquilibrium: .*{point.phaseLabels[0]} \(Liquid\)"):
        gas_labels.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before


@pytest.mark.parametrize(("quality", "pressure", "temperature", "shares"), (
    (0.0, "719300.24", "365.1928", (1.0, 0.0)), (1.0, "653144.11", "371.4233", (0.0, 1.0)),
))
def test_flash_quality_endpoints(
    package: capeopen.PropertyPackage, quality: float, pressure: str, temperature: str,
    shares: tuple[float, float], evidence: Any,
) -> None:
    for fixed, value, free, inputs, printed, precision in (
        (_TEMPERATURE, 450.0, "pressure", {"temperature": 450.0}, pressure, ".2f"),
        (_PRESSURE, 1e5, "temperature", {"pressure": 1e5, "temperature_guess": 370.0}, temperature, ".4f"),
    ):
        material = flash_material(package)
        material.SetOverallProp(fixed[0], None, (value,))
        if free == "temperature":
            material.SetOverallProp(free, None, (370.0,))
        material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", (quality,))
        spec = ("PHASEFRACTION", None, "vapor")
        assert package.CheckEquilibriumSpec(fixed, spec, "Unspecified")
        package.CalcEquilibrium(fixed, spec, "Unspecified")
        spec_values: dict[str, Any] = inputs
        point = StatePoint(package._model, fraction=(0.5, 0.5), phaseFraction=quality, **spec_values)
        assert_flash(material, point, _LV)
        native = point.result
        assert native is not None and native.success
        actual, = material.GetOverallProp(free, None)
        evidence.observe(f"capeopen/{fixed[0]}-Q{quality:g}/{free}", value=actual, phase_fractions=shares)
        assert actual == getattr(native, free)
        assert format(actual, precision) == printed
        assert tuple(native.phase_fractions) == shares
        for i, label in enumerate(_LV):
            assert material.GetSinglePhaseProp("phaseFraction", label, "Mole") == (shares[i],)
            assert material.GetSinglePhaseProp("fraction", label, "Mole") == tuple(native.phase_mole_fractions(i))


def test_flash_caloric_and_volume_closure(benzene: Pure, package: capeopen.PropertyPackage, evidence: Any) -> None:
    liquid = Phase("Liquid", kind="liquid")
    pure = capeopen.PropertyPackage(benzene, phases=[liquid])
    material = flash_material(pure, ("Liquid",), (1.0,))
    material.SetOverallProp("pressure", None, (3e6,))
    material.SetOverallProp("temperature", None, (440.0,))
    material.SetOverallProp("enthalpy", "Mole", (72349.70,))
    enthalpy = ("enthalpy", None, "Overall", "")
    pure.CalcEquilibrium(enthalpy, _PRESSURE, "Unspecified")
    ph = StatePoint(benzene, fraction=(1.0,), phase=liquid, pressure=3e6, enthalpy=72349.70, temperature_guess=440.0)
    assert_flash(material, ph, ("Liquid",))
    evidence.observe("capeopen/PH", temperature=ph.temperature)
    assert format(ph.temperature, ".2f") == "450.00"
    material.SetOverallProp("enthalpy", "Mass", (72349.70,))
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcEquilibrium: .*enthalpy unavailable"):
        pure.CalcEquilibrium(enthalpy, _PRESSURE, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before

    tp = StatePoint(benzene, fraction=(1.0,), phase=liquid, temperature=450.0, pressure=3e6)
    material.SetOverallProp("temperature", None, (440.0,))
    material.SetOverallProp("entropy", "Mole", (tp.entropy,))
    pure.CalcEquilibrium(_PRESSURE, ("entropy", "Mole", "Overall"), "Unspecified")
    ps = StatePoint(benzene, fraction=(1.0,), phase=liquid, pressure=3e6, entropy=tp.entropy, temperature_guess=440.0)
    assert_flash(material, ps, ("Liquid",))
    evidence.observe("capeopen/PS", temperature=ps.temperature)
    assert ps.temperature == pytest.approx(450.0, rel=1e-12)

    material.SetOverallProp("temperature", None, (440.0,))
    material.SetOverallProp("pressure", None, (2e6,))
    material.SetOverallProp("internalEnergy", "Mole", (ps.internalEnergy,))
    material.SetOverallProp("volume", "Mole", (ps.volume,))
    pure.CalcEquilibrium(("internalEnergy", None, "Overall"), ("volume", "Mole", "Overall"), "Unspecified")
    uv = StatePoint(benzene, fraction=(1.0,), phase=liquid, internalEnergy=ps.internalEnergy, volume=ps.volume,
                    temperature_guess=440.0, pressure_guess=2e6)
    assert_flash(material, uv, ("Liquid",))
    evidence.observe("capeopen/UV", temperature=uv.temperature, pressure=uv.pressure)
    assert uv.temperature == pytest.approx(450.0, rel=1e-12)
    assert uv.pressure == pytest.approx(3e6, rel=1e-12)

    material.SetOverallProp("temperature", None, (440.0,))
    material.SetOverallProp("pressure", None, (3e6,))
    material.SetOverallProp("density", "Mole", (tp.density,))
    density_spec = ("density", "Mole", "Overall")
    assert pure.CheckEquilibriumSpec(_PRESSURE, density_spec, "Unspecified")
    pure.CalcEquilibrium(_PRESSURE, density_spec, "Unspecified")
    prho = StatePoint(benzene, fraction=(1.0,), phase=liquid, pressure=3e6, density=tp.density, temperature_guess=440.0)
    assert_flash(material, prho, ("Liquid",))
    assert prho.temperature == pytest.approx(450.0, rel=1e-10)

    chem = capeopen.PropertyPackage(benzene, phases=[liquid], standard_gibbs_j_per_mol=(0.0,))
    chem_material = flash_material(chem, ("Liquid",), (1.0,))
    chem_material.SetOverallProp("temperature", None, (440.0,))
    chem_material.SetOverallProp("pressure", None, (3e6,))
    chem_material.SetOverallProp("volume", "Mole", (ps.volume,))
    chem_material.SetOverallProp("density", "Mole", (tp.density,))
    for volume_spec in (("volume", "Mole", "Overall"), density_spec):
        assert not chem.CheckEquilibriumSpec(_PRESSURE, volume_spec, "Unspecified")
        with pytest.raises(capeopen.ECapeLimitedImpl, match="volume pairs require"):
            chem.CalcEquilibrium(_PRESSURE, volume_spec, "Unspecified")

    material = flash_material(package)
    split = StatePoint(package._model, fraction=(0.5, 0.5), temperature=450.0, phaseFraction=0.4)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (split.pressure,))
    material.SetOverallProp("volume", "Mole", (split.volume,))
    package.CalcEquilibrium(_TEMPERATURE, ("volume", None, "Overall"), "Unspecified")
    tv = StatePoint(package._model, fraction=(0.5, 0.5), phase=tuple(package._phases.values()),
                    temperature=450.0, volume=split.volume, pressure_guess=split.pressure)
    assert_flash(material, tv, _LV)
    evidence.observe("capeopen/TV", pressure=tv.pressure, phase_fractions=tv.phaseFraction, reference=split.pressure)
    assert tv.pressure == pytest.approx(split.pressure, rel=1e-12)
    assert tv.phaseFraction == pytest.approx(split.phaseFraction, rel=1e-12)


def test_ph_flash_refusal_outside_declared_coexistence(benzene: Pure) -> None:
    phases = (Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor"))
    package = capeopen.PropertyPackage(benzene, phases=phases)
    material = flash_material(package, fraction=(1.0,))
    material.SetOverallProp("pressure", None, (1e5,))
    material.SetOverallProp("temperature", None, (353.08,))
    material.SetOverallProp("enthalpy", "Mole", (55000.0,))
    spec = ("enthalpy", "Mole", "Overall")
    assert package.CheckEquilibriumSpec(_PRESSURE, spec, "Unspecified")
    reason = "caloric target outside declared coexistence interval"
    with pytest.raises(ValueError, match=reason):
        StatePoint(benzene, fraction=(1.0,), phase=phases, pressure=1e5, enthalpy=55000.0, temperature_guess=353.08)
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeSolvingError, match=f"^CalcEquilibrium: {reason}") as exc:
        package.CalcEquilibrium(_PRESSURE, spec, "Unspecified")
    assert isinstance(exc.value.__cause__, ValueError)
    assert (material._values, material.GetPresentPhases()) == before


@pytest.mark.parametrize(("first", "second", "solution"), (
    (("temperature", None), _PRESSURE, "Unspecified"), ((None, None, "Overall"), _PRESSURE, "Unspecified"),
    (_TEMPERATURE, _PRESSURE, "Fast"), (_TEMPERATURE, _PRESSURE, None), ("TPQ", _PRESSURE, "Unspecified"),
    ((1, None, "Overall"), _PRESSURE, "Unspecified"), (("", None, "Overall"), _PRESSURE, "Unspecified"),
    (_TEMPERATURE, (*_PRESSURE, ("benzene",)), "Unspecified"),
))
def test_flash_spec_syntax(package: capeopen.PropertyPackage, first: Any, second: Any, solution: Any) -> None:
    for method in (package.CheckEquilibriumSpec, package.CalcEquilibrium):
        with pytest.raises(capeopen.ECapeBadInvOrder, match=f"^{method.__name__}:"):
            method(first, second, solution)
    flash_material(package)
    for method in (package.CheckEquilibriumSpec, package.CalcEquilibrium):
        with pytest.raises(capeopen.ECapeInvalidArgument, match=f"^{method.__name__}:"):
            method(first, second, solution)


@pytest.mark.parametrize(("first", "second", "solution", "category", "reason"), (
    (("notAProperty", None, "Overall"), _PRESSURE, "Unspecified", capeopen.ECapeInvalidArgument, "identifier"),
    (_QUALITY, ("enthalpy", None, "Overall"), "Unspecified", capeopen.ECapeLimitedImpl, "caloric targets"),
    (_TEMPERATURE, _PRESSURE, "Retrograde", capeopen.ECapeLimitedImpl, "Retrograde"),
    (_TEMPERATURE, _PRESSURE, "normal", capeopen.ECapeLimitedImpl, "normal"),
    (_TEMPERATURE, ("phaseFraction", "Mass", "Vapor"), "Unspecified", capeopen.ECapeLimitedImpl, "Mole"),
    (_TEMPERATURE, (*_PRESSURE, "benzene"), "Unspecified", capeopen.ECapeLimitedImpl, "compound"),
    (_TEMPERATURE, ("phaseFraction", "Mole", "Liquid"), "Unspecified", capeopen.ECapeLimitedImpl, "Vapor label"),
    ((_TEMPERATURE[0], None, "L9"), _PRESSURE, "Unspecified", capeopen.ECapeLimitedImpl, "Overall"),
    (_TEMPERATURE, ("density", None, "Overall"), "Unspecified", capeopen.ECapeLimitedImpl, "homogeneous density"),
))
def test_flash_spec_capability(
    package: capeopen.PropertyPackage, first: Any, second: Any, solution: str, category: type[Exception], reason: str,
) -> None:
    flash_material(package)
    assert package.CheckEquilibriumSpec(first, second, solution) is False
    with pytest.raises(category, match=f"^CalcEquilibrium: .*{reason}"):
        package.CalcEquilibrium(first, second, solution)


def test_flash_initialisation_and_native_cause(package: capeopen.PropertyPackage, monkeypatch: pytest.MonkeyPatch) -> None:
    material = capeopen.MaterialObject(package)
    package.SetMaterial(material)
    for labels in (None, ("L9",)):
        with monkeypatch.context() as patch:
            if labels is not None:
                patch.setattr(material, "GetPresentPhases", lambda: (labels, (Status.Cape_Estimates,)))
            assert package.CheckEquilibriumSpec(_TEMPERATURE, _PRESSURE, "Unspecified") is False
            with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcEquilibrium:"):
                package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    material.SetPresentPhases(("Liquid",), (Status.Cape_Estimates,))
    assert package.CheckEquilibriumSpec(_TEMPERATURE, _PRESSURE, "Unspecified") is True
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcEquilibrium: .*fraction"):
        package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    material.SetOverallProp("fraction", "Mole", (0.4, 0.4))
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetOverallProp("pressure", None, (3e6,))
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcEquilibrium: mole fractions must sum to one") as exc:
        package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert isinstance(exc.value.__cause__, _core.ParameterError)
    assert (material._values, material.GetPresentPhases()) == before


def test_flash_density_branch_mismatch(ethane: Pure) -> None:
    liquid = Phase("Liquid", kind="liquid")
    package = capeopen.PropertyPackage(ethane, phases=[liquid])
    material = flash_material(package, ("Liquid",), (1.0,))
    material.SetOverallProp("temperature", None, (300.0,))
    material.SetOverallProp("pressure", None, (100.0,))
    native = StatePoint(ethane, fraction=(1.0,), phase=liquid, temperature=300.0, pressure=100.0)
    assert native.state.density_branch_mismatch and format(native.density, ".6f") == "0.040091"
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcEquilibrium: density_branch_mismatch"):
        package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before


def test_equilibrium_on_foreign_material(package: capeopen.PropertyPackage) -> None:
    material = flash_material(package)
    material.SetOverallProp("temperature", None, (450.0,))
    material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", (0.4,))
    writes: list[tuple[Any, ...]] = []
    read_count = 0
    setter_failure = capeopen.ECapeOutOfBounds("foreign setter declined")

    class ForeignMaterial:
        reject = False

        def __getattr__(self, name: str) -> Any:
            return getattr(material, name)

        def GetOverallProp(self, prop: str, basis: str | None) -> tuple[float, ...]:
            nonlocal read_count
            read_count += 1
            return material.GetOverallProp(prop, basis)

        def GetSinglePhaseProp(self, prop: str, label: str, basis: str | None) -> tuple[float, ...]:
            nonlocal read_count
            read_count += 1
            return material.GetSinglePhaseProp(prop, label, basis)

        def SetSinglePhaseProp(self, prop: str, label: str, basis: str | None, values: tuple[float, ...]) -> None:
            if self.reject:
                raise setter_failure
            writes.append((prop, label, basis, values))
            material.SetSinglePhaseProp(prop, label, basis, values)

        def SetOverallProp(self, prop: str, basis: str | None, values: tuple[float, ...]) -> None:
            writes.append((prop, "Overall", basis, values))
            material.SetOverallProp(prop, basis, values)

        def SetPresentPhases(self, labels: tuple[str, ...], statuses: tuple[Status, ...]) -> None:
            assert labels == _LV and statuses == (Status.Cape_AtEquilibrium,) * len(labels)
            writes.append((labels, statuses))
            material.SetPresentPhases(labels, statuses)

    foreign = ForeignMaterial()
    package.SetMaterial(foreign)
    assert package.CheckEquilibriumSpec(_TEMPERATURE, _QUALITY, "Unspecified") is True
    assert read_count == 0 and writes == []
    package.CalcEquilibrium(_TEMPERATURE, _QUALITY, "Unspecified")
    point = StatePoint(package._model, fraction=(0.5, 0.5), temperature=450.0, phaseFraction=0.4)
    assert_flash(material, point, _LV)
    expected: list[tuple[Any, ...]] = []
    for label, native in zip(_LV, point.phaseLabels, strict=True):
        view = point.phase(native)
        expected.extend((
            ("temperature", label, None, (view.temperature,)), ("pressure", label, None, (view.pressure,)),
            ("fraction", label, "Mole", view.fraction), ("phaseFraction", label, "Mole", (view.phaseFraction,)),
        ))
    assert writes == [*expected, ("pressure", "Overall", None, (point.pressure,)), (_LV, (Status.Cape_AtEquilibrium,) * 2)]

    foreign.reject = True
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeOutOfBounds, match="^CalcEquilibrium: foreign setter declined") as exc:
        package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert exc.value.__cause__ is setter_failure
    assert (material._values, material.GetPresentPhases()) == before


def test_equilibrium_known_unsupported_identifiers(package: capeopen.PropertyPackage) -> None:
    material = flash_material(package)
    package.SetMaterial(material)
    for ident, reason in (
        ("flow", "no native state-point property route"),
        ("totalFlow", "no native state-point property route"),
        ("pH", "no native state-point property route"),
        ("pOH", "no native state-point property route"),
        ("dissociationConstant", "no native state-point property route"),
        ("massDensity", "only the Mole basis is supported"),
        ("specificEnthalpy", "only the Mole basis is supported"),
    ):
        spec = (ident, None, "Overall")
        assert package.CheckEquilibriumSpec(spec, _PRESSURE, "Unspecified") is False
        with pytest.raises(capeopen.ECapeLimitedImpl, match=f"^CalcEquilibrium:.*{reason}"):
            package.CalcEquilibrium(spec, _PRESSURE, "Unspecified")


@pytest.fixture
def reacting_mea() -> tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]]:
    data = mea_cp()
    model = Mixture(Parameters.from_mapping(data["parameters"]), thermochemistry=decode(data["thermochemistry"]))
    source = decode(data["observations"][0]["fields"]["problem"])
    ids = model.component_ids
    x = tuple(eq.feed_composition(model, eq.Amounts(dict(zip(ids, source.feed.values, strict=True)))))
    ref = source.neutral_reference
    chemistry = {
        "neutral_reference": eq.NeutralReference(
            solvent=ids[ref.solvent_index],
            standard_molality_mol_per_kg=ref.standard_molality_mol_per_kg,
            solute_molality_ratios=dict(zip(ids, ref.solute_molality_ratios, strict=True)),
        ),
        "reactions": [
            eq.Reaction(
                dict(zip(ids, reaction.stoichiometry, strict=True)), name=reaction.name,
                correlation=reaction.correlation, reference=reaction.reference,
            )
            for reaction in source.reactions
        ],
    }
    return model, Phase("Liquid", kind="liquid"), x, chemistry


class StandardFlashMaterial:
    """A foreign client whose setters accept only the standard flash identifiers."""

    def __init__(self, material: capeopen.MaterialObject) -> None:
        self.material = material
        self.writes: list[tuple[str, ...]] = []

    def __getattr__(self, name: str) -> Any:
        return getattr(self.material, name)

    def SetSinglePhaseProp(self, prop: str, label: str, basis: str | None, values: tuple[float, ...]) -> None:
        assert prop in ("temperature", "pressure", "fraction", "phaseFraction")
        self.writes.append((prop, label))
        self.material.SetSinglePhaseProp(prop, label, basis, values)

    def SetOverallProp(self, prop: str, basis: str | None, values: tuple[float, ...]) -> None:
        assert prop in ("temperature", "pressure", "fraction", "phaseFraction")
        self.writes.append((prop,))
        self.material.SetOverallProp(prop, basis, values)

    def SetPresentPhases(self, labels: tuple[str, ...], statuses: tuple[Status, ...]) -> None:
        assert statuses == (Status.Cape_AtEquilibrium,) * len(labels)
        self.writes.append(labels)
        self.material.SetPresentPhases(labels, statuses)


@pytest.mark.parametrize("foreign", [False, True])
def test_reacting_liquid_flash_and_properties(
    reacting_mea: tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]], foreign: bool,
    monkeypatch: pytest.MonkeyPatch, evidence: Any,
) -> None:
    model, liquid, x, chemistry = reacting_mea
    package = capeopen.PropertyPackage(model, phases=[liquid], **chemistry)
    material = liquid_material(package, 298.15, 1e5, x)
    material.SetOverallProp("temperature", None, (298.15,))
    material.SetOverallProp("pressure", None, (1e5,))
    material.SetOverallProp("fraction", "Mole", x)
    client = StandardFlashMaterial(material) if foreign else material
    package.SetMaterial(client)
    direct = StatePoint(model, fraction=x, phase=liquid, temperature=298.15, pressure=1e5, **chemistry)
    if not foreign:
        before = material._values.copy(), material.GetPresentPhases()
        with monkeypatch.context() as patch:
            patch.setattr(capeopen, "StatePoint", None)
            with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcSinglePhaseProp: .*Cape_AtEquilibrium"):
                package.CalcSinglePhaseProp(["density"], "Liquid")
        native = model.state(298.15, P=1e5, phase="liquid", x=x, derived_properties=True)
        assert native.log_fugacity_coefficient is not None and native.log_fugacity_coefficient[3:] == [None] * 6
        with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^CalcAndGetLnPhi:"):
            package.CalcAndGetLnPhi("Liquid", 298.15, 1e5, x, 1)
        # Give every species positive inventory while keeping the input off chemical equilibrium.
        argument = tuple((a + b) / 2 for a, b in zip(x, direct.phase("Liquid").fraction, strict=True))
        native = model.state(298.15, P=1e5, phase="liquid", x=argument, derived_properties=True)
        ln_phi, *_ = package.CalcAndGetLnPhi("Liquid", 298.15, 1e5, argument, 1)
        assert ln_phi == pytest.approx(native.log_fugacity_coefficient, rel=1e-12, abs=1e-12)
        assert (material._values, material.GetPresentPhases()) == before

    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert_flash(material, direct, ("Liquid",))
    assert material.GetSinglePhaseProp("phaseFraction", "Liquid", "Mole") == (1.0,)
    if isinstance(client, StandardFlashMaterial):
        assert client.writes[-1] == ("Liquid",)
        return

    assert direct.result is not None
    amount, = material.GetSinglePhaseProp("epcsaft:amounts", "Liquid", None)
    assert amount == direct.result.amounts[0] == pytest.approx(0.961455, rel=0, abs=5e-7)
    reacted = material.GetSinglePhaseProp("fraction", "Liquid", "Mole")
    assert reacted[1] == pytest.approx(0.0333178, rel=0, abs=5e-8)
    assert x[1] == pytest.approx(0.1076684, rel=0, abs=5e-8)

    package.CalcSinglePhaseProp(["density", "enthalpy"], "Liquid")
    phase_point = StatePoint(model, fraction=reacted, phase=liquid, temperature=298.15, pressure=1e5, **chemistry)
    phase = phase_point.phase("Liquid")
    density, = material.GetSinglePhaseProp("density", "Liquid", "Mole")
    enthalpy, = material.GetSinglePhaseProp("enthalpy", "Liquid", "Mole")
    assert density == phase.density == pytest.approx(51120.35, rel=0, abs=0.005)
    assert enthalpy == phase.enthalpy == pytest.approx(-279296.09, rel=0, abs=0.005)
    evidence.observe("capeopen/reacting-mea", feed_mea_fraction=x[1], liquid_mea_fraction=reacted[1],
                     amount_mol_per_mol_feed=amount, density_mol_m3=density, enthalpy_j_per_mol=enthalpy)


def test_reacting_quality_flash(monkeypatch: pytest.MonkeyPatch, evidence: Any) -> None:
    model = Mixture(Parameters.from_mapping(
        mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 3)), components=MEA
    ))
    feed = eq.Amounts({"carbon-dioxide": 0.3 * 9.7292821, "monoethanolamine": 9.7292821, "water": 76.9751925})
    x = tuple(eq.feed_composition(model, feed))
    reactions = _mea_flash(eq.Free()).reactions
    assert reactions
    liquid = Phase("Liquid", kind="liquid")
    package = capeopen.PropertyPackage(model, phases=[liquid, Phase("Vapor", kind="vapor")], reactions=reactions)
    material = flash_material(package, fraction=x)
    assert package.CheckEquilibriumSpec(_TEMPERATURE, _QUALITY, "Unspecified")
    assert package.CheckEquilibriumSpec(_PRESSURE, _QUALITY, "Unspecified")

    material.SetOverallProp("temperature", None, (318.15,))
    material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", (0.0,))
    native = eq.solve_equilibrium(
        model, eq.bubble_point(liquid=liquid, T=318.15, feed=eq.MoleFractions(dict(zip(MEA, x, strict=True))),
                              reactions=reactions)
    )
    assert native.success and native.pressure is not None, native.message
    package.CalcEquilibrium(_TEMPERATURE, _QUALITY, "Unspecified")
    assert material.GetOverallProp("pressure", None) == pytest.approx((native.pressure,), rel=1e-10)
    assert material.GetSinglePhaseProp("phaseFraction", "Vapor", "Mole") == (0.,)
    evidence.observe("capeopen/reacting-bubble", native_pressure_pa=native.pressure, vapor_amount=native.amounts[1])
    package.CalcEquilibrium(_PRESSURE, _QUALITY, "Unspecified")
    assert material.GetOverallProp("temperature", None) == pytest.approx((318.15,), rel=1e-10)

    material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", (0.5,))
    before = material._values.copy(), material.GetPresentPhases()
    monkeypatch.setattr(eq, "compile_problem", None)
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcEquilibrium: .*interior value requires conserved"):
        package.CalcEquilibrium(_TEMPERATURE, _QUALITY, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before


def test_reacting_dew_flash(evidence: Any) -> None:
    pair = ("butane", "isobutane")
    model = Mixture(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", pair)], k_ij={pair: 0.0}))
    reactions = [eq.Reaction({"butane": -1.0, "isobutane": 1.0}, equilibrium_constant=1.0)]
    phases = [Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")]
    package = capeopen.PropertyPackage(model, phases=phases, reactions=reactions)
    material = flash_material(package)
    material.SetOverallProp("temperature", None, (300.0,))
    material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", (1.0,))
    native = eq.solve_equilibrium(
        model, eq.dew_point(vapor=phases[1], T=300.0, feed=eq.MoleFractions(dict.fromkeys(pair, 0.5)),
                            reactions=reactions)
    )
    assert native.success, native.message
    package.CalcEquilibrium(_TEMPERATURE, _QUALITY, "Unspecified")
    assert material.GetPresentPhases() == (_LV, (Status.Cape_AtEquilibrium,) * 2)
    pressure, = material.GetOverallProp("pressure", None)
    assert pressure == pytest.approx(native.pressure, rel=1e-12, abs=1e-12)
    for i, label in enumerate(_LV):
        assert material.GetSinglePhaseProp("phaseFraction", label, "Mole") == (float(i),)
        assert material.GetSinglePhaseProp("fraction", label, "Mole") == pytest.approx(
            native.phase_mole_fractions(i), rel=1e-12, abs=1e-12
        )
    evidence.observe("capeopen/reacting-dew", pressure_pa=pressure, native_pressure_pa=native.pressure,
                     liquid_amount=material.GetSinglePhaseProp("epcsaft:amounts", "Liquid", None)[0])


@pytest.mark.parametrize(("molar", "total", "observable"), [
    ("enthalpy", "enthalpy_j", "SystemEnthalpy"), ("entropy", "entropy_j_per_k", "SystemEntropy"),
])
def test_reacting_caloric_flash(
    reacting_mea: tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]],
    molar: str, total: str, observable: str, evidence: Any,
) -> None:
    model, liquid, x, chemistry = reacting_mea
    package = capeopen.PropertyPackage(model, phases=[liquid], **chemistry)
    material = flash_material(package, ("Liquid",), x)
    material.SetOverallProp("temperature", None, (302.15,))
    material.SetOverallProp("pressure", None, (1e5,))
    tp = StatePoint(model, fraction=x, phase=liquid, temperature=298.15, pressure=1e5, **chemistry)
    assert tp.success
    molar_spec = (molar, "Mole", "Overall")
    material.SetOverallProp(molar, "Mole", (tp[molar],))
    assert package.CheckEquilibriumSpec(_PRESSURE, molar_spec, "Unspecified")
    before = material._values.copy(), material.GetPresentPhases()
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcEquilibrium: .*molar targets require conserved"):
        package.CalcEquilibrium(_PRESSURE, molar_spec, "Unspecified")
    assert (material._values, material.GetPresentPhases()) == before

    target = tp[observable]
    identifier = f"epcsaft:{total}"
    material.SetOverallProp(identifier, None, (target,))
    spec = (identifier, None, "Overall")
    assert package.CheckEquilibriumSpec(spec, _PRESSURE, "Unspecified")
    assert not package.CheckEquilibriumSpec(_PRESSURE, (identifier, "Mole", "Overall"), "Unspecified")
    direct = StatePoint(model, fraction=x, phase=liquid, temperature_guess=302.15, pressure=1e5,
                        **chemistry, **{total: target})
    args = (spec, _PRESSURE) if molar == "enthalpy" else (_PRESSURE, spec)
    package.CalcEquilibrium(*args, "Unspecified")
    assert_flash(material, direct, ("Liquid",))
    assert direct.temperature == pytest.approx(298.15, abs=5e-6, rel=0)
    evidence.observe(f"capeopen/reacting-{total}", target=target, temperature_k=direct.temperature)


@pytest.mark.parametrize(("present", "foreign"), [(True, False), (False, False), (True, True)])
def test_halite_flash(present: bool, foreign: bool, evidence: Any) -> None:
    model = held()
    request = halite_in_water(7.5)
    assert isinstance(request.phases, tuple) and request.solids and isinstance(request.feed, eq.Feed)
    liquid, = request.phases
    halite, = request.solids
    liquid = replace(liquid, name="Liquid")
    package = capeopen.PropertyPackage(
        model, phases=[liquid, Phase("Vapor", kind="vapor")], solids=[halite], neutral_reference=request.neutral_reference,
    )
    assert package.GetNumPhases() == 3
    assert package.GetPhaseList() == (("Liquid", "Vapor", halite.name), ("Liquid", "Vapor", "Solid"), (None,) * 3)
    assert package.GetPhaseInfo(halite.name, "StateOfAggregation") == "Solid"
    assert package.GetPhaseInfo(halite.name, "TypeOfSolid") == "PureSolid"
    assert package.GetPhaseInfo(halite.name, "KeyCompoundId") is None
    assert not package.CheckSinglePhasePropSpec("density", halite.name)

    x = tuple(eq.feed_composition(model, request.feed))
    labels = ("Liquid", halite.name) if present else ("Liquid",)
    material = flash_material(package, labels, x)
    assert isinstance(request.T, float) and isinstance(request.P, float)
    material.SetOverallProp("temperature", None, (request.T,))
    material.SetOverallProp("pressure", None, (request.P,))
    client = StandardFlashMaterial(material) if foreign else material
    package.SetMaterial(client)
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcSinglePhaseProp:"):
        package.CalcSinglePhaseProp(["density"], halite.name)
    assert package.CalcAndGetLnPhi(halite.name, request.T, request.P, x, 0) == (None, None, None, None)
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcAndGetLnPhi:"):
        package.CalcAndGetLnPhi(halite.name, request.T, request.P, x, 1)
    assert package.CheckEquilibriumSpec(_TEMPERATURE, _PRESSURE, "Unspecified")
    direct = StatePoint(model, phase=liquid, fraction=x, temperature=request.T, pressure=request.P,
                        solids=[halite] if present else [], neutral_reference=request.neutral_reference)
    assert direct.success
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    assert material.GetPresentPhases() == (labels, (Status.Cape_AtEquilibrium,) * len(labels))
    assert material.GetSinglePhaseProp("phaseFraction", "Liquid", "Mole") == (1.0,)
    aqueous = material.GetSinglePhaseProp("fraction", "Liquid", "Mole")
    assert aqueous == direct.phase("Liquid").fraction
    if present:
        assert x[1] - aqueous[1] > 0.01
        for prop, value in (("temperature", request.T), ("pressure", request.P)):
            assert material.GetSinglePhaseProp(prop, halite.name, None) == (value,)
        for prop in ("fraction", "phaseFraction"):
            with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="^GetSinglePhaseProp:"):
                material.GetSinglePhaseProp(prop, halite.name, "Mole")
        if isinstance(client, StandardFlashMaterial):
            assert client.writes[-3:] == [("temperature", halite.name), ("pressure", halite.name), labels]
        else:
            for prop in ("solid_amounts", "solid_affinity_decades"):
                assert material.GetSinglePhaseProp(f"epcsaft:{prop}", halite.name, None) == tuple(direct[prop])
    else:
        assert aqueous == pytest.approx(x, rel=1e-12, abs=1e-12)
    evidence.observe(f"capeopen/halite-present-{present}-foreign-{foreign}", liquid_sodium_mole_fraction=aqueous[1],
                     solid_amounts=direct["solid_amounts"] if present else [],
                     solid_affinity_decades=direct["solid_affinity_decades"] if present else [])


def test_solid_flash_refusals_leave_material_unchanged(monkeypatch: pytest.MonkeyPatch) -> None:
    request = halite_in_water(7.5)
    assert request.solids
    halite, = request.solids
    liquid, vapor = (Phase(label, kind=kind) for label, kind in zip(_LV, ("liquid", "vapor"), strict=True))
    package = capeopen.PropertyPackage(held(), phases=[liquid, vapor], solids=[halite])
    monkeypatch.setattr(capeopen, "StatePoint", None)
    for labels, first, second in (
        ((halite.name,), _TEMPERATURE, _PRESSURE),
        ((*_LV, halite.name), _TEMPERATURE, _PRESSURE),
        (("Liquid", halite.name), _PRESSURE, ("enthalpy", None, "Overall")),
    ):
        material = flash_material(package, labels, (0.8, 0.1, 0.1))
        before = material._values.copy(), material.GetPresentPhases()
        assert not package.CheckEquilibriumSpec(first, second, "Unspecified")
        with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcEquilibrium: solids require"):
            package.CalcEquilibrium(first, second, "Unspecified")
        assert (material._values, material.GetPresentPhases()) == before


def test_reacting_vapor_after_liquid_disappearance(
    reacting_mea: tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]],
) -> None:
    model, liquid, x, chemistry = reacting_mea
    package = capeopen.PropertyPackage(model, phases=[liquid, Phase("Vapor", kind="vapor")], **chemistry)
    material = flash_material(package, _LV, x)
    material.SetOverallProp("temperature", None, (393.15,))
    material.SetOverallProp("pressure", None, (2e4,))
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    point = StatePoint(model, fraction=x, temperature=393.15, pressure=2e4, **chemistry)
    assert_flash(material, point, ("Vapor",))
    assert point.result is not None and point.result.discovery is not None
    d = point.result.discovery
    assert d.final_round == len(d.rounds) - 1
    assert d.declaration_roles[-1] == "vapor-reservoir"
    assert all(r.no_descent_in_trial_set and r.parent_coordinates == point.result.coordinates for r in d.rounds[-2:])


def test_reacting_vapor_density_missing_phase_and_pv_reason(
    reacting_mea: tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]],
    package: capeopen.PropertyPackage,
) -> None:
    model, liquid, x, chemistry = reacting_mea
    vapor = Phase("Vapor", kind="vapor")
    reacting = capeopen.PropertyPackage(model, phases=[liquid, vapor], **chemistry)

    # Absent phase on a chemistry package is ECapeFailedInitialisation, not ECapeLimitedImpl.
    empty = capeopen.MaterialObject(reacting)
    reacting.SetMaterial(empty)
    with pytest.raises(capeopen.ECapeFailedInitialisation, match="^CalcSinglePhaseProp: .*not present"):
        reacting.CalcSinglePhaseProp(["density"], "Liquid")

    material = flash_material(reacting, _LV, x)
    material.SetOverallProp("temperature", None, (393.15,))
    material.SetOverallProp("pressure", None, (1e5,))
    reacting.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    direct = StatePoint(model, fraction=x, phase=(liquid, vapor), temperature=393.15, pressure=1e5, **chemistry)
    assert direct.success and direct.result is not None
    assert material.GetPresentPhases() == (_LV, (Status.Cape_AtEquilibrium,) * 2)

    properties = ["density", "enthalpy", "entropy", "heatCapacityCp", "internalEnergy", "heatCapacityCv"]
    derivatives = ["enthalpy.Dtemperature", "enthalpy.Dpressure"]
    reacting.CalcSinglePhaseProp(properties, "Vapor")
    reacting.CalcSinglePhaseProp(derivatives, "Vapor")
    v_label = next(label for label in direct.phaseLabels if direct.phase(label).stateOfAggregation == "Vapor")
    l_label = next(label for label in direct.phaseLabels if direct.phase(label).stateOfAggregation == "Liquid")
    for name in properties + derivatives:
        value, = material.GetSinglePhaseProp(name, "Vapor", "Mole")
        assert value == pytest.approx(direct.phase(v_label)[name], rel=1e-12, abs=1e-12)
    for name, expected, tolerance in (
        ("density", 30.7803, 1e-4), ("enthalpy", -233019.58, 0.01),
        ("entropy", 194.34, 0.01), ("heatCapacityCp", 37.47, 0.01),
    ):
        value, = material.GetSinglePhaseProp(name, "Vapor", "Mole")
        assert value == pytest.approx(expected, rel=0, abs=tolerance)
    for name in ("enthalpy.Dmoles", "entropy.Dmoles"):
        with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match=name):
            reacting.CalcSinglePhaseProp([name], "Vapor")

    reacting.CalcSinglePhaseProp(["density", "enthalpy"], "Liquid")
    assert material.GetSinglePhaseProp("density", "Liquid", "Mole") == pytest.approx(
        (direct.phase(l_label).density,), rel=1e-12, abs=1e-12
    )
    assert material.GetSinglePhaseProp("enthalpy", "Liquid", "Mole") == pytest.approx(
        (direct.phase(l_label).enthalpy,), rel=1e-12, abs=1e-12
    )

    material.SetPresentPhases(_LV, (Status.Cape_AtEquilibrium, Status.Cape_UnknownPhaseStatus))
    with pytest.raises(capeopen.ECapeLimitedImpl, match="^CalcSinglePhaseProp: .*Cape_AtEquilibrium"):
        reacting.CalcSinglePhaseProp(["density"], "Vapor")

    # The CAPE-OPEN volume routes require an unconfigured neutral package.
    gibbs = capeopen.PropertyPackage(
        package._model,
        phases=[Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")],
        standard_gibbs_j_per_mol=(0.0, 0.0),
    )
    flash_material(gibbs)
    volume_spec = ("volume", "Mole", "Overall")
    assert not gibbs.CheckEquilibriumSpec(_PRESSURE, volume_spec, "Unspecified")
    with pytest.raises(capeopen.ECapeLimitedImpl, match="neutral nonreacting"):
        gibbs.CalcEquilibrium(_PRESSURE, volume_spec, "Unspecified")
    assert not gibbs.CheckEquilibriumSpec(_TEMPERATURE, volume_spec, "Unspecified")
    with pytest.raises(capeopen.ECapeLimitedImpl, match="neutral nonreacting"):
        gibbs.CalcEquilibrium(_TEMPERATURE, volume_spec, "Unspecified")


def test_amount_jacobian(package: capeopen.PropertyPackage, monkeypatch: pytest.MonkeyPatch) -> None:
    x = (0.3, 0.7)
    material = liquid_material(package, 450.0, 3e6, x)

    def evaluate(n: tuple[float, ...], flags: int) -> Any:
        return package.CalcAndGetLnPhi("Liquid", 450.0, 3e6, n, flags)

    for invalid in ((0., 0.), (-1., 2.), (float("nan"), 1.)):
        with pytest.raises(capeopen.ECapeSolvingError):
            evaluate(invalid, 8)
    unit = evaluate(x, 15)
    package.CalcSinglePhaseProp(["logFugacityCoefficient.Dmoles"], "Liquid")
    assert material.GetSinglePhaseProp("logFugacityCoefficient.Dmoles", "Liquid", None) == unit[3]
    for mask in range(16):
        assert evaluate(x, mask) == tuple(v if mask & (1 << i) else None for i, v in enumerate(unit))
    for total in (1.0, 10.0):
        n = tuple(total * v for v in x)
        matrix = evaluate(n, 8)[3]
        assert matrix == pytest.approx([v / total for v in unit[3]], abs=1e-13)
        for j in range(2):
            step = total * 1e-4
            plus, minus = (evaluate(tuple(v + sign * step if k == j else v for k, v in enumerate(n)), 1)[0]
                           for sign in (1, -1))
            assert sum(n[i] * matrix[2 * i + j] for i in range(2)) == pytest.approx(0, abs=1e-13)
            for i in range(2):
                assert matrix[2 * i + j] == pytest.approx(matrix[2 * j + i], abs=1e-13)
                assert matrix[2 * i + j] == pytest.approx((plus[i] - minus[i]) / (2 * step), rel=2e-6)
    # A physical symmetric matrix cannot detect a transposed flattening.
    monkeypatch.setattr(Mixture, "log_fugacity_amount_jacobian", lambda *a, **kw: SimpleNamespace(
        jacobian=[[SimpleNamespace(action=v) for v in row] for row in ((1, 2), (3, 4))]
    ))
    assert evaluate(x, 8)[3] == (1, 2, 3, 4)


def test_pair_properties(package: capeopen.PropertyPackage) -> None:
    material = liquid_material(package, 450., 692155.28, (0.4, 0.6))
    pair = ("Vapor", "Liquid")
    names = tuple(name for name in package.GetTwoPhasePropList() if name != "surfaceTension")
    for labels in (("Vapor", "vapor"), ("Liquid", "unknown")):
        assert not package.CheckTwoPhasePropSpec("kvalue", labels)
        with pytest.raises(capeopen.ECapeInvalidArgument):
            package.CalcTwoPhaseProp(names, labels)
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        package.CalcTwoPhaseProp(names, pair)
    material.SetSinglePhaseProp("fraction", "Vapor", "Mole", (0.7, 0.3))
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        package.CalcTwoPhaseProp(names, pair)

    def calculate(t: float, p: float) -> dict[str, tuple[float, ...]]:
        for label in pair:
            material.SetSinglePhaseProp("temperature", label, None, [t])
            material.SetSinglePhaseProp("pressure", label, None, [p])
        package.CalcTwoPhaseProp(names, pair)
        return {name: material.GetTwoPhaseProp(name, pair, None) for name in names}

    center = calculate(450., 692155.28)
    assert center["kvalue"] == pytest.approx(tuple(map(exp, center["logKvalue"])))
    assert center["kvalue"] != pytest.approx((0.7 / 0.4, 0.3 / 0.6))
    package.CalcTwoPhaseProp(["KVALUE"], _LV)
    assert material.GetTwoPhaseProp("kvalue", _LV, None) == pytest.approx([1 / k for k in center["kvalue"]])
    for axis, dt, dp in (("temperature", 0.001, 0.), ("pressure", 0., 10.)):
        plus, minus = (calculate(450. + sign * dt, 692155.28 + sign * dp) for sign in (1, -1))
        for prop in ("kvalue", "logKvalue"):
            fd = [(a - b) / (2 * (dt + dp)) for a, b in zip(plus[prop], minus[prop], strict=True)]
            assert center[prop + ".D" + axis] == pytest.approx(fd, rel=1e-7, abs=1e-14)

    writes = []

    class Foreign:
        def __getattr__(self, name: str) -> Any:
            return getattr(material, name)

        def SetTwoPhaseProp(self, *args: Any) -> None:
            writes.append(args)

    package.SetMaterial(Foreign())
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        # Foreign materials cannot supply retained equilibrium evidence.
        package.CalcTwoPhaseProp(["kvalue", "surfaceTension"], pair)
    assert not writes
    package.CalcTwoPhaseProp(["kvalue"], pair)
    assert writes == [("kvalue", pair, None, minus["kvalue"])]
    material.SetSinglePhaseProp("pressure", "Liquid", None, [100.])
    material.SetSinglePhaseProp("temperature", "Liquid", None, [600.])
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="pressure chart"):
        package.CalcTwoPhaseProp(names, pair)
    assert len(writes) == 1


def test_pair_at_equilibrium(package: capeopen.PropertyPackage) -> None:
    material = flash_material(package)
    material.SetOverallProp("temperature", None, (450.,))
    material.SetOverallProp("pressure", None, (692155.28,))
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    pair = ("Vapor", "Liquid")
    package.CalcTwoPhaseProp(["kvalue"], pair)
    y, x = (material.GetTPFraction(label)[2] for label in pair)
    assert material.GetTwoPhaseProp("kvalue", pair, None) == pytest.approx(
        [a / b for a, b in zip(y, x, strict=True)], rel=1e-8
    )


def test_pure_curves(package: capeopen.PropertyPackage, benzene: Pure) -> None:
    material = capeopen.MaterialObject(package)
    props = ["vaporPressure", "liquidDensity", "liquidVolume", "heatOfVaporization"]
    pt, pb, rt, rb, vt, vb, ht, hb = material.GetTDependentProperty(props, 450., ["Toluene", "benzene"])
    assert package.GetTDependentProperty(["volumeOfLiquid"], 450., None) == (vb, vt)
    assert pt < pb and ht > hb > 0
    assert (rt * vt, rb * vb) == pytest.approx((1., 1.))
    for p, compound in ((pt, "toluene"), (pb, "benzene")):
        assert package.GetPDependentProperty(["boilingPointTemperature"], p, [compound]) == pytest.approx((450.,), abs=1e-6)
    liquid, vapor = (benzene.state(450., P=pb, phase=phase) for phase in ("liquid", "vapor"))
    assert rb == pytest.approx(liquid.molar_density, rel=1e-9)
    assert vapor.total_enthalpy is not None and liquid.total_enthalpy is not None
    assert hb == pytest.approx(vapor.total_enthalpy - liquid.total_enthalpy, rel=1e-9)
    ideal = ["idealGasHeatCapacity", "idealGasEnthalpy", "idealGasEntropy"]
    pure = capeopen.PropertyPackage(benzene, phases=[])
    assert pure.GetTDependentProperty(ideal, 450., None) == pytest.approx((126.323747, 98808.0969, 311.709311), rel=1e-8)
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as missing:
        package.GetTDependentProperty(["vaporPressure", *ideal], 450., None)
    assert missing.value.propVals == (pb, pt) + (None,) * 6
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as above:
        package.GetTDependentProperty(["vaporPressure"], 580., None)
    slots = above.value.propVals
    assert slots is not None and slots[0] is None and isinstance(slots[1], float) and slots[1] > 0
    raw = package._model.parameters
    nodoc = capeopen.PropertyPackage(Mixture(Parameters(raw._native, raw.component_ids, raw.site_ids)), phases=[])
    for method, name, value in (
        (nodoc.GetTDependentProperty, "vaporPressure", 450.),
        (nodoc.GetPDependentProperty, "boilingPointTemperature", 1e5),
    ):
        with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as unavailable:
            method([name], value, None)
        assert unavailable.value.propVals == (None, None)
    for method, name in ((package.GetTDependentProperty, "vaporPressure"), (package.GetPDependentProperty, "boilingPointTemperature")):
        for value in (0., -1., float("nan"), float("inf")):
            with pytest.raises(capeopen.ECapeInvalidArgument):
                method([name], value, None)
        with pytest.raises(capeopen.ECapeInvalidArgument):
            method(None, 450., None)
        with pytest.raises(capeopen.ECapeInvalidArgument):
            method([name], 450., ["unknown"])
        with pytest.raises(capeopen.ECapeLimitedImpl):
            method(["unsupported"], 450., None)


def test_mass_and_partial_molar_properties(benzene: Pure, package: capeopen.PropertyPackage) -> None:
    x = (0.3, 0.7)
    material = liquid_material(package, 450., 3e6, x)
    mass = sum(v * m for v, m in zip(x, package._model.parameters.molar_masses, strict=True))
    package.CalcSinglePhaseProp(["density"], "Liquid")
    rho, = material.GetSinglePhaseProp("density", "Liquid", "Mole")
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        package.CalcSinglePhaseProp(["density.Mass", "enthalpy.Mass"], "Liquid")
    assert material.GetSinglePhaseProp("density", "Liquid", "Mole") == (rho,)
    package.CalcSinglePhaseProp(["density.Mass", "volume.Mass"], "Liquid")
    assert material.GetSinglePhaseProp("density", "Liquid", "Mass") == pytest.approx((rho * mass,))
    assert material.GetSinglePhaseProp("volume", "Liquid", "Mass") == pytest.approx((1 / (rho * mass),))
    phase = Phase("Liquid", kind="liquid")
    pure = capeopen.PropertyPackage(benzene, phases=[phase])
    material = liquid_material(pure, 450., 3e6, (1.,))
    point = StatePoint(benzene, phase=phase, temperature=450., pressure=3e6, fraction=(1.,))
    props = [p for p in pure.GetSinglePhasePropList() if ".Mass" in p]
    assert {"enthalpy.Mass", "density.Mass.Dpressure", "heatCapacityCv.Mass.Dtemperature"} <= set(props)
    assert all(pure.CheckSinglePhasePropSpec(p, "liquid") for p in props)
    pure.CalcSinglePhaseProp(props, "Liquid")
    for prop in props:
        base, _, axis = prop.partition(".Mass")
        expected = point[base + axis] / point["molecularWeight"] if base != "density" else (
            -point["volume" + axis] * point["density"]**2 if axis else point["density"]
        ) * point["molecularWeight"]
        assert material.GetSinglePhaseProp(base + axis, "Liquid", "Mass") == pytest.approx((expected,), rel=1e-12)
    for name in ("internalEnergy", "heatCapacityCp", "heatCapacityCv"):
        pure.CalcSinglePhaseProp([name + ".Dmoles"], "Liquid")
        assert material.GetSinglePhaseProp(name + ".Dmoles", "Liquid", "Mole") == pytest.approx((point[name],))
    assert pure.CalcAndGetLnPhi("Liquid", 450., 3e6, (3.,), 8)[3] == pytest.approx((0.,), abs=1e-13)


@pytest.mark.parametrize("x", [(1.,), (.4, .6)])
@pytest.mark.parametrize("prop,field", [("viscosity", "viscosity"), ("thermalConductivity", "thermal_conductivity")])
def test_transport(x: tuple[float, ...], prop: str, field: str, evidence: Any) -> None:
    from tests.eos.test_transport import declared

    params = Parameters.from_mapping(declared(), components=[f"c{i}" for i in range(len(x))])
    model = Pure(params) if len(x) == 1 else Mixture(params)
    package = capeopen.PropertyPackage(model, phases=[Phase("Vapor", kind="vapor")])
    material = capeopen.MaterialObject(package)
    package.SetMaterial(material)
    t, p = 320., 1e6
    for key, basis, values in (("temperature", None, (t,)), ("pressure", None, (p,)), ("fraction", "Mole", x)):
        material.SetSinglePhaseProp(key, "Vapor", basis, values)
    names = [prop + suffix for suffix in ("", ".Dtemperature", ".Dpressure", ".Dmoles")]
    for name in names:
        assert name in package.GetSinglePhasePropList() and package.CheckSinglePhasePropSpec(name, "Vapor")
    package.CalcSinglePhaseProp(names, "Vapor")
    value, dt, dp, dn = [material.GetSinglePhaseProp(name, "Vapor", None) for name in names]

    def native(args: list[float]) -> float:
        amounts = args[2:]
        state = model.state(args[0], P=args[1], phase="vapor", x=[a/sum(amounts) for a in amounts])
        return float(getattr(state, field))

    assert value == (native([t, p, *x]),)
    for i, (exact, h) in enumerate(zip((*dt, *dp, *dn), (.001, 10., *([1e-5]*len(x))), strict=True)):
        plus, minus = [t, p, *x], [t, p, *x]
        plus[i] += h
        minus[i] -= h
        centered = (native(plus) - native(minus))/(2*h)
        evidence.compare(f"{prop}-{len(x)}-{i}", exact, centered, relative=abs(centered/exact-1) if exact else None)
        assert exact == pytest.approx(centered, rel=1e-6, abs=0.)
    residual = sum(a*b for a, b in zip(x, dn, strict=True))
    evidence.observe(f"{prop}-{len(x)}-Euler", residual=residual)
    assert abs(residual) <= 1e-13 * value[0]


def test_transport_refusals(package: capeopen.PropertyPackage, reacting_mea: tuple[Mixture, Phase, tuple[float, ...], dict[str, Any]]) -> None:
    liquid_material(package, 450., 3e6, (.5, .5))
    model, liquid, x, chemistry = reacting_mea
    props = ("viscosity", "thermalConductivity")
    unsupported = [prop + suffix for prop in props for suffix in (".DmolFraction", ".Mass")]
    for name in (*unsupported, "diffusionCoefficient", "electricalConductivity"):
        assert name not in package.GetSinglePhasePropList() and not package.CheckSinglePhasePropSpec(name, "Liquid")
        with pytest.raises(capeopen.ECapeLimitedImpl):
            package.CalcSinglePhaseProp([name], "Liquid")
    for prop in props:
        for suffix in ("", ".Dmoles"):
            with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
                package.CalcSinglePhaseProp([prop + suffix], "Liquid")
    for options in ({}, chemistry):
        charged = capeopen.PropertyPackage(model, phases=[liquid, Phase("Vapor", kind="vapor")], **options)
        material = liquid_material(charged, 298.15, 1e5, x)
        for prop in props:
            with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
                charged.CalcSinglePhaseProp([prop], "Liquid")
        material.SetPresentPhases(_LV, [Status.Cape_AtEquilibrium]*2)
        with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
            charged.CalcTwoPhaseProp(["surfaceTension"], _LV)


@pytest.mark.parametrize("case", ["pure", "binary", "lle"])
def test_surface_tension(case: str, evidence: Any) -> None:
    from epcsaft.interfacial import planar_interface
    from tests.eos.test_interfacial import DECANE, PURE, influence
    from tests.eos.test_transport import document

    phases = [Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")]
    model: Mixture
    x: tuple[float, ...]
    if case == "lle":
        doc = json.loads(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7).read_text())
        model = Mixture(influence(doc, ("water", "isobutanol"), [1e-20]*2, .5))
        phases = [Phase("A", kind="liquid", composition_guess=(.999, .001)),
                  Phase("B", kind="liquid", composition_guess=(.3, .7))]
        t, x = 293.15, (.6, .4)
    elif case == "pure":
        _, spec, c, t, _, _ = PURE[0]
        model = Pure(influence(document([spec]), ("c0",), [c], None))
        x = (1.,)
    else:
        doc = document([(1., 3.7039, 150.03, 16.04), DECANE])
        doc["pairs"][0]["coefficients"][0]["value"]["magnitude"] = .021
        model = Mixture(influence(doc, ("c0", "c1"), [.1917554e-19, 9.3629705e-19], 0.))
        t, x = 310.93, (.1, .9)
    package = capeopen.PropertyPackage(model, phases=phases)
    pair = (phases[0].name, phases[1].name)
    material = flash_material(package, pair, x)
    material.SetOverallProp("temperature", None, [t])
    if case == "lle":
        material.SetOverallProp("pressure", None, [1e5])
        point = StatePoint(model, temperature=t, pressure=1e5, fraction=x, phase=eq.Discover(trials=tuple(phases)))
    else:
        material.SetSinglePhaseProp("phaseFraction", "Vapor", "Mole", [0.])
        point = StatePoint(model, temperature=t, fraction=x, phaseFraction=0.)
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE if case == "lle" else _QUALITY, "Unspecified")
    assert point.result is not None
    expected = planar_interface(model, point.result, compiled=point._compiled, phases=(0, 1), profile=False).sigma
    assert "surfaceTension" in package.GetTwoPhasePropList()
    assert package.CheckTwoPhasePropSpec("surfaceTension", pair)
    for labels in (pair, pair[::-1]):
        package.CalcTwoPhaseProp(["kvalue", "surfaceTension"], labels)
        assert len(material.GetTwoPhaseProp("kvalue", labels, None)) == len(x)
        sigma, = material.GetTwoPhaseProp("surfaceTension", labels, None)
        evidence.compare(f"{case}-{labels[0]}", sigma, expected, difference=sigma-expected)
        assert sigma == pytest.approx(expected, rel=1e-10, abs=0.)
    material.SetSinglePhaseProp("temperature", pair[0], None, [t+1.])
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable):
        material.GetTwoPhaseProp("surfaceTension", pair, None)


def test_surface_tension_requires_solved_endpoints(package: capeopen.PropertyPackage, monkeypatch: pytest.MonkeyPatch) -> None:
    original = flash_material(package)
    equilibrium = [Status.Cape_AtEquilibrium]*2
    original.SetPresentPhases(_LV, equilibrium)
    for suffix in (".Dtemperature", ".Dpressure", ".Dmoles", ".DmolFraction"):
        name = "surfaceTension" + suffix
        assert not package.CheckTwoPhasePropSpec(name, _LV)
        with pytest.raises(capeopen.ECapeLimitedImpl):
            package.CalcTwoPhaseProp([name], _LV)
    original.SetOverallProp("temperature", None, [450.])
    original.SetOverallProp("pressure", None, [692155.28])
    package.CalcEquilibrium(_TEMPERATURE, _PRESSURE, "Unspecified")
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable, match="missing component influence"):
        package.CalcTwoPhaseProp(["surfaceTension"], _LV)

    def unresolved(*args: Any, **kwargs: Any) -> None:
        raise ValueError("planar interface: Unresolved(mesh)")

    with monkeypatch.context() as patch:
        patch.setattr(capeopen, "_planar_interface", unresolved)
        with pytest.raises(capeopen.ECapeSolvingError, match="Unresolved"):
            package.CalcTwoPhaseProp(["surfaceTension"], _LV)

    def stale(material: capeopen.MaterialObject) -> None:
        package.SetMaterial(material)
        with pytest.raises(capeopen.ECapeFailedInitialisation):
            package.CalcTwoPhaseProp(["surfaceTension"], _LV)

    manual = original.CreateMaterial()
    for label in _LV:
        t, p, x = original.GetTPFraction(label)
        manual.SetSinglePhaseProp("temperature", label, None, [t])
        manual.SetSinglePhaseProp("pressure", label, None, [p])
        manual.SetSinglePhaseProp("fraction", label, "Mole", x)
    manual.SetPresentPhases(_LV, equilibrium)
    stale(manual)
    for name, basis, values in (("temperature", None, [451.]), ("pressure", None, [7e5]), ("fraction", "Mole", [.2, .8])):
        copy = original.CreateMaterial()
        copy.CopyFromMaterial(original)
        copy.SetSinglePhaseProp(name, "Liquid", basis, values)
        # Restoring the original numbers and status must not reconstruct evidence.
        copy.SetSinglePhaseProp(name, "Liquid", basis, original.GetSinglePhaseProp(name, "Liquid", basis))
        copy.SetPresentPhases(_LV, equilibrium)
        stale(copy)
    for labels in (_LV, ("Liquid",)):
        copy = original.CreateMaterial()
        copy.CopyFromMaterial(original)
        copy.SetPresentPhases(labels, [Status.Cape_Estimates]*len(labels))
        copy.SetPresentPhases(_LV, equilibrium)
        stale(copy)
    other = capeopen.PropertyPackage(package._model, phases=list(package._phases.values()))
    foreign = capeopen.MaterialObject(other)
    foreign.CopyFromMaterial(original)
    stale(foreign)
    other.SetMaterial(foreign)
    with pytest.raises(capeopen.ECapeFailedInitialisation):
        other.CalcTwoPhaseProp(["surfaceTension"], _LV)
    # A material subclass can change what it reports without calling its setters.
    read = original.GetTPFraction
    monkeypatch.setattr(original, "GetTPFraction", lambda label: (455., *read(label)[1:]))
    stale(original)
    original.ClearAllProps()
    stale(original)
