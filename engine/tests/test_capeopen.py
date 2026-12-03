"""CAPE-OPEN material semantics and compound constants for issue #362."""

import json
from pathlib import Path
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K, Mixture, Parameters, capeopen, find_packets
from epcsaft.capeopen import CapePhaseStatus as Status
from epcsaft.equilibrium import Phase
from tests.native_inputs import mea_cp
from tests.packets import PACKETS


@pytest.fixture
def package() -> capeopen.PropertyPackage:
    params = Parameters.from_packets(
        PACKETS,
        [("feos-gross-sadowski-2001/1", ["benzene", "toluene"])],
        k_ij={("benzene", "toluene"): 0.0},
    )
    return capeopen.PropertyPackage(
        Mixture(params), phases=[Phase("Liquid", kind="liquid"), Phase("Vapor", kind="vapor")]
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
    assert package.GetTDependentPropList() is package.GetPDependentPropList() is None
    with pytest.raises(capeopen.ECapeNoImpl, match="^GetTDependentProperty:"):
        package.GetTDependentProperty(["vaporPressure"], 300.0, None)
    with pytest.raises(capeopen.ECapeNoImpl, match="^GetPDependentProperty:"):
        package.GetPDependentProperty(["boilingPointTemperature"], 1e5, None)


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
