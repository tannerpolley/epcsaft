import json
from collections.abc import Iterator
from pathlib import Path

import pytest

from epcsaft import Mixture, Parameters, capeopen, find_packets
from epcsaft.equilibrium import Phase
from tests.packets import parameters_json


def test_package_reads_identifiers_only_from_the_supplying_packet(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    packet = "feos-gross-sadowski-2002"
    root = tmp_path / "packets"
    document = json.loads(parameters_json(packet, 1).read_text(encoding="utf-8"))
    water = next(row for row in document["components"] if row["component_id"] == "water")
    methanol = next(row for row in document["components"] if row["component_id"] == "methanol")
    methanol["identifier"].pop("cas")
    older = root / packet / "1" / "parameters" / "parameters.json"
    supplying = root / packet / "2" / "parameters" / "parameters.json"
    smiles = water["identifier"].pop("smiles")
    older.parent.mkdir(parents=True)
    older.write_text(json.dumps(document), encoding="utf-8")
    water["identifier"]["smiles"] = smiles
    supplying.parent.mkdir(parents=True)
    supplying.write_text(json.dumps(document), encoding="utf-8")

    selection = f"{packet}/2"
    components = ("water", "methanol")
    rows = [
        next(row for row in find_packets(component, root)
             if row.packet == selection and row.component_id == component)
        for component in components
    ]
    expected = tuple((row.cas, row.formula, row.iupac_name, row.smiles) for row in rows)
    assert expected == (("7732-18-5", "H2O", "oxidane", "O"), (None, "CH4O", "methanol", "CO"))

    model = Mixture(Parameters.from_packets(root, [(selection, components)], k_ij={components: 0.0}))
    phase = Phase("Liquid", kind="liquid")
    older.write_text("invalid JSON", encoding="utf-8")
    original_glob = Path.glob

    def supplying_glob(path: Path, pattern: str) -> Iterator[Path]:
        if path.is_relative_to(root):
            assert path.is_relative_to(supplying.parent), f"scanned {path}"
        return original_glob(path, pattern)

    monkeypatch.setattr(Path, "glob", supplying_glob)
    package = capeopen.PropertyPackage(model, phases=[phase])
    properties = ["casRegistryNumber", "chemicalFormula", "iupacName", "SMILESformula"]
    assert package.GetCompoundConstant(properties, ["water"]) == expected[0]
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as unavailable:
        package.GetCompoundConstant(properties, ["methanol"])
    assert unavailable.value.propVals == expected[1]

    supplying.unlink()
    package = capeopen.PropertyPackage(model, phases=[phase])
    with pytest.raises(capeopen.ECapeThrmPropertyNotAvailable) as unavailable:
        package.GetCompoundConstant(properties, ["water"])
    assert unavailable.value.propVals == (None, None, None, None)
