"""Acceptance cases for chemical identifier lookup in the parameter packets."""

import json
from pathlib import Path

import pytest

import epcsaft
from epcsaft.packet_lookup import PacketMatches
from epcsaft import packet_lookup

ROOT = Path(__file__).resolve().parents[2] / "data" / "packets"
WATER_KEY = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
MEA_KEY = "HZAXFHJVJLSVMW-UHFFFAOYSA-N"
SODIUM_KEY = "FKNQFGJONOIPTF-UHFFFAOYSA-N"

WATER = {
    ("ascani-2022-case-study-2-electrolyte-lle/2", "water", False),
    ("ascani-2022-case-study-2-electrolyte-lle/3", "water", True),
    ("feos-gross-sadowski-2002/1", "water", True),
    ("feos-gross-sadowski-2002-binary/1", "water", True),
    ("figiel-2025-aqueous-iodides/2", "water", False),
    ("figiel-2025-aqueous-iodides/3", "water", True),
    ("figiel-2025-chloride-activity-refit/1", "water", True),
    ("figiel-2025-chloride-activity-refit/2", "water", True),
    ("figiel-2025-chloride-mixture-refit/1", "water", True),
    ("figiel-2025-chloride-mixture-refit/2", "water", True),
    ("figiel-2025-chloride-mixture-refit/3", "water", True),
    ("figiel-2025-chloride-mixture-refit/4", "water", True),
    ("figiel-2025-reference-electrolytes/2", "water", False),
    ("figiel-2025-reference-electrolytes/3", "water", True),
    ("figiel-2025-reference-electrolytes/4", "water", True),
    ("figiel-2025-validation-parameters/2", "water", False),
    ("figiel-2025-validation-parameters/3", "water", True),
    ("figiel-yu-held-2025/2", "water", False),
    ("figiel-yu-held-2025/3", "water", True),
    ("figiel-yu-held-2025/4", "water", True),
    ("held-2014-chloride-activity-refit/1", "water", True),
    ("held-2014-chloride-activity-refit/2", "water", True),
    ("held-2014-chloride-mixture-refit/1", "water", True),
    ("held-2014-nacl-temperature-refit/1", "water", True),
    ("held-2014-strategy2/1", "water", True),
    ("held-2014-strategy2/2", "water", True),
    ("held-cameretti-sadowski-2008/2", "water", False),
    ("held-cameretti-sadowski-2008/3", "water", True),
    ("held-cameretti-sadowski-2008/4", "water", True),
    ("iron-iii-chloride-fixed-geometry/1", "water", False),
    ("khudaida-2026-figure-2-electrolyte-lle/5", "water", False),
    ("khudaida-2026-figure-2-electrolyte-lle/6", "water", True),
    ("khudaida-2026-figure-2-electrolyte-lle/7", "water", True),
    ("mea-co2-h2o-nine-species-estimation/1", "water", False),
    ("mea-co2-h2o-nine-species-estimation/2", "water", False),
    ("mea-co2-h2o-nine-species-estimation/3", "water", True),
    ("mea-co2-h2o-nine-species-estimation/4", "water", True),
    ("mea-co2-h2o-nine-species-estimation/5", "water", True),
    ("nasrifar-2010-mdea/1", "water", True),
    ("pahlavanzadeh-2013-mdea/1", "water_2B", True),
    ("pahlavanzadeh-2013-mdea/1", "water_4C", True),
    ("sodium-acetate-butanol-reacting-lle/1", "water", True),
}
MEA = {
    ("mea-co2-h2o-nine-species-estimation/1", "monoethanolamine", False),
    ("mea-co2-h2o-nine-species-estimation/2", "monoethanolamine", False),
    ("mea-co2-h2o-nine-species-estimation/3", "monoethanolamine", True),
    ("mea-co2-h2o-nine-species-estimation/4", "monoethanolamine", True),
    ("mea-co2-h2o-nine-species-estimation/5", "monoethanolamine", True),
}
SODIUM = {
    ("ascani-2022-case-study-2-electrolyte-lle/2", False, "parameters.json"),
    ("ascani-2022-case-study-2-electrolyte-lle/3", True, "parameters.json"),
    ("figiel-2025-aqueous-iodides/2", False, "parameters.json"),
    ("figiel-2025-aqueous-iodides/3", True, "parameters.json"),
    ("figiel-2025-chloride-activity-refit/1", True, "parameters.json"),
    ("figiel-2025-chloride-activity-refit/2", True, "parameters.json"),
    ("figiel-2025-chloride-mixture-refit/1", True, "parameters.json"),
    ("figiel-2025-chloride-mixture-refit/2", True, "parameters.json"),
    ("figiel-2025-chloride-mixture-refit/3", True, "parameters.json"),
    ("figiel-2025-chloride-mixture-refit/4", True, "parameters.json"),
    ("figiel-2025-reference-electrolytes/2", False, "parameters.json"),
    ("figiel-2025-reference-electrolytes/3", True, "parameters.json"),
    ("figiel-2025-reference-electrolytes/4", True, "parameters.json"),
    ("figiel-2025-validation-parameters/2", False, "parameters.json"),
    ("figiel-2025-validation-parameters/3", True, "parameters.json"),
    ("figiel-yu-held-2025/2", False, "parameters.json"),
    ("figiel-yu-held-2025/3", True, "parameters.json"),
    ("figiel-yu-held-2025/4", True, "parameters.json"),
    ("held-2012-alcohols/1", False, "ethanol.json"),
    ("held-2012-alcohols/1", False, "methanol.json"),
    ("held-2014-chloride-activity-refit/1", True, "parameters.json"),
    ("held-2014-chloride-activity-refit/2", True, "parameters.json"),
    ("held-2014-chloride-mixture-refit/1", True, "parameters.json"),
    ("held-2014-nacl-temperature-refit/1", True, "parameters.json"),
    ("held-2014-strategy2/1", True, "parameters.json"),
    ("held-2014-strategy2/2", True, "parameters.json"),
    ("held-cameretti-sadowski-2008/2", False, "parameters.json"),
    ("held-cameretti-sadowski-2008/3", True, "parameters.json"),
    ("held-cameretti-sadowski-2008/4", True, "parameters.json"),
    ("iron-iii-chloride-fixed-geometry/1", False, "parameters.json"),
    ("khudaida-2026-figure-2-electrolyte-lle/5", False, "parameters.json"),
    ("khudaida-2026-figure-2-electrolyte-lle/6", True, "parameters.json"),
    ("khudaida-2026-figure-2-electrolyte-lle/7", True, "parameters.json"),
    ("sodium-acetate-butanol-reacting-lle/1", True, "parameters.json"),
}
HYDRONIUM = {
    ("figiel-2025-chloride-mixture-refit/3", "hydronium-cation", True),
    ("figiel-2025-chloride-mixture-refit/4", "hydronium-cation", True),
    ("held-cameretti-sadowski-2008/2", "hydronium-cation", False),
    ("held-cameretti-sadowski-2008/3", "hydronium-cation", True),
    ("held-cameretti-sadowski-2008/4", "hydronium-cation", True),
    ("iron-iii-chloride-fixed-geometry/1", "hydronium-cation", False),
    ("mea-co2-h2o-nine-species-estimation/1", "hydronium-cation", False),
    ("mea-co2-h2o-nine-species-estimation/2", "hydronium-cation", False),
    ("mea-co2-h2o-nine-species-estimation/3", "hydronium-cation", True),
    ("mea-co2-h2o-nine-species-estimation/4", "hydronium-cation", True),
    ("mea-co2-h2o-nine-species-estimation/5", "hydronium-cation", True),
}
CALCIUM = {
    ("figiel-2025-chloride-activity-refit/2", "calcium-cation", True),
    ("figiel-2025-chloride-mixture-refit/1", "calcium-cation", True),
    ("figiel-2025-chloride-mixture-refit/2", "calcium-cation", True),
    ("figiel-2025-chloride-mixture-refit/3", "calcium-cation", True),
    ("figiel-2025-chloride-mixture-refit/4", "calcium-cation", True),
    ("held-2014-chloride-activity-refit/1", "calcium-cation", True),
    ("held-2014-chloride-activity-refit/2", "calcium-cation", True),
    ("held-2014-chloride-mixture-refit/1", "calcium-cation", True),
    ("held-2014-nacl-temperature-refit/1", "calcium-cation", True),
    ("held-2014-strategy2/1", "calcium-cation", True),
    ("held-2014-strategy2/2", "calcium-cation", True),
    ("held-cameretti-sadowski-2008/2", "calcium-cation", False),
    ("held-cameretti-sadowski-2008/3", "calcium-cation", True),
    ("held-cameretti-sadowski-2008/4", "calcium-cation", True),
    ("iron-iii-chloride-fixed-geometry/1", "calcium-cation", False),
}
SULFATE = {
    ("figiel-yu-held-2025/2", "sulfate-anion", False),
    ("figiel-yu-held-2025/3", "sulfate-anion", True),
    ("figiel-yu-held-2025/4", "sulfate-anion", True),
    ("held-cameretti-sadowski-2008/2", "sulfate-anion", False),
    ("held-cameretti-sadowski-2008/3", "sulfate-anion", True),
    ("held-cameretti-sadowski-2008/4", "sulfate-anion", True),
}
ESPER_PRESENT = (ROOT / "feos-esper-2023/1/parameters/parameters.json").is_file()
REHNER_PRESENT = (ROOT / "feos-rehner-2023/1/parameters/parameters.json").is_file()


def test_literal_smiles() -> None:
    matches = epcsaft.find_packets(" CCO ", root=ROOT)
    assert ("feos-gross-sadowski-2002/1", "ethanol", True) in {
        (row.packet, row.component_id, row.loadable) for row in matches
    }
    assert not any(row.component_id == "ethanol" for row in epcsaft.find_packets("OCC", root=ROOT))
    assert [row.component_id for row in epcsaft.find_packets("C=C")] == ["ethylene"]
    assert not epcsaft.find_packets("c=c")
    assert not epcsaft.find_packets("C = C")


def test_canonical_smiles() -> None:
    pytest.importorskip("rdkit")
    matches = epcsaft.find_packets("OCC", structure=True)
    assert [(row.packet, row.component_id, row.loadable) for row in matches] == [
        ("feos-gross-sadowski-2002/1", "ethanol", True),
    ]
    assert [row.component_id for row in epcsaft.find_packets("COC", structure=True)] == ["dimethyl ether"]
    assert not epcsaft.find_packets("[13CH3]CO", structure=True)
    assert not epcsaft.find_packets("CCO.[Na+]", structure=True)
    for query in ("", "C1CC", "OCC ethanol", "C(C)(C)(C)(C)C"):
        with pytest.raises(ValueError, match="Invalid SMILES"):
            epcsaft.find_packets(query, structure=True)


def test_structure_stereo_and_malformed_supplier_record(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    document_path = tmp_path / "example/1/parameters/parameters.json"
    document_path.parent.mkdir(parents=True)
    document_path.write_text(json.dumps({
        "schema": "epcsaft.parameters",
        "components": [
            {"component_id": name, "identifier": {"smiles": smiles}}
            for name, smiles in (
                ("invalid", "C1"),
                ("first-enantiomer", "F[C@](Cl)(Br)I"),
                ("second-enantiomer", "F[C@@](Cl)(Br)I"),
            )
        ],
    }), encoding="utf-8")
    found = epcsaft.find_packets("Cl[C@@](F)(Br)I", root=tmp_path, structure=True)
    assert [row.component_id for row in found] == ["first-enantiomer"]


def test_structure_extra_is_optional(monkeypatch: pytest.MonkeyPatch) -> None:
    def missing_rdkit(name: str) -> None:
        raise ModuleNotFoundError(name)

    monkeypatch.setattr(packet_lookup, "import_module", missing_rdkit)
    assert epcsaft.find_packets("CCO")
    with pytest.raises(ImportError, match=r"epcsaft\[structure\]"):
        epcsaft.find_packets("OCC", structure=True)


def _assert_matches(
    found: PacketMatches, expected: set[tuple[str, str, bool]], restored_id: str | None = None
) -> None:
    expected = expected.copy()
    if restored_id is not None:
        for packet in ("feos-esper-2023/1", "feos-rehner-2023/1"):
            if (ROOT / packet / "parameters" / "parameters.json").is_file():
                expected.add((packet, restored_id, True))
    assert len(found) == len(expected)
    assert {(row.packet, row.component_id, row.loadable) for row in found} == expected
    assert [row.document for row in found] == sorted(
        (row.document for row in found), key=lambda path: (path.parts[0], int(path.parts[1]), path)
    )


@pytest.mark.parametrize("query", ["water", "H2O", "7732-18-5", WATER_KEY])
def test_water(query: str) -> None:
    found = epcsaft.find_packets(query, ROOT)
    _assert_matches(found, WATER, "water")
    assert {(row.formula, row.cas, row.inchikey, row.iupac_name) for row in found} == {
        ("H2O", "7732-18-5", WATER_KEY, "oxidane")
    }


@pytest.mark.parametrize("query", ["monoethanolamine", " MEA ", "ethanolamine", "2-aminoethanol", "141-43-5", MEA_KEY])
def test_monoethanolamine(query: str) -> None:
    found = epcsaft.find_packets(query, ROOT)
    _assert_matches(found, MEA, "monoethanolamine")
    assert {(row.formula, row.cas, row.inchikey, row.charge) for row in found} == {("C2H7NO", "141-43-5", MEA_KEY, 0)}


@pytest.mark.parametrize("query", ["unobtainium", "watr", "NaCl", "7647-14-5", "Na", "Co", "nA+", WATER_KEY[:14]])
def test_unknown_identifier(query: str) -> None:
    found = epcsaft.find_packets(query, ROOT)
    assert len(found) == 0
    assert repr(query) in found.message
    assert str(ROOT) in found.message
    assert "Matching is exact" in found.message
    assert "electrolytes are stored as their ions" in found.message
    if query == "watr":
        assert "Closest identifiers: water" in found.message


@pytest.mark.parametrize("query", ["Na+", "sodium-cation", "17341-25-2", SODIUM_KEY])
def test_sodium_cation(query: str) -> None:
    found = epcsaft.find_packets(query, ROOT)
    assert len(found) == len(SODIUM)
    assert {(row.packet, row.loadable, row.document.name) for row in found} == SODIUM
    assert {(row.component_id, row.formula, row.cas, row.inchikey, row.charge, row.packet_charge) for row in found} == {
        ("sodium-cation", "Na", "17341-25-2", SODIUM_KEY, 1, 1)
    }


def test_hydronium_inchikey() -> None:
    _assert_matches(epcsaft.find_packets("XLYOFNOQVPJJNP-UHFFFAOYSA-O", ROOT), HYDRONIUM)


@pytest.mark.parametrize("query", ["Ca2+", "Ca+2"])
def test_calcium_formula(query: str) -> None:
    _assert_matches(epcsaft.find_packets(query, ROOT), CALCIUM)


def test_sulfate_formula() -> None:
    for query in ("SO4^2-", "SO42-", "SO4-2"):
        _assert_matches(epcsaft.find_packets(query, ROOT), SULFATE)


def test_water_component_selection() -> None:
    _assert_matches(
        epcsaft.find_packets("water_2B", ROOT),
        {("pahlavanzadeh-2013-mdea/1", "water_2B", True)},
    )


def test_held_2008_water_sources() -> None:
    row = next(row for row in epcsaft.find_packets("Water", ROOT) if row.packet == "held-cameretti-sadowski-2008/4")
    dois = {doi for _, doi in row.sources}
    assert "10.1016/j.fluid.2008.06.010" in dois
    assert "10.1016/j.cherd.2014.05.017" not in dois
    assert row.intended_use == "Held 2008 water and 29 ions, fully dissociated aqueous electrolytes at 298.15 K and 1 bar."
    assert (row.charge, row.packet_charge, row.loadable, row.load_refusal) == (0, 0, True, None)


def test_mea_water_pair_source() -> None:
    row = next(row for row in epcsaft.find_packets("MEA", ROOT) if row.packet == "mea-co2-h2o-nine-species-estimation/2")
    assert ("Project-authored ePC-SAFT parameter fit result.", None) in row.sources


def test_khudaida_ethanol_association_source() -> None:
    row = next(row for row in epcsaft.find_packets("ethanol", ROOT) if row.packet == "khudaida-2026-figure-2-electrolyte-lle/6")
    assert "10.1021/ie010954d" in {doi for _, doi in row.sources}


@pytest.mark.skipif(not ESPER_PRESENT, reason="Esper packet is not restored")
def test_esper_species_charge() -> None:
    (row,) = epcsaft.find_packets("(z)-1-chloro-2,3,3,3-tetrafluoropropene", ROOT)
    assert row.packet == "feos-esper-2023/1"
    assert (row.charge, row.packet_charge) == (None, 0)


def test_esper_rehner_identifier_message() -> None:
    found = epcsaft.find_packets("unobtainium", ROOT)
    assert not found
    assert ("searchable by name, CAS number or InChI string" in found.message) == (ESPER_PRESENT or REHNER_PRESENT)


def test_historical_load_refusal() -> None:
    row = next(row for row in epcsaft.find_packets("propane", ROOT) if row.packet == "gross-2001-propane/2")
    assert (row.charge, row.packet_charge, row.loadable) == (0, None, False)
    with pytest.raises(epcsaft.ParameterError) as refused:
        epcsaft.Parameters.from_packets(ROOT, [("gross-2001-propane/2", ["propane"])])
    assert row.load_refusal == str(refused.value) == "missing component/propane/charge_number"
