"""Acceptance cases for chemical identifier lookup in the parameter packets."""

import json
from importlib import resources
from pathlib import Path
from shutil import copytree

import pytest

import epcsaft
from epcsaft import packet_lookup
from epcsaft.packet_lookup import PacketMatches
from tests.packets import omitted_packet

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
    ("figiel-2025-chloride-mixture-refit/5", "water", True),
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
    ("figiel-2025-chloride-mixture-refit/5", True, "parameters.json"),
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
SODIUM_ROWS = {(packet, "sodium-cation", loadable) for packet, loadable, _ in SODIUM}
HYDRONIUM = {
    ("figiel-2025-chloride-mixture-refit/3", "hydronium-cation", True),
    ("figiel-2025-chloride-mixture-refit/4", "hydronium-cation", True),
    ("figiel-2025-chloride-mixture-refit/5", "hydronium-cation", True),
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
    ("figiel-2025-chloride-mixture-refit/5", "calcium-cation", True),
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


# Include both loadable and refused records, plus the alternate water component IDs.
LOOKUP_PACKETS = (
    "feos-gross-sadowski-2002/1",
    "held-cameretti-sadowski-2008/2",
    "held-cameretti-sadowski-2008/4",
    "mea-co2-h2o-nine-species-estimation/3",
    "pahlavanzadeh-2013-mdea/1",
)


@pytest.fixture(scope="module")
def lookup_root(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("packet-lookup") / "packets"
    for packet in LOOKUP_PACKETS:
        copytree(ROOT / packet, root / packet)

    index = json.loads((ROOT.parent / "packet-index.json").read_text(encoding="utf-8"))
    components = {
        "water", "monoethanolamine", "sodium-cation", "hydronium-cation",
        "calcium-cation", "sulfate-anion", "cobalt-cation", "ethanol",
    }
    packet_ids = dict.fromkeys(version.split("/")[0] for version in LOOKUP_PACKETS)
    subset = {
        "packets": {packet: index["packets"][packet] for packet in packet_ids},
        "species": [row for row in index["species"] if components.intersection(row["component_ids"])],
    }
    (root.parent / "packet-index.json").write_text(json.dumps(subset), encoding="utf-8")
    return root


@pytest.fixture(scope="module")
def water_matches() -> PacketMatches:
    return epcsaft.find_packets("water", ROOT)


@pytest.fixture(scope="module")
def mea_matches() -> PacketMatches:
    return epcsaft.find_packets("monoethanolamine", ROOT)


@pytest.fixture(scope="module")
def unobtainium_matches() -> PacketMatches:
    return epcsaft.find_packets("unobtainium", ROOT)


def test_literal_smiles(lookup_root: Path) -> None:
    matches = epcsaft.find_packets(" CCO ", root=lookup_root)
    assert ("feos-gross-sadowski-2002/1", "ethanol", True) in {
        (row.packet, row.component_id, row.loadable) for row in matches
    }
    assert not any(row.component_id == "ethanol" for row in epcsaft.find_packets("OCC", ROOT))
    assert {(r.packet, r.component_id) for r in epcsaft.find_packets("C=C")} == {
        ("feos-gross-sadowski-2001/1", "ethylene"), ("feos-gross-2005/1", "ethylene"),
    }
    assert not epcsaft.find_packets("c=c")
    assert not epcsaft.find_packets("C = C")


@pytest.mark.parametrize(("query", "packet", "component"), [
    ("Cl", "feos-gross-vrabec-2006/1", "hcl"),
    ("HCl", "feos-gross-vrabec-2006/1", "hcl"),
    ("acetylene", "feos-gross-2005/1", "acetylene"),
    ("C#C", "feos-gross-2005/1", "acetylene"),
])
def test_installed_polar_identifiers(query: str, packet: str, component: str) -> None:
    assert [(r.packet, r.component_id) for r in epcsaft.find_packets(query)] == [(packet, component)]


def test_chloride_is_not_hydrogen_chloride() -> None:
    assert not epcsaft.find_packets("Cl-")


def test_missing_root_and_index(tmp_path: Path) -> None:
    root = tmp_path / "packets"
    with pytest.raises(FileNotFoundError, match="No packet directory"):
        epcsaft.find_packets("acetylene", root)
    ref = "feos-gross-2005/1"
    copytree(epcsaft.installed_packet_root() / ref, root / ref)
    matches = epcsaft.find_packets("acetylene", root)
    assert "The packet index is absent" in matches.message
    assert [(r.packet, r.component_id) for r in matches] == [(ref, "acetylene")]


def test_virtual_packet_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    class VirtualDirectory:
        def joinpath(self, name: str) -> object:
            return tmp_path / name if name == "packet-index.json" else self

    monkeypatch.setattr(resources, "files", lambda package: VirtualDirectory())
    assert epcsaft.installed_packet_root() == tmp_path / "packets"
    monkeypatch.setattr(VirtualDirectory, "joinpath", lambda self, name: self)
    assert epcsaft.installed_packet_root() == Path(packet_lookup.__file__).resolve().parent / "data/packets"


def test_canonical_smiles() -> None:
    pytest.importorskip("rdkit")
    matches = epcsaft.find_packets("OCC", structure=True)
    assert [(row.packet, row.component_id, row.loadable) for row in matches] == [
        ("feos-gross-sadowski-2002/1", "ethanol", True),
        ("feos-gross-sadowski-2002-binary/1", "ethanol", True),
    ]
    assert {(r.packet, r.component_id) for r in epcsaft.find_packets("COC", structure=True)} == {
        ("feos-gross-sadowski-2001/1", "dimethyl ether"), ("feos-gross-vrabec-2006/1", "dimethyl ether"),
    }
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
    expected = {row for row in expected if not omitted_packet(row[0])}
    if restored_id is not None:
        for packet in ("feos-esper-2023/1", "feos-rehner-2023/1"):
            if (ROOT / packet / "parameters" / "parameters.json").is_file():
                expected.add((packet, restored_id, True))
    assert len(found) == len(expected)
    assert {(row.packet, row.component_id, row.loadable) for row in found} == expected
    assert [row.document for row in found] == sorted(
        (row.document for row in found), key=lambda path: (path.parts[0], int(path.parts[1]), path)
    )


def test_water(water_matches: PacketMatches) -> None:
    _assert_matches(water_matches, WATER, "water")
    assert {(row.formula, row.cas, row.inchikey, row.iupac_name) for row in water_matches} == {
        ("H2O", "7732-18-5", WATER_KEY, "oxidane")
    }


def test_monoethanolamine(mea_matches: PacketMatches) -> None:
    _assert_matches(mea_matches, MEA, "monoethanolamine")
    assert {(row.formula, row.cas, row.inchikey, row.charge) for row in mea_matches} == {
        ("C2H7NO", "141-43-5", MEA_KEY, 0)
    }


def test_sodium_cation() -> None:
    found = epcsaft.find_packets("sodium-cation", ROOT)
    expected = {row for row in SODIUM if not omitted_packet(row[0])}
    assert len(found) == len(expected)
    assert {(row.packet, row.loadable, row.document.name) for row in found} == expected
    assert {(row.component_id, row.formula, row.cas, row.inchikey, row.charge, row.packet_charge) for row in found} == {
        ("sodium-cation", "Na", "17341-25-2", SODIUM_KEY, 1, 1)
    }


def test_hydronium_cation() -> None:
    _assert_matches(epcsaft.find_packets("hydronium-cation", ROOT), HYDRONIUM)


def test_calcium_cation() -> None:
    _assert_matches(epcsaft.find_packets("calcium-cation", ROOT), CALCIUM)


def test_sulfate_anion() -> None:
    _assert_matches(epcsaft.find_packets("sulfate-anion", ROOT), SULFATE)


@pytest.mark.parametrize(
    ("query", "expected"),
    [
        ("Water", WATER),
        ("H2O", WATER),
        ("7732-18-5", WATER),
        (WATER_KEY, WATER),
        (" MEA ", MEA),
        ("MEA", MEA),
        ("ethanolamine", MEA),
        ("2-aminoethanol", MEA),
        ("141-43-5", MEA),
        (MEA_KEY, MEA),
        ("Na+", SODIUM_ROWS),
        ("17341-25-2", SODIUM_ROWS),
        (SODIUM_KEY, SODIUM_ROWS),
        ("XLYOFNOQVPJJNP-UHFFFAOYSA-O", HYDRONIUM),
        ("Ca2+", CALCIUM),
        ("Ca+2", CALCIUM),
        ("SO4^2-", SULFATE),
        ("SO42-", SULFATE),
        ("SO4-2", SULFATE),
    ],
)
def test_identifier_variant(query: str, expected: set[tuple[str, str, bool]], lookup_root: Path) -> None:
    expected_rows = {row for row in expected if row[0] in LOOKUP_PACKETS}
    assert expected_rows
    _assert_matches(epcsaft.find_packets(query, lookup_root), expected_rows)


def _assert_unknown_identifier(found: PacketMatches, query: str, root: Path) -> None:
    assert len(found) == 0
    assert repr(query) in found.message
    assert str(root) in found.message
    assert "Matching is exact" in found.message
    assert "electrolytes are stored as their ions" in found.message


@pytest.mark.parametrize("query", ["unobtainium", "watr", "NaCl", "7647-14-5", "Na", "Co", "nA+", WATER_KEY[:14]])
def test_unknown_identifier(query: str, lookup_root: Path) -> None:
    found = epcsaft.find_packets(query, lookup_root)
    _assert_unknown_identifier(found, query, lookup_root)
    if query == "watr":
        assert "Closest identifiers: water" in found.message


def test_unobtainium(unobtainium_matches: PacketMatches) -> None:
    _assert_unknown_identifier(unobtainium_matches, "unobtainium", ROOT)


def test_water_component_selection() -> None:
    _assert_matches(
        epcsaft.find_packets("water_2B", ROOT),
        {("pahlavanzadeh-2013-mdea/1", "water_2B", True)},
    )


def test_held_2008_water_sources(water_matches: PacketMatches) -> None:
    row = next(row for row in water_matches if row.packet == "held-cameretti-sadowski-2008/4")
    dois = {doi for _, doi in row.sources}
    assert "10.1016/j.fluid.2008.06.010" in dois
    assert "10.1016/j.cherd.2014.05.017" not in dois
    assert row.intended_use == "Held 2008 water and 29 ions, fully dissociated aqueous electrolytes at 298.15 K and 1 bar."
    assert (row.charge, row.packet_charge, row.loadable, row.load_refusal) == (0, 0, True, None)


def test_mea_water_pair_source(mea_matches: PacketMatches) -> None:
    row = next(row for row in mea_matches if row.packet == "mea-co2-h2o-nine-species-estimation/2")
    assert ("Project-authored ePC-SAFT parameter fit result.", None) in row.sources


def test_khudaida_ethanol_association_source() -> None:
    found = epcsaft.find_packets("ethanol", ROOT)
    assert ("feos-gross-sadowski-2002/1", "ethanol", True) in {
        (row.packet, row.component_id, row.loadable) for row in found
    }
    row = next(row for row in found if row.packet == "khudaida-2026-figure-2-electrolyte-lle/6")
    assert "10.1021/ie010954d" in {doi for _, doi in row.sources}


@pytest.mark.skipif(not ESPER_PRESENT, reason="Esper packet is not restored")
def test_esper_species_charge() -> None:
    (row,) = epcsaft.find_packets("(z)-1-chloro-2,3,3,3-tetrafluoropropene", ROOT)
    assert row.packet == "feos-esper-2023/1"
    assert (row.charge, row.packet_charge) == (None, 0)


def test_esper_rehner_identifier_message(unobtainium_matches: PacketMatches) -> None:
    assert not unobtainium_matches
    assert ("searchable by name, CAS number or InChI string" in unobtainium_matches.message) == (
        ESPER_PRESENT or REHNER_PRESENT
    )


def test_historical_load_refusal() -> None:
    row = next(row for row in epcsaft.find_packets("propane", ROOT) if row.packet == "gross-2001-propane/2")
    assert (row.charge, row.packet_charge, row.loadable) == (0, None, False)
    with pytest.raises(epcsaft.ParameterError) as refused:
        epcsaft.Parameters.from_packets(ROOT, [("gross-2001-propane/2", ["propane"])])
    assert row.load_refusal == str(refused.value) == "missing component/propane/charge_number"
