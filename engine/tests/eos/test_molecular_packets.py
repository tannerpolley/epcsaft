"""Pure liquid packet admission against the authors' rows and published property references."""
import json
import tomllib
from typing import Any

import pytest

from epcsaft import Parameters, Pure, find_packets, installed_packet_root
from tests.native_inputs import parameters, same
from tests.packets import PACKETS

IL = "bulow-2021-emim-ntf2/1"
FEL = "luebbert-2017-felodipine/1"
PC = "doghieri-2024-polycarbonate/1"
CHAINS = {f"polycarbonate-{mass}kg-mol": mass for mass in (20, 200, 2000)}


@pytest.mark.parametrize(("packet", "name", "ids"), [
    (IL, "EMIM-TFSI", {"emim-ntf2"}),
    (FEL, "FEL", {"felodipine"}),
    (PC, "polycarbonate melt", set(CHAINS)),
])
def test_local_molecular_packet(packet: str, name: str, ids: set[str]) -> None:
    matches = find_packets(name, root=PACKETS)
    assert {(m.packet, m.component_id) for m in matches} == {(packet, c) for c in ids}
    assert all(m.loadable and m.charge == m.packet_charge == 0 and m.cas is None for m in matches)
    assert not (installed_packet_root() / packet).exists()
    manifest = tomllib.loads((PACKETS / packet / "packet.toml").read_text(encoding="utf-8"))
    assert manifest["schema_version"] == 2
    notice = (PACKETS / packet / "sources/NOTICE.txt").read_text(encoding="utf-8")
    assert "SPDX-License-Identifier: CC-BY-4.0" in notice and manifest["sources"][0]["doi"] in notice
    document = json.loads((PACKETS / matches[0].document).read_bytes())
    assert (document["schema"], document["schema_version"]) == ("epcsaft.parameters", 1)
    assert not document["pairs"]


@pytest.mark.parametrize(("packet", "component", "species", "sites", "energy", "volume", "temperature"), [
    # Bülow Table 4 and the Proionic mass, then Luebbert Table 9 (m/M in mol/g).
    (IL, "emim-ntf2", (391.31, 6.5240, 3.9733, 342.0918), 1, 4016.5728, 0.1100, 363.15),
    (FEL, "felodipine", (384.26, 0.0300 * 384.26, 3.205, 234.534), 2, 1581.144, 0.02, 423.15),
])
def test_associating_liquid_row(
    packet: str, component: str, species: tuple[float, float, float, float], sites: int,
    energy: float, volume: float, temperature: float, evidence: Any,
) -> None:
    model = Pure(Parameters.from_packets(PACKETS, [(packet, [component])]))
    # Independent declaration in g/mol with explicit native site multiplicities and default σ³.
    literal = Pure(parameters([species], [
        ("association_energy_over_k", (0, 1), energy), ("association_volume", (0, 1), volume),
    ], sites=((0, 0), (sites, sites))))
    state = model.state(temperature, P=101325, phase="liquid")
    reference = literal.state(temperature, P=101325, phase="liquid")
    assert state.mass_density is not None and reference.mass_density is not None
    same(evidence, f"{component}/kg-m3", state.mass_density, reference.mass_density, rtol=1e-10)
    assert state.site_fractions == pytest.approx(reference.site_fractions, rel=1e-10)
    if packet == IL:
        # Safarov et al., DOI 10.1021/je100945u, ThermoML set 1 row 7. Independent of ref. 35.
        evidence.compare("emim-ntf2/Safarov/kg-m3", model=state.mass_density, reference=1454.28,
                         discrepancy=state.mass_density - 1454.28, expanded_uncertainty_95=0.63)
        # Pin the computed signed error to the reporting unit (0.01 kg/m³).
        assert round(state.mass_density - 1454.28, 2) == -58.37
        assert [r.bound for r in model.outside_domains([1], T=361)] == [362]
        assert [r.bound for r in model.outside_domains([1], T=396)] == [395]


@pytest.mark.parametrize(("temperature", "pressure", "figure_volume"), [
    (420.0, 1e5, 0.871), (483.15, 6e7, 0.876), (573.15, 1e8, 0.898),
])
def test_polycarbonate_melt_limit(
    temperature: float, pressure: float, figure_volume: float, evidence: Any,
) -> None:
    volumes: list[float] = []
    for component, mass in CHAINS.items():
        model = Pure(Parameters.from_packets(PACKETS, [(PC, [component])]))
        # Doghieri Table 1: M in g/mol, m/M in mol/g. Each selection is a pure chain.
        literal = Pure(parameters([(mass * 1000, 0.04100 * mass * 1000, 3.0630, 275.00)]))
        state = model.state(temperature, P=pressure, phase="liquid")
        expected = literal.state(temperature, P=pressure, phase="liquid")
        assert state.mass_density is not None and expected.mass_density is not None
        same(evidence, f"{component}/{temperature}/kg-m3", state.mass_density, expected.mass_density, rtol=1e-10)
        volumes.append(1000 / state.mass_density)
    # Figure 3 black curves, 30–300 °C and 0.80–0.96 L/kg over 1078 × 709 pixels.
    # The 1 bar line near Tg disagrees with the printed density. Preserve the absolute offset.
    evidence.compare(f"PC/Fig3/{temperature}/L-kg", model=volumes[-1], reference=figure_volume,
                     discrepancy=volumes[-1] - figure_volume, pressure_Pa=pressure, chain_volumes=volumes)
    # The last decade must move less than half the 0.001 L/kg graphical reporting unit.
    assert abs(volumes[2] - volumes[1]) < min(0.0005, abs(volumes[1] - volumes[0]))
    if temperature == 420:
        assert {r.bound for r in model.outside_domains([1], T=419, P=1.01e8)} == {420, 1e8}
        # Page 544, melt-side density to 0.01 kg/L. Table 2 and p. 542 establish Tg in K.
        same(evidence, "PC/Tg/kg-L", 1 / volumes[-1], 1.16, atol=0.005, rtol=0)
