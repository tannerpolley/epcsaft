"""Read the retained parameters and declare the sensitivity variants."""
import json
from copy import deepcopy
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
PACKET = HERE.parents[3] / "data/packets" / HERE.name / "1/parameters"
PARAMETER_PATHS = {
    "ternary": PACKET / "parameters.json",
    "hmf": HERE / "inputs" / "parameters-hmf.json",
}
REACTION_PATH = PACKET / "reactions.json"
REACTION_DATA = json.loads(REACTION_PATH.read_text(encoding="utf-8"))
T, PRESSURE = REACTION_DATA["temperature_K"], REACTION_DATA["pressure_Pa"]

DOCUMENTS = {system: json.loads(path.read_text(encoding="utf-8")) for system, path in PARAMETER_PATHS.items()}
SPECIES = {system: tuple(record["component_id"] for record in data["components"])
           for system, data in DOCUMENTS.items()}
FIXED = {record["component_id"]: record["fixed"]
         for data in (DOCUMENTS["hmf"], DOCUMENTS["ternary"]) for record in data["components"]}
CHARGES = {component: fixed["charge_number"]["value"]["magnitude"] for component, fixed in FIXED.items()}
MOLAR_MASSES = {component: fixed["molar_mass"]["value"]["magnitude"] for component, fixed in FIXED.items()}


def unprinted_pairs(system):
    """Declared neutral or opposite-charge pairs for which the sources give no coefficient."""
    return [(pair["component_id_a"], pair["component_id_b"]) for pair in DOCUMENTS[system]["pairs"]
            if pair["coefficients"][0]["provenance"]["source_id"] == "assumed"]


def document(system, *, dh_factor=None, kij=None, hmf_cross_off=()):
    """Apply the requested sensitivity to a copy of the retained parameter document."""
    data = deepcopy(DOCUMENTS[system])
    if dh_factor is not None:
        for component in data["components"]:
            if not CHARGES[component["component_id"]]:
                continue
            coefficients = {c["family"]: c for c in component["coefficients"]}
            diameter = coefficients["debye_huckel_diameter"]
            diameter["value"]["magnitude"] = dh_factor * coefficients["segment_diameter"]["value"]["magnitude"]
            diameter["provenance"]["locator"] = f"sensitivity: {dh_factor} sigma"

    if kij:
        for pair in data["pairs"]:
            a, b = pair["component_id_a"], pair["component_id_b"]
            if (a, b) in kij or (b, a) in kij:
                coefficient = next(c for c in pair["coefficients"] if c["family"] == "k_ij")
                coefficient["value"]["magnitude"] = kij.get((a, b), kij.get((b, a)))

    if hmf_cross_off:
        topology = data["topology"]
        edges, disabled = [], {}
        for edge in topology["edges"]:
            a, b = edge["endpoint_a"]["component_id"], edge["endpoint_b"]["component_id"]
            if (a == "hmf" and b in hmf_cross_off) or (b == "hmf" and a in hmf_cross_off):
                disabled[a, b] = {
                    "component_id_a": a,
                    "component_id_b": b,
                    "provenance": [{**edge["source"]["provenance"][0], "source_id": "assumed",
                                    "locator": "switched off for the sensitivity"}],
                }
            else:
                edges.append(edge)
        if disabled:
            topology["edges"] = edges
            topology["no_cross_association"] = list(disabled.values())
    return data
