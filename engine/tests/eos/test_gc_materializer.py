"""#468 G1. Independent FeOs molecular records (A8) and printed group estimates (A9)."""

import csv
import hashlib
from importlib import import_module
import json
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, Pure
from epcsaft.parameters import document_mapping
from tests.packets import PACKETS

ROOT = PACKETS.parents[1]
SAUER = "feos-sauer2014-homo"
REHNER = "feos-rehner2023-homo"
TIHIC = "tihic2008"
NGUYEN = "nguyen-thi2005"


@pytest.fixture
def estimate(monkeypatch: pytest.MonkeyPatch) -> Any:
    monkeypatch.syspath_prepend(str(ROOT))
    return import_module("data.tools.estimate_gc_pcsaft").estimate_parameters


def values(record: dict[str, Any]) -> dict[str, float]:
    return {c["family"]: c["value"]["magnitude"] for c in record["coefficients"]}


def require_feos_packet(table: str) -> None:
    """Public source archives omit FeOs group packets until restore_feos.sh restores them."""
    if not (PACKETS / table / "1/packet.toml").is_file():
        if (ROOT / ".git").exists():
            pytest.fail(f"missing committed packet {table}/1 in git checkout")
        pytest.skip(f"omitted FeOs group packet {table}/1 absent; restore with bash data/tools/restore_feos.sh")


@pytest.mark.parametrize("rule", ["sauer2014", "rehner2023"])
def test_heterosegmented_topology(estimate: Any, rule: str) -> None:
    table = f"feos-{rule}-hetero"
    require_feos_packet(table)
    with pytest.raises(ValueError, match="explicit bonds"):
        estimate(table, rule, {"x": {"group_counts": {"CH3": 2}}})
    spec: dict[str, Any] = {"group_counts": {"CH3": 2, "CH2": 1}, "bonds": [["CH3", "CH2", 2]]}
    if rule == "rehner2023":
        spec["phi"] = 1
    for functional in ("OH", ">C=O"):
        with pytest.raises(ValueError, match="at most one"):
            estimate(table, rule, {"x": {**spec, "group_counts": {functional: 2}, "bonds": []}})
    doc = estimate(table, rule, {"propane": spec})
    assert document_mapping(Parameters.from_mapping(doc)) == doc
    groups = doc["groups"]
    assert [r["occurrences"] for r in groups["rows"]] == [2, 1]
    assert groups["bonds"] == [{"row_a": "row-0", "row_b": "row-1", "count": 2}]
    assert doc["materialization"][0]["inputs"] == {"propane": spec}
    ref = f"{table}/1"
    stager = import_module("engine.tools.stage_bundled_packets")
    fingerprint = stager.validator.packet_fingerprint(PACKETS / ref)
    assert doc["materialization"][0]["packet_fingerprint"] == fingerprint


@pytest.mark.parametrize(("table", "rule"), [(SAUER, "sauer2014"), (REHNER, "rehner2023")])
def test_feos_from_segments(estimate: Any, table: str, rule: str, evidence: Any) -> None:
    require_feos_packet(table)
    with Path(__file__).with_name("feos_gc_homo.tsv").open(encoding="utf-8") as stream:
        rows = [r for r in csv.DictReader((s for s in stream if not s.startswith("#")), delimiter="\t")
                if r["table"] == f"{rule}_homo"]
    assert len(rows) == 5
    extra = {"phi": 1} if table == REHNER else {}
    specs = {r["name"]: dict(group_counts=json.loads(r["counts"]), **extra) for r in rows}
    doc = estimate(table, rule, specs)
    params = Parameters.from_mapping(doc)
    assert params.component_ids == tuple(specs)
    assert document_mapping(params) == doc
    trace, = doc["materialization"]
    assert trace["inputs"] == specs and trace["rule"] == rule and trace["source_model"] == "PC-SAFT"
    assert trace["packet"] == f"{table}/1" and trace["kind"] == "estimated"
    if table == SAUER:
        assert {(g["origin"], g["k_ij"]) for g in trace["group_pairs"]} == {("Sauer Eq. 16 zero", 0.0)}
    locks = json.loads((PACKETS.parent / "packet-locks.json").read_bytes())
    lock, = [item for item in locks["packets"] if item["packet_id"] == table]
    assert lock.items() <= trace.items()
    folder = PACKETS / trace["packet"]
    assert trace["files"] == {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in folder.rglob("*") if p.is_file()}

    pairs = {(p["component_id_a"], p["component_id_b"]): values(p) for p in doc["pairs"]}
    sites = {(s["component_id"], s["site_id"]): s for s in doc["topology"]["sites"]}
    edges = {(e["endpoint_a"]["component_id"], e["endpoint_b"]["component_id"]): e
             for e in doc["topology"]["edges"]}
    for row, component in zip(rows, doc["components"], strict=True):
        name = row["name"]
        assert component["component_id"] == name
        assert all(c["provenance"]["kind"] == "estimated" for c in component["coefficients"])
        mass = component["fixed"]["molar_mass"]["value"]
        assert mass["unit"] == "kg / mol"
        assert {c["family"]: c["value"]["unit"] for c in component["coefficients"]} == {
            "segment_count": "dimensionless", "segment_diameter": "angstrom", "dispersion_energy_over_k": "kelvin",
            "dipole_moment": "debye", "dipole_count": "dimensionless"}
        actual = dict(values(component), mass_g_mol=mass["magnitude"] * 1000)
        expected = dict(segment_count=float(row["m"]), segment_diameter=float(row["sigma_A"]),
                        dispersion_energy_over_k=float(row["epsilon_k_K"]), mass_g_mol=float(row["molar_mass_g_mol"]),
                        dipole_moment=float(row["mu_D"]), dipole_count=float(float(row["mu_D"]) > 0))
        if partner := row["partner"]:
            actual.update(pairs[partner, name])
            expected.update(k_ij=float(row["k_ij"]), l_ij=0.0)
        record, = json.loads(row["association_sites"]) or [{}]
        assert {s: v["multiplicity"] for (cid, s), v in sites.items() if cid == name} == {
            s: record[f"n{s}"] for s in "ab" if f"n{s}" in record}
        if "na" in record:
            edge = edges[name, name]
            actual.update(kappa_ab=edge["volume"]["value"]["magnitude"],
                          epsilon_k_ab=edge["energy_over_k"]["value"]["magnitude"])
        else:
            assert (name, name) not in edges
            if "nb" in record:
                actual.update(sites[name, "b"]["provenance"]["cross_only"])
        if record:
            expected.update(kappa_ab=record["kappa_ab"], epsilon_k_ab=record["epsilon_k_ab"])
        evidence.compare(f"gc/{rule}/{name}", actual, expected)
        assert actual == pytest.approx(expected, rel=1e-13, abs=0)
    state = Mixture(params).state(350.0, rho=100.0, x=(0.2,) * 5)
    assert state.pressure > 0 and state.dipolar < 0 and state.association < 0


def test_rehner_induced_association_and_binary_json(estimate: Any, tmp_path: Path) -> None:
    require_feos_packet(REHNER)
    specs = {"acetone": {"group_counts": {"CH3": 2, ">C=O": 1}, "phi": 1},
             "ethylamine": {"group_counts": {"CH3": 1, "CH2": 1, "NH2": 1}, "phi": 1}}
    source, target = tmp_path / "inputs.json", tmp_path / "params.json"
    source.write_text(json.dumps(specs), encoding="utf-8")
    subprocess.run([sys.executable, "-m", "data.tools.estimate_gc_pcsaft", REHNER, "rehner2023",
                    source, target], cwd=ROOT, check=True)
    params = Parameters.from_json(target)
    doc = estimate(REHNER, "rehner2023", specs)
    assert document_mapping(params) == doc
    groups = {(g["group_a"], g["group_b"]): (g["origin"], g["k_ij"])
              for g in doc["materialization"][0]["group_pairs"]}
    assert len(groups) == 6
    assert groups["CH3", "NH2"] == ("unlisted group pair, zero correction", 0.0)
    assert groups[">C=O", "NH2"] == ("parameters/binary.json", -0.6476561622488226)
    pure = Pure(Parameters.from_mapping(doc, components=["acetone"])).state(350.0, rho=100.0)
    assert pure.association == 0 and pure.dipolar < 0
    state = Mixture(params).state(350.0, rho=100.0, x=(0.5, 0.5))
    # Rehner Eqs. 17–18. Preserve the dimensional bonding volume for unequal molecular diameters.
    edges = {e["endpoint_b"]["component_id"]: e for e in doc["topology"]["edges"]}
    self_edge, cross = edges["ethylamine"], edges["acetone"]
    assert cross["endpoint_a"] == {"component_id": "ethylamine", "site_id": "a"}
    assert cross["endpoint_b"] == {"component_id": "acetone", "site_id": "b"}
    a, b = (values(c)["segment_diameter"] for c in doc["components"])
    assert cross["volume"]["value"]["magnitude"] * ((a + b) / 2)**3 == pytest.approx(
        (0.006825 * 0.026662)**0.5 * (a * b)**1.5, rel=1e-13, abs=0)
    assert cross["energy_over_k"]["value"]["magnitude"] == pytest.approx((1064.6 + 2109.2307097378066) / 2, rel=1e-13)
    doc["topology"].update(edges=[self_edge], no_cross_association=[
        {"component_id_a": "acetone", "component_id_b": "ethylamine", "provenance": {"kind": "test control"}}])
    control = Mixture(Parameters.from_mapping(doc)).state(350.0, rho=100.0, x=(0.5, 0.5))
    assert state.association < control.association < 0
    k, = [c for c in doc["pairs"][0]["coefficients"] if c["family"] == "k_ij"]
    k["value"]["magnitude"] = 0.0
    uncorrected = Mixture(Parameters.from_mapping(doc)).state(350.0, rho=100.0, x=(0.5, 0.5))
    assert control.dispersion < uncorrected.dispersion < 0


def test_one_group_can_carry_two_acceptor_sites(estimate: Any) -> None:
    require_feos_packet(REHNER)
    doc = estimate(REHNER, "rehner2023", {"methyl acetate": {"group_counts": {"CH3": 2, "COO": 1}, "phi": 1}})
    site, = doc["topology"]["sites"]
    assert (site["site_role"], site["multiplicity"]) == ("acceptor", 2)
    assert site["provenance"]["cross_only"] == {"kappa_ab": 0.006825, "epsilon_k_ab": 1510.936433363258}
    assert not doc["topology"]["edges"]
    assert Pure(Parameters.from_mapping(doc)).state(350.0, rho=100.0).association == 0


@pytest.mark.parametrize(("table", "size"), [(TIHIC, 71), (NGUYEN, 2)])
def test_printed_group_tables(estimate: Any, table: str, size: int) -> None:
    # Recover each signed increment from molecular estimates. These probes are
    # algebraic assignments, not predictions for actual molecules.
    def probe(counts: dict[str, int]) -> tuple[float, float, float]:
        spec = dict(group_counts=counts, molar_mass_kg_per_mol=0.1)
        c = values(estimate(table, table, {"probe": spec})["components"][0])
        return c["segment_count"], c["segment_diameter"], c["dispersion_energy_over_k"]

    with (PACKETS / table / "1/parameters/groups.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == size
    m0, s0, e0 = probe({"CH3": 2})
    for row in rows:
        group = row["identifier"]
        if table == TIHIC:
            counts = {"CH3": 2}
            counts[group] = counts.get(group, 0) + 1
            m, s, e = probe(counts)
            recovered = {"m": m - m0, "m_sigma3": m * s**3 - m0 * s0**3, "m_epsilon_k": m * e - m0 * e0}
        elif group == "CH3":
            recovered = {"R": m0 / 2, "sigma": s0, "epsilon_k": e0}
        else:
            m, s, e = probe({"CH3": 2, group: 2})
            recovered = {"R": (m - m0) / 2, "sigma": 2 * s - s0, "epsilon_k": e**2 / e0}
        for field, value in recovered.items():
            printed = row[field]
            assert round(value, len(printed.partition(".")[2])) == float(printed), (group, field)


@pytest.mark.parametrize(("name", "counts", "mass", "printed"), [
    # Tihić pp. 5099–5100 give m/M (mol/g) for repeat units. Thesis Table 6.5 gives molecular m.
    ("PMMA", {"CH3": 2, "CH2": 1, "C": 1, "COO": 1}, 100.12, ("0.0262", "3.6511", "267.64")),
    ("PIPMA", {"CH3": 3, "CH2": 1, "CH": 1, "C": 1, "COO": 1, "(CH3)2CH": 1}, 128.17,
     ("0.02594", "3.7543", "267.41")),
    ("n-pentane", {"CH3": 2, "CH2": 3}, 72.15, ("2.4417", "3.8685", "231.70")),
])
def test_tihic_printed_digits(estimate: Any, name: str, counts: dict[str, int], mass: float,
                              printed: tuple[str, ...]) -> None:
    doc = estimate(TIHIC, TIHIC, {name: dict(group_counts=counts, molar_mass_kg_per_mol=mass / 1000)})
    assert doc["materialization"][0]["source_model"] == "sPC-SAFT"
    component, = doc["components"]
    supplied = component["fixed"]["molar_mass"]
    assert supplied["provenance"]["kind"] == "caller-supplied"
    assert supplied["value"] == {"unit": "kg / mol", "magnitude": mass / 1000}
    c = values(component)
    actual = (c["segment_count"] / (1 if name == "n-pentane" else mass),
              c["segment_diameter"], c["dispersion_energy_over_k"])
    for x, digits in zip(actual, printed, strict=True):
        assert round(x, len(digits.split(".")[1])) == float(digits)
    assert Pure(Parameters.from_mapping(doc)).state(350.0, rho=100.0).pressure > 0


def test_nguyen_thi_n_butane(estimate: Any) -> None:
    # Table 2 and Eqs. 6, 7, 9: two equal counts give sqrt(190.0 * 261.1) K.
    doc = estimate(NGUYEN, NGUYEN, {"butane": dict(group_counts={"CH3": 2, "CH2": 2}, molar_mass_kg_per_mol=0.05812)})
    assert values(doc["components"][0]) == pytest.approx(
        dict(segment_count=2.34, segment_diameter=3.71, dispersion_energy_over_k=222.73077919317754),
        rel=1e-13, abs=0)


def test_packet_tampering(estimate: Any, tmp_path: Path) -> None:
    folder = tmp_path / "packets" / TIHIC / "1"
    shutil.copytree(PACKETS / TIHIC / "1", folder)
    shutil.copy(PACKETS.parent / "packet-locks.json", tmp_path)
    spec = {"pentane": dict(group_counts={"CH3": 2, "CH2": 3}, molar_mass_kg_per_mol=0.07215)}
    with (folder / "packet.toml").open("a", encoding="utf-8") as stream:
        stream.write("\n# changed manifest\n")
    with pytest.raises(ValueError, match="Data lock"):
        estimate(TIHIC, TIHIC, spec, root=tmp_path)
    with (folder / "parameters/groups.csv").open("a", encoding="utf-8") as stream:
        stream.write("unknown,1,1,1,1\n")
    with pytest.raises(ValueError, match="hash mismatch"):
        estimate(TIHIC, TIHIC, spec, root=tmp_path)


@pytest.mark.parametrize(("table", "rule", "spec", "cause"), [
    (SAUER, "rehner2023", {}, "table/rule"),
    (SAUER, "sauer2014", {"group_counts": {"?": 1}}, "unknown group"),
    (SAUER, "sauer2014", {"group_counts": {"CH3": 2}, "phi": 1}, "unsupported fields"),
    (SAUER, "sauer2014", {"group_counts": {"OH": 2}}, "at most one"),
    (SAUER, "sauer2014", {"group_counts": {">C=O": 2}}, "at most one"),
    (REHNER, "rehner2023", {"group_counts": {"OH": 1, ">C=O": 1}, "phi": 1}, "at most one"),
    (REHNER, "rehner2023", {"group_counts": {"CH3": 2}}, "explicit phi"),
    (REHNER, "rehner2023", {"group_counts": {"CH3": 2}, "phi": 1.1}, "explicit phi"),
    (REHNER, "rehner2023", {"group_counts": {"CH3": 2}, "phi": True}, "explicit phi"),
    (NGUYEN, NGUYEN, {"group_counts": {"CH3": 1}, "molar_mass_kg_per_mol": 0.05812}, "two CH3"),
    (TIHIC, TIHIC, {"group_counts": {"CH3": 2}}, "molar_mass"),
    (TIHIC, TIHIC, {"group_counts": {"ring_C5": 1}, "molar_mass_kg_per_mol": 0.07}, "first-order"),
    *((TIHIC, TIHIC, {"group_counts": {"CH3": n}}, "positive integer") for n in (0, -1, 1.5, True)),
])
def test_domain_refusals(estimate: Any, table: str, rule: str, spec: dict[str, Any], cause: str) -> None:
    if table.startswith("feos-") and cause != "table/rule":
        require_feos_packet(table)
    with pytest.raises(ValueError, match=cause):
        estimate(table, rule, {"x": spec})


def test_tihic_pure_only(estimate: Any) -> None:
    spec = dict(group_counts={"CH3": 2}, molar_mass_kg_per_mol=0.03007)
    with pytest.raises(ValueError, match="pure-component"):
        estimate(TIHIC, TIHIC, {"A": spec, "B": spec})
