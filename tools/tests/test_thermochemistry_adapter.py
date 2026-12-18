"""Independent source evaluations. Synthetic Li2CO3 tests conversion only."""

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from data.tools import thermochemistry_adapter as adapter
from data.tools.validate_packets import validate_packet

ROOT = Path(__file__).resolve().parents[2]
WINDOW = [298.15, 333.15]
COMMON = dict(valid_K=WINDOW, reference_pressure_Pa=101325.0)
CARBON = "CO3-2 + H+ = HCO3-"
WATER = "H2O = H+ + OH-"
SOLIDS = [
    "Calcite = Ca+2 + CO3-2",
    "Halite = Na+ + Cl-",
    "Sylvite = K+ + Cl-",
    "Anhydrite = Ca+2 + SO4-2",
]
GYPSUM = "Gypsum = Ca+2 + SO4-2 + 2H2O"
R = 8.31446261815324
# USGS pitzer.dat 5c2475c, selected analytical coefficients. Synthetic
# enthalpies below exercise both unit conversions independently of the database.
DAT = """solution_master_species
C CO3-2 2 HCO3 12
H H+ -1 H 1
solution_species
CO3-2 + H+ = HCO3-
 log_k 10.329; -delta_h -3.561 kcal
 -Vm 9 -6 3
H2O = H+ + OH-
 log_k -14
 delta_h 55.8 kJ
EXCHANGE_SPECIES
X = Y
PHASES
Calcite
 CaCO3 = CO3-- + Ca++
 log_k -8.44; -delta_h -2.94 kcal
 -analytic -67.278 -5.0767e-2 \\
  0 29.8956 # continuation
 -Vm 36.9
Sylvite
 KCl = K+ + Cl-
 -analytical_expression -50.571 9.8815e-2 1.3135e4 0 -1.3754e6 -7.393e-5
 Vm 37.5
Halite
 NaCl = Cl- + Na+
 -a_e 159.605 8.4294e-2 -3975.6 -66.857 0 -4.9364e-5
 -Vm 27.1
Gypsum
 CaSO4:2H2O = Ca+2 + SO4-2 + 2 H2O
 -analytic 82.381 0 -3804.5 -29.9952
 -Vm 73.9
Anhydrite
 CaSO4 = Ca+2 + SO4-2
 -analytic 5.009 -2.21e-2 -796.4
 -Vm 46.1
Zabuyelite
 Li2CO3 = 2Li+ + CO3-2
 log_k -3
 delta_h 2
 -Vm 35
PITZER
Calcite
END
"""


@pytest.fixture
def dat(tmp_path):
    path = tmp_path / "fixture.dat"
    path.write_text(DAT)
    return path


def _read(root, file="parameters"):
    return json.loads((root / "parameters" / f"{file}.json").read_text())


def _source(T, values):
    return math.log(10) * sum(
        x * v for x, v in zip(values, [1, T, 1 / T, math.log10(T), 1 / T**2, T**2])
    )


def _temperatures():
    return [298.15 + 35 * i / 43 for i in range(44)]


def test_dat_packet(dat, tmp_path):
    rows = {
        "Calcite": (36.9, [-67.278, -0.050767, 0, 29.8956]),
        "Sylvite": (37.5, [-50.571, 0.098815, 13135, 0, -1375400, -0.00007393]),
        "Halite": (27.1, [159.605, 0.084294, -3975.6, -66.857, 0, -0.000049364]),
        "Gypsum": (73.9, [82.381, 0, -3804.5, -29.9952]),
        "Anhydrite": (46.1, [5.009, -0.0221, -796.4]),
        "Zabuyelite": (35, None),
    }
    packet = adapter.phreeqc(dat, solids=rows, reactions=[CARBON, WATER], **COMMON)
    root = adapter.emit_packet(packet, tmp_path, "local", 1)
    assert validate_packet(root / "packet.toml") == []
    loc = json.loads((root / "sources/source-locators.json").read_text())
    assert loc["source"]["sha256"] == hashlib.sha256(dat.read_bytes()).hexdigest()
    calcite = loc["records"]["calcite"]
    assert [
        calcite["declaration_line"],
        calcite["reaction_line"],
        *calcite["analytic"]["lines"],
        *calcite["vm"]["lines"],
    ] == [14, 15, 17, 18, 19]
    assert loc["records"][CARBON]["master_lines"] == {"C": 2, "H": 3}
    errors = []
    sat = []
    for solid, (name, (volume, values)) in zip(
        _read(root)["solids"], rows.items(), strict=True
    ):
        law = solid["dissolution"]
        if name in ("Calcite", "Sylvite", "Gypsum", "Anhydrite"):
            key = (
                "calcium-sulfates" if name in ("Gypsum", "Anhydrite") else name.lower()
            )
            records = _read(ROOT / f"data/packets/phreeqc-{key}/1")["solids"]
            pinned = next(s for s in records if s["solid_id"] == name.lower())
            assert solid["formula"] == pinned["formula"]
            assert law["coefficients"] == pytest.approx(
                pinned["dissolution"]["coefficients"], abs=1e-12, rel=0
            )
        if name == "Zabuyelite":
            assert solid["formula"] == {"lithium-cation": 2, "carbonate-anion": 1}
        for T in _temperatures():
            expected = (
                _source(T, values)
                if values
                else -3 * math.log(10) - 2000 / R * (1 / T - 1 / 298.15)
            )
            errors.append(abs(adapter.ln_k(law, T) - expected))
            P = 5e6
            shift = volume / 1e6 * (P - 101325) / (R * T)
            sat.append(
                abs(adapter.saturation_reference(solid, T, P) - expected - shift)
            )
            assert adapter.saturation_reference(
                solid, T, P, ln_k_rho=4, delta_nu=2
            ) == pytest.approx(4 + shift - 2 * math.log(P / (R * T)), abs=1e-12)
    reactions = _read(root, "reactions")
    assert (
        reactions["solvent"] == "water"
        and reactions["standard_molality_mol_per_kg"] == 1
    )
    for law, (k, h) in zip(
        reactions["reactions"], [(10.329, -3.561 * 4184), (-14, 55800)], strict=True
    ):
        for T in _temperatures():
            errors.append(
                abs(
                    adapter.ln_k(law, T)
                    - (math.log(10) * k - h / R * (1 / T - 1 / 298.15))
                )
            )
            assert adapter.reaction_enthalpy(law, T) == pytest.approx(h, rel=1e-12)
    print("dat", max(errors), max(sat))
    assert max(errors + sat) < 1e-12
    with pytest.raises(FileExistsError):
        adapter.emit_packet(packet, tmp_path, "local", 1)


@pytest.mark.parametrize(
    "change,reason",
    [
        ("", "scalar"),
        ("-Vm 0", "positive"),
        ("-Vm 1 2", "scalar"),
        ("-Vm 12\n-add_logk extra", "composite"),
    ],
)
def test_bad_solid(dat, change, reason):
    dat.write_text(DAT.replace("-Vm 36.9", change))
    with pytest.raises(ValueError, match=reason):
        adapter.phreeqc(dat, solids=["Calcite"], **COMMON)


@pytest.mark.parametrize(
    "equation,reason",
    [
        ("CaCO3 = Ca+2 + CO3-", "unmapped"),
        ("CaCO3 = Ca+2 + 2CO3-2", "unbalanced"),
        ("CaCO3 = Ca+2 + CO3-2 + e-", "redox"),
        ("CaCO3 = Ca+2 + SO4-2", "unbalanced"),
        ("CaCO3 = 0Ca+2 + CO3-2", "positive"),
    ],
)
def test_bad_reaction(dat, equation, reason):
    dat.write_text(DAT.replace("CaCO3 = CO3-- + Ca++", equation))
    with pytest.raises(ValueError, match=reason):
        adapter.phreeqc(dat, solids=["Calcite"], **COMMON)


def test_isothermal_and_missing(dat):
    dat.write_text("PHASES\nSalt\nNaCl = Na+ + Cl-\n-Vm 27\nlog_k 1")
    with pytest.raises(ValueError, match="delta_h"):
        adapter.phreeqc(dat, solids=["Salt"], **COMMON)
    law = adapter.phreeqc(
        dat, solids=["Salt"], valid_K=[298.15] * 2, reference_pressure_Pa=101325
    )["solids"][0]["dissolution"]
    assert adapter.ln_k(law, 298.15) == math.log(10)
    with pytest.raises(ValueError, match="outside"):
        adapter.ln_k(law, 300)
    dat.write_text(dat.read_text().replace("log_k 1", ""))
    with pytest.raises(ValueError, match="analytic"):
        adapter.phreeqc(dat, solids=["Salt"], **COMMON)


def test_fail_closed(dat, monkeypatch):
    with pytest.raises(ValueError, match="pressure"):
        adapter.phreeqc(
            dat, solids=["Calcite"], reference_pressure_Pa=100000, valid_K=WINDOW
        )
    with pytest.raises(ValueError, match="calorics"):
        adapter.phreeqc(dat, solids=["Calcite"], include_solid_calorics=True, **COMMON)
    dat.write_text(DAT.replace("55.8 kJ", "55.8 eV"))
    with pytest.raises(ValueError, match="units"):
        adapter.phreeqc(dat, reactions=[WATER], **COMMON)
    monkeypatch.setitem(sys.modules, "reaktoro", None)
    with pytest.raises(ImportError, match="optional reaktoro"):
        adapter.reaktoro_packet(database_name="pitzer.dat", ln_k_tol=1e-10, **COMMON)


def test_cli(dat, tmp_path):
    subprocess.run(
        [
            sys.executable,
            "-S",
            str(ROOT / "data/tools/thermochemistry_adapter.py"),
            "phreeqc",
            str(dat),
            "--valid-k",
            "298.15",
            "333.15",
            "--reference-pressure-pa",
            "101325",
            "--solid",
            "Calcite",
            "--output-root",
            str(tmp_path),
            "--packet-id",
            "demo",
            "--packet-version",
            "1",
        ],
        check=True,
    )
    assert validate_packet(tmp_path / "demo/1/packet.toml") == []
    assert _read(tmp_path / "demo/1")["solids"][0]["solid_id"] == "calcite"


@pytest.mark.parametrize(
    "kind,name,pressure,tol",
    [
        ("PhreeqcDatabase", "pitzer.dat", 101325.0, 1e-12),
        ("SupcrtDatabase", "supcrtbl", 100000.0, 1e-6),
    ],
)
def test_live_round_trip(tmp_path, kind, name, pressure, tol):
    rkt = pytest.importorskip("reaktoro")
    db = getattr(rkt, kind)(name)
    pitzer = name == "pitzer.dat"
    solids = SOLIDS + ([GYPSUM] if pitzer else [])
    water = "H2O" if pitzer else "H2O(aq)"
    # Independent signed contractions in formula-unit order.
    stoich = [
        {"Calcite": -1, "Ca+2": 1, "CO3-2": 1},
        {"Halite": -1, "Na+": 1, "Cl-": 1},
        {"Sylvite": -1, "K+": 1, "Cl-": 1},
        {"Anhydrite": -1, "Ca+2": 1, "SO4-2": 1},
    ]
    if pitzer:
        stoich.append({"Gypsum": -1, "Ca+2": 1, "SO4-2": 1, "H2O": 2})
    stoich.extend([{"CO3-2": -1, "H+": -1, "HCO3-": 1}, {water: -1, "H+": 1, "OH-": 1}])
    packet = adapter.reaktoro_packet(
        database_kind=kind,
        database_name=name,
        database=db if pitzer else None,
        solids=solids,
        reactions=[CARBON, f"{water} = H+ + OH-"],
        reference_pressure_Pa=pressure,
        valid_K=WINDOW,
        ln_k_tol=tol,
    )
    root = adapter.emit_packet(packet, tmp_path, "live", 1)
    assert validate_packet(root / "packet.toml") == []
    records = _read(root)["solids"] + _read(root, "reactions")["reactions"]
    errors = []
    sat = []
    for record, terms in zip(records, stoich, strict=True):
        law = record.get("dissolution", record)
        for T in _temperatures():
            expected = -sum(
                n * float(db.species(k).props(T, pressure).G0) for k, n in terms.items()
            ) / (R * T)
            errors.append(abs(adapter.ln_k(law, T) - expected))
            if "solid_id" in record:
                v = float(db.species(next(iter(terms))).props(298.15, pressure).V0)
                sat.append(
                    abs(
                        adapter.saturation_reference(record, T, 5e6)
                        - (expected + v * (5e6 - pressure) / (R * T))
                    )
                )
    print(name, max(errors), max(sat))
    assert max(errors + sat) < tol


def test_live_refusals():
    rkt = pytest.importorskip("reaktoro")
    options = dict(
        database=rkt.PhreeqcDatabase("pitzer.dat"),
        database_name="pitzer.dat",
        valid_K=WINDOW,
        solids=SOLIDS,
    )
    with pytest.raises(ValueError, match="pressure"):
        adapter.reaktoro_packet(**options, reference_pressure_Pa=100000, ln_k_tol=1e-10)
    with pytest.raises(ValueError, match="calorics"):
        adapter.reaktoro_packet(
            **options,
            reference_pressure_Pa=101325,
            ln_k_tol=1e-10,
            include_solid_calorics=True,
        )
    with pytest.raises(ValueError, match="ln_k residual"):
        adapter.reaktoro_packet(
            database_kind="SupcrtDatabase",
            database_name="supcrtbl",
            valid_K=WINDOW,
            solids=SOLIDS,
            reference_pressure_Pa=100000,
            ln_k_tol=1e-10,
        )


LIMITS = dict(Cp_J_mol_K=1e-6, H_J_mol=0.02, S_J_mol_K=1e-4, delta_G_J_mol=1e-3)


@pytest.mark.parametrize(
    "kind,name", [("SupcrtDatabase", "supcrtbl"), ("ThermoFunDatabase", "mines16")]
)
def test_live_calorics(tmp_path, kind, name):
    rkt = pytest.importorskip("reaktoro")
    db = getattr(rkt, kind)(name)
    supcrt = name == "supcrtbl"
    equations = SOLIDS if supcrt else SOLIDS[-1:]
    packet = adapter.reaktoro_packet(
        database=db,
        database_name=name,
        valid_K=WINDOW,
        solids=equations,
        reference_pressure_Pa=100000,
        ln_k_tol=1e-6,
        include_solid_calorics=True,
        caloric_tolerances=LIMITS,
    )
    root = adapter.emit_packet(packet, tmp_path, "calorics", 1)
    assert validate_packet(root / "packet.toml") == []
    entropies = dict(Halite=72.10, Calcite=92.50, Sylvite=82.60, Anhydrite=106.90)
    errors, sat = [], []
    solids = _read(root)["solids"]
    for solid, equation in zip(solids, equations, strict=True):
        mineral, _, cation, _, anion = equation.split()
        species = db.species(mineral)
        d = packet["locators"]["records"][solid["solid_id"]]["diagnostics"]
        print(name, mineral, d)
        assert d["entropy_method"] == (
            "autodiff-neg-dG0-dT" if supcrt else "gibbs-helmholtz-integral"
        )
        assert d["entropy_convention"] == "third-law-molar-entropy"
        assert d["anchor_temperature_K"] == 298.15
        if supcrt:
            assert adapter.solid_calorics(solid, 298.15, 1e5)[2] == pytest.approx(
                entropies[mineral], abs=0.01
            )
        ref = species.props(298.15, 1e5)
        for T in _temperatures():
            p = species.props(T, 1e5)
            expected = (
                float(p.G0)
                - sum(float(db.species(k).props(T, 1e5).G0) for k in (cation, anion))
            ) / (R * T)
            errors.append(abs(adapter.ln_k(solid["dissolution"], T) - expected))
            sat.append(
                abs(
                    adapter.saturation_reference(solid, T, 5e6)
                    - (expected + float(ref.V0) * 4.9e6 / (R * T))
                )
            )
            cp, h, s, g = adapter.solid_calorics(solid, T, 1e5)
            assert abs(cp - float(p.Cp0)) <= LIMITS["Cp_J_mol_K"]
            assert abs(h - float(p.H0)) <= LIMITS["H_J_mol"]
            assert (
                abs(g + d["benson_helgeson_gibbs_offset_J_per_mol"] - float(p.G0))
                <= LIMITS["delta_G_J_mol"]
            )
            if supcrt:
                import autodiff

                assert (
                    abs(s + float(species.props(autodiff.real([T, 1.0]), 1e5).G0[1]))
                    <= LIMITS["S_J_mol_K"]
                )
    print(name, max(errors), max(sat))
    assert max(errors + sat) < 1e-6
    eos = pytest.importorskip("epcsaft.eos")
    for solid in solids:
        assert (
            len(eos.solid_calorics(solid["intervals"], solid["standard_pressure_Pa"]))
            == 1
        )


def test_formula_and_blocks(dat):
    dat.write_text(
        DAT
        + """PHASES
Portlandite
 Ca(OH)2 = Ca+2 + 2OH-
 log_k -5
 delta_h 0
 -Vm 33
Mirabilite
 Na2SO4.10H2O = 2Na+ + SO4-2 + 10H2O
 log_k -1
 delta_h 0
 -Vm 220
END
"""
    )
    packet = adapter.phreeqc(
        dat, solids=["Halite", "Portlandite", "Mirabilite"], **COMMON
    )
    assert len(packet["solids"]) == 3
    assert dict(adapter._atoms("CaMg(CO3)2")) == dict(Ca=1, Mg=1, C=2, O=6)
    for formula in ("Ca(OH2", "CaOH)2", "Ca()2", "Na2SO4..10H2O"):
        with pytest.raises(ValueError):
            list(adapter._atoms(formula))


class ReferenceSolid:
    """Integrable independent Cp = 50 + 0.01 T reference."""

    def props(self, T, P):
        T = float(T)  # Scalar-only source without dual-number propagation.
        h = -410000 + 50 * (T - 298.15) + 0.005 * (T**2 - 298.15**2)
        s = 72 + 50 * math.log(T / 298.15) + 0.01 * (T - 298.15)
        return SimpleNamespace(Cp0=50 + 0.01 * T, H0=h, S0=s, G0=h - T * s)


@pytest.mark.parametrize("field,key", [("G0", "delta_G_J_mol"), ("H0", "H_J_mol")])
def test_corrupt_calorics(field, key):
    class Corrupt(ReferenceSolid):
        def props(self, T, P):
            T = float(T)
            p = super().props(T, P)
            setattr(p, field, getattr(p, field) + (T - 298.15) ** 2)
            return p

    with pytest.raises(adapter.FitError) as caught:
        adapter._calorics(Corrupt(), COMMON, {}, LIMITS)
    d = caught.value.diagnostics
    assert d[key]["max_abs_error"] > 100
    assert d["Cp_J_mol_K"]["max_abs_error"] <= LIMITS["Cp_J_mol_K"]


def _reference_record(dat):
    solid = adapter.phreeqc(dat, solids=["Halite"], **COMMON)["solids"][0]
    solid.update(
        adapter._calorics(
            ReferenceSolid(),
            dict(valid_K=WINDOW, reference_pressure_Pa=100000),
            {},
            LIMITS,
        )
    )
    return solid


def test_shomate(dat):
    solid = _reference_record(dat)
    for T in _temperatures():
        source = ReferenceSolid().props(T, 100000)
        expected = [
            source.Cp0,
            source.H0 + 27.1e-6 * (5e6 - 100000),
            source.S0,
            source.G0 + 27.1e-6 * 1325,
        ]
        assert adapter.solid_calorics(solid, T, 5e6) == pytest.approx(
            expected, rel=1e-10
        )


def test_engine(dat):
    eq = pytest.importorskip("epcsaft.equilibrium")
    from epcsaft.eos import solid_calorics

    solid = _reference_record(dat)
    law = solid["dissolution"]
    poly = eq.ReactionLogPolynomial(
        **law["coefficients"],
        reference_temperature=law["T_ref_K"],
        temperature_min=law["valid_K"][0],
        temperature_max=law["valid_K"][1],
        standard_state_id=law["source_basis"],
    )
    ref = eq.ReactionReference(
        eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution,
        law["reference_pressure_Pa"],
    )
    model = eq.Solid(
        solid["solid_id"],
        formula=solid["formula"],
        correlation=poly,
        reference=ref,
        molar_volume_m3_per_mol=solid["molar_volume_m3_per_mol"],
    )
    assert model.formula == solid["formula"]
    assert len(solid_calorics(solid["intervals"], solid["standard_pressure_Pa"])) == 1


@pytest.mark.parametrize(
    "units,value", [("J", 4184), ("cal", 1000), ("kcal", 1), ("kJ", 4.184)]
)
def test_fractional_reaction_and_units(dat, units, value):
    equation = "H2O = H2 + 0.5 O2"
    dat.write_text(f"SOLUTION_SPECIES\n{equation}\nlog_k 3; delta_h {value} {units}\n")
    packet = adapter.phreeqc(
        dat,
        reactions=[equation],
        species_map={"H2": "hydrogen", "O2": "oxygen"},
        **COMMON,
    )
    (law,) = packet["reactions"]
    assert law["stoichiometry"] == {"water": -1, "hydrogen": 1, "oxygen": 0.5}
    assert adapter.reaction_enthalpy(law, 321) == pytest.approx(4184, rel=1e-12)


def test_live_cli(tmp_path):
    rkt = pytest.importorskip("reaktoro")
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "data/tools/thermochemistry_adapter.py"),
            "reaktoro",
            "pitzer.dat",
            "--database-kind",
            "PhreeqcDatabase",
            "--valid-k",
            "298.15",
            "333.15",
            "--reference-pressure-pa",
            "100000",
            "--align-pressure",
            "--ln-k-tol",
            "1e-8",
            "--solid",
            SOLIDS[1],
            "--output-root",
            str(tmp_path),
            "--packet-id",
            "live",
            "--packet-version",
            "1",
        ],
        check=True,
    )
    root = tmp_path / "live/1"
    assert validate_packet(root / "packet.toml") == []
    law = _read(root)["solids"][0]["dissolution"]
    db = rkt.PhreeqcDatabase("pitzer.dat")
    expected = sum(
        n * float(db.species(k).props(320, 100000).G0)
        for k, n in [("Halite", 1), ("Na+", -1), ("Cl-", -1)]
    ) / (R * 320)
    assert adapter.ln_k(law, 320) == pytest.approx(expected, abs=1e-8, rel=0)
