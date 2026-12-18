"""Materialize selected standard states locally. No database is distributed.

Select PHREEQC phases by name and solution reactions by source equation.
For Reaktoro supply equations with exact database names (e.g. --solid
'Halite = Na+ + Cl-'). Temperatures are kelvin, pressures Pa. The caller
owns the comparison interval and rights to use the source. Extracted laws
stay on the water molality basis. Density transfer requires an Engine state.
"""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .validate_packets import validate_packet
else:
    from validate_packets import validate_packet

R = 8.31446261815324
LN10 = math.log(10)
BASIS = "molality-infinite-dilution"
SPECIES = {
    "H2O": "water",
    "H2O(aq)": "water",
    "H+": "hydrogen-cation",
    "OH-": "hydroxide-anion",
    "Na+": "sodium-cation",
    "K+": "potassium-cation",
    "Li+": "lithium-cation",
    "Ca+2": "calcium-cation",
    "Mg+2": "magnesium-cation",
    "Cl-": "chloride-anion",
    "CO3-2": "carbonate-anion",
    "HCO3-": "bicarbonate-anion",
    "CO2": "carbon-dioxide",
    "CO2(aq)": "carbon-dioxide",
    "SO4-2": "sulfate-anion",
    "HSO4-": "bisulfate-anion",
}
NUMBER = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"


def _finite(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("nonfinite thermochemistry")
    return value


def _positive(value):
    if _finite(value) <= 0:
        raise ValueError("expected positive value")
    return float(value)


def _domain(valid_K, T_ref_K, reference_pressure_Pa, expected):
    lo, hi = map(_positive, valid_K)
    if hi < lo or _positive(reference_pressure_Pa) != expected:
        raise ValueError("invalid domain or mismatched reference pressure")
    return dict(
        source_basis=BASIS,
        reference_pressure_Pa=reference_pressure_Pa,
        T_ref_K=_positive(T_ref_K),
        valid_K=[lo, hi],
    )


def _basis(T, ref):
    return (1, 1 / T, math.log(T / ref), T, 1 / T**2, T**2)


def ln_k(law, T):
    """Evaluate the source law only on its inclusive interval."""
    lo, hi = law["valid_K"]
    if not lo <= T <= hi:
        raise ValueError("outside valid_K")
    return math.fsum(
        law["coefficients"][k] * v for k, v in zip("abcdef", _basis(T, law["T_ref_K"]))
    )


def reaction_enthalpy(law, T):
    ln_k(law, T)
    if law["valid_K"][0] == law["valid_K"][1]:
        raise ValueError("isothermal law does not establish an enthalpy")
    _, b, c, d, e, f = (law["coefficients"][k] for k in "abcdef")
    return R * T**2 * (-b / T**2 + c / T + d - 2 * e / T**3 + 2 * f * T)


def saturation_reference(solid, T, P, *, ln_k_rho=None, delta_nu=None):
    """Return the source reference, or ASL row with caller-transferred ln K."""
    law = solid["dissolution"]
    base = ln_k(law, T)
    pressure = (
        solid["molar_volume_m3_per_mol"]
        * (_positive(P) - law["reference_pressure_Pa"])
        / (R * T)
    )
    if (ln_k_rho is None) != (delta_nu is None):
        raise ValueError("provide both density ln K and delta_nu")
    if ln_k_rho is not None:
        base = _finite(ln_k_rho) - _finite(delta_nu) * math.log(P / (R * T))
    return base + pressure


def _charge(name):
    match = re.search(r"([+-]+)(\d*)$", name)
    if not match:
        return 0
    signs, n = match.groups()
    if len(set(signs)) != 1 or (n and len(signs) > 1):
        raise ValueError("invalid charge")
    return (1 if signs[0] == "+" else -1) * int(n or len(signs))


def _terms(equation, solid):
    if equation.count("=") != 1:
        raise ValueError("invalid reaction")
    terms = {}
    for sign, side in zip((-1, 1), equation.split("=")):
        for token in re.split(r"\s+\+\s+", side.strip()):
            m = re.fullmatch(rf"({NUMBER})?\s*([A-Za-z][^\s=]*)", token)
            if not m:
                raise ValueError(f"invalid reaction term {token}")
            n, name = m.groups()
            if name.lower() == "e-":
                raise ValueError("unsupported redox electron")
            if name in terms:
                raise ValueError("duplicate reaction species")
            terms[name] = sign * _positive(n or 1)
        if solid and sign == -1 and list(terms.values()) != [-1]:
            raise ValueError("expected one solid formula unit")
    return terms


def _atoms(formula):
    # A dot before a water multiplier denotes hydration even after a subscript.
    for part in re.split(r":|\.(?=\d*H2O$)|(?<!\d)\.|\.(?!\d)", formula):
        factor = re.match(r"\d*", part)[0]
        pos = len(factor)
        stack = [{}]
        while pos < len(part):
            if part[pos] == "(":
                stack.append({})
                pos += 1
                continue
            token = re.compile(r"([A-Z][a-z]?|\))(\d*(?:\.\d+)?)").match(part, pos)
            if not token or (token[1] == ")" and len(stack) == 1):
                raise ValueError(f"unsupported formula {formula}")
            group = stack.pop() if token[1] == ")" else {token[1]: 1}
            if not group:
                raise ValueError(f"empty group in {formula}")
            multiplier = _positive(token[2] or 1)
            for atom, count in group.items():
                stack[-1][atom] = stack[-1].get(atom, 0) + multiplier * count
            pos = token.end()
        if len(stack) != 1 or not stack[0]:
            raise ValueError(f"unsupported formula {formula}")
        for atom, count in stack[0].items():
            yield atom, _positive(factor or 1) * count


def _formula(terms, solid, species_map, formulas):
    mapping = SPECIES | (species_map or {})
    result = {}
    balances = {}
    for i, (name, n) in enumerate(terms.items()):
        formula = formulas.get(name, name).removesuffix("(aq)")
        charge = _charge(formula)
        if solid and i == 0:
            if charge:
                raise ValueError("charged solid")
        else:
            canonical = re.sub(
                r"(\+{2,}|-{2,})$", lambda m: m[0][0] + str(len(m[0])), name
            )
            key = mapping.get(name, mapping.get(canonical))
            if not key or key in result:
                raise ValueError(f"unmapped or ambiguous species {name}")
            result[key] = n
        balances["charge"] = balances.get("charge", 0) + charge * n
        for atom, count in _atoms(re.sub(r"[+-]+\d*$", "", formula)):
            balances[atom] = balances.get(atom, 0) + n * count
    if any(abs(v) > 1e-12 for v in balances.values()):
        raise ValueError(f"unbalanced reaction {balances}")
    return result


def parse_phreeqc(path):
    """Index rows without interpreting unselected laws, including redox rows."""
    raw = Path(path).read_bytes()
    masters, phases, reactions = {}, {}, {}
    section = row = continuation = None
    lines = enumerate(raw.decode("utf-8-sig").splitlines(), 1)
    for line, text in (
        (i, part.strip())
        for i, line_text in lines
        for part in line_text.partition("#")[0].split(";")
    ):
        if not text:
            continue
        words = text.split()
        key = words[0].upper()
        if key == "END":
            section = row = continuation = None
            continue
        if key in {
            "PHASES",
            "SOLUTION_SPECIES",
            "SOLUTION_MASTER_SPECIES",
            "PITZER",
            "SIT",
            "EXCHANGE_SPECIES",
            "EXCHANGE_MASTER_SPECIES",
            "SURFACE_MASTER_SPECIES",
            "SURFACE_SPECIES",
            "RATES",
            "NAMED_EXPRESSIONS",
            "CALCULATE_VALUES",
            "ISOTOPES",
            "ISOTOPE_RATIOS",
            "ISOTOPE_ALPHAS",
            "GAS_BINARY_PARAMETERS",
            "LLNL_AQUEOUS_MODEL_PARAMETERS",
            "SOLUTION",
            "KINETICS",
        }:
            section, row, continuation = key, None, None
            continue
        if section == "SOLUTION_MASTER_SPECIES":
            if len(words) >= 2:
                masters[words[0]] = dict(species=words[1], line=line)
            continue
        if section not in ("PHASES", "SOLUTION_SPECIES"):
            continue
        if continuation and re.fullmatch(rf"[+-]?{NUMBER}", words[0]):
            continuation["values"].extend(w for w in words if w != "\\")
            continuation["lines"].append(line)
            continue
        continuation = None
        if "=" in text:
            if section == "SOLUTION_SPECIES":
                row = dict(declaration_line=line)
                reactions.setdefault(" ".join(words), []).append(row)
            if row is None or "equation" in row:
                raise ValueError(f"missing phase name at {line}")
            row.update(equation=text, reaction_line=line)
            continue
        field = key.lower().lstrip("-")
        if field in {"analytic", "analytical_expression", "a_e", "analytical"}:
            field = "analytic"
        if field in {"analytic", "log_k", "delta_h", "vm", "add_logk", "add_constant"}:
            if row is None:
                continue
            if field in row:
                row["duplicate"] = field
            row[field] = dict(lines=[line], values=[w for w in words[1:] if w != "\\"])
            if field == "analytic":
                continuation = row[field]
        elif section == "PHASES" and not text.startswith("-") and len(words) == 1:
            row = dict(declaration_line=line)
            phases.setdefault(text, []).append(row)
    return dict(
        database_name=Path(path).name,
        sha256=hashlib.sha256(raw).hexdigest(),
        masters=masters,
        phases=phases,
        reactions=reactions,
    )


def _convert(row, domain):
    ref = domain["T_ref_K"]
    if {"duplicate", "add_logk", "add_constant"} & row.keys():
        raise ValueError("unsupported composite or duplicate law")
    if "analytic" in row:
        values = list(map(_finite, row["analytic"]["values"]))
        if not 1 <= len(values) <= 6:
            raise ValueError("expected A1 through A6")
        a, b, c, d, e, f = values + [0.0] * (6 - len(values))
        return [LN10 * a + d * math.log(ref), LN10 * c, d, LN10 * b, LN10 * e, LN10 * f]
    if "log_k" not in row or ref != 298.15:
        raise ValueError("requires analytic or log_k at 298.15 K")
    (logk,) = row["log_k"]["values"]
    h = 0.0
    if "delta_h" in row:
        value, *units = row["delta_h"]["values"]
        scale = {"kj": 1000, "kcal": 4184, "j": 1, "cal": 4.184}.get(
            " ".join(units).lower().removesuffix("/mol") or "kj"
        )
        if scale is None:
            raise ValueError("unknown delta_h units")
        h = _finite(value) * scale / R
    elif domain["valid_K"] != [ref, ref]:
        raise ValueError("non-isothermal log_k requires delta_h")
    return [LN10 * _finite(logk) + h / ref, -h, 0.0, 0.0, 0.0, 0.0]


def _packet(domain, source):
    return dict(
        solids=[],
        reactions=[],
        locators=dict(
            **domain,
            standard_molality_mol_per_kg=1.0,
            solvent="water",
            gas_constant_J_per_mol_K=R,
            source=source,
            records={},
        ),
    )


def _append(
    packet, name, solid, formula, domain, coeff, row, volume=None, calorics=None
):
    records = packet["locators"]["records"]
    if not name or name in records:
        raise ValueError("missing or duplicate selection")
    row["component_stoichiometry"] = formula
    records[name] = row
    law = dict(
        **domain,
        form="reaction_constant_ln_polynomial",
        coefficients=dict(zip("abcdef", map(_finite, coeff), strict=True)),
    )
    if solid:
        packet["solids"].append(
            dict(
                solid_id=name,
                formula=formula,
                molar_volume_m3_per_mol=_positive(volume),
                dissolution=law,
                **(calorics or {}),
            )
        )
    else:
        packet["reactions"].append(
            dict(reaction_id=name, stoichiometry=formula, **law, provenance=name)
        )


def phreeqc(
    path,
    *,
    valid_K,
    reference_pressure_Pa,
    solids=(),
    reactions=(),
    species_map=None,
    T_ref_K=298.15,
    include_solid_calorics=False,
):
    if include_solid_calorics:
        raise ValueError("PHREEQC lacks absolute calorics")
    domain = _domain(valid_K, T_ref_K, reference_pressure_Pa, 101325.0)
    data = parse_phreeqc(path)
    packet = _packet(
        domain,
        dict(
            database_kind="PHREEQC",
            database_name=data["database_name"],
            sha256=data["sha256"],
        ),
    )
    for solid, selection in [(True, solids), (False, reactions)]:
        for label in selection:
            rows = data["phases" if solid else "reactions"].get(
                " ".join(label.split()), []
            )
            if len(rows) != 1 or "equation" not in rows[0]:
                raise ValueError(f"missing or ambiguous source row {label}")
            row = rows[0]
            terms = _terms(row["equation"], solid)
            formula = _formula(terms, solid, species_map, {})
            volume = None
            if solid:
                if label.lower().endswith("(g)"):
                    raise ValueError("gas is not a pure solid")
                if "vm" not in row or len(row["vm"]["values"]) != 1:
                    raise ValueError("solid requires scalar -Vm")
                volume = _positive(row["vm"]["values"][0]) * 1e-6
            row["source_label"] = label
            row["conversion"] = (
                "analytic"
                if "analytic" in row
                else "van't Hoff"
                if "delta_h" in row
                else "isothermal"
            )
            row["master_lines"] = {
                k: v["line"]
                for k, v in data["masters"].items()
                if v["species"] in terms
            }
            _append(
                packet,
                label.lower() if solid else label,
                solid,
                formula,
                domain,
                _convert(row, domain),
                row,
                volume,
            )
    return packet


def _dot(x, y):
    return math.fsum(a * b for a, b in zip(x, y, strict=True))


def _fit(rows, y):
    """QR with column scaling and reorthogonalization for narrow intervals."""
    q = []
    columns = []
    for column in zip(*rows, strict=True):
        scale = math.sqrt(_dot(column, column))
        v = [x / scale for x in column]
        projections = [0.0] * len(q)
        for _ in range(2):
            for j, u in enumerate(q):
                p = _dot(u, v)
                projections[j] += p
                v = [x - p * z for x, z in zip(v, u)]
        norm = math.sqrt(_dot(v, v))
        if norm <= len(y) * math.ulp(1.0):
            raise ValueError("rank deficient fit")
        q.append([x / norm for x in v])
        columns.append([p * scale for p in projections + [norm]])
    x = [0.0] * len(q)
    for i in reversed(range(len(q))):
        x[i] = (
            _dot(q[i], y)
            - math.fsum(columns[j][i] * x[j] for j in range(i + 1, len(q)))
        ) / columns[i][i]
    return x


def _grid(domain):
    lo, hi = domain["valid_K"]
    if lo == hi:
        return [lo], [lo]
    return (
        [lo + (hi - lo) * (1 - math.cos(math.pi * i / 32)) / 2 for i in range(33)],
        [lo + (hi - lo) * i / 128 for i in range(129)],
    )


class FitError(ValueError):
    """Keep all observed residuals, including those that missed admission."""

    def __init__(self, diagnostics):
        self.diagnostics = diagnostics
        super().__init__(
            ", ".join(
                f"{key} residual {item['max_abs_error']} exceeds {item['tolerance']}"
                for key, item in diagnostics.items()
                if isinstance(item, dict) and item["max_abs_error"] > item["tolerance"]
            )
        )


def _verify(diagnostics, errors, limits):
    if not errors.keys() <= limits.keys():
        raise ValueError("missing explicit fit tolerances")
    for key, values in errors.items():
        diagnostics[key] = dict(
            max_abs_error=max(abs(_finite(e)) for e in values),
            tolerance=_positive(limits[key]),
        )
    if any(
        diagnostics[k]["max_abs_error"] > diagnostics[k]["tolerance"] for k in errors
    ):
        raise FitError(diagnostics)


def _shomate(T, coeff):
    a, b, c, d, e, f, g, _ = coeff
    t = T / 1000
    return (
        a + b * t + c * t**2 + d * t**3 + e / t**2,
        1000 * (a * t + b * t**2 / 2 + c * t**3 / 3 + d * t**4 / 4 - e / t + f),
        a * math.log(t) + b * t + c * t**2 / 2 + d * t**3 / 3 - e / (2 * t**2) + g,
    )


def solid_calorics(solid, T, P):
    (interval,) = solid["intervals"]
    if not interval["lower_K"] <= T <= interval["upper_K"]:
        raise ValueError("outside caloric interval")
    cp, h, s = _shomate(T, interval["coefficients"])
    v = solid["molar_volume_m3_per_mol"]
    p0 = solid["dissolution"]["reference_pressure_Pa"]
    rec = solid["standard_pressure_Pa"]
    return cp, h + v * (_positive(P) - rec), s, h - T * s + v * (p0 - rec)


def _calorics(species, domain, diagnostics, tolerances):
    fit, check = _grid(domain)
    pressure = domain["reference_pressure_Pa"]

    def sample(T):
        p = species.props(T, pressure)
        if any(getattr(p, k, None) is None for k in ("Cp0", "H0", "S0", "G0")):
            raise ValueError("missing solid calorics")
        return _positive(p.Cp0), _finite(p.H0), _finite(p.S0), _finite(p.G0)

    if len(fit) == 1:
        raise ValueError("calorics require an interval")
    rows = [(1, t, t**2, t**3, t**-2) for t in (T / 1000 for T in fit)]
    coeff = _fit(rows, [sample(T)[0] for T in fit]) + [0.0, 0.0, 0.0]
    lo, hi = domain["valid_K"]
    ref = domain.get("T_ref_K", lo)
    anchor = 298.15 if lo <= 298.15 <= hi else ref if lo <= ref <= hi else lo
    _, h0, _, g0 = sample(anchor)
    coeff[5] = (h0 - _shomate(anchor, coeff)[1]) / 1000
    coeff[7] = _shomate(298.15, coeff)[1] / 1000
    _, ha, sa = _shomate(anchor, coeff)

    def entropy(T):
        return -_finite(species.props(autodiff.real([T, 1.0]), pressure).G0[1])

    try:
        import autodiff

        exact = entropy(anchor)
    except (ImportError, TypeError, AttributeError, IndexError):
        exact = None
    if exact:
        coeff[6] = exact - sa
    else:
        # Benson-Helgeson G0 differs from H - TS by a constant. Fit only
        # the entropy integration constant against Gibbs increments.
        def increment(T):
            _, h, s = _shomate(T, coeff)
            return (h - ha) - (T * s - anchor * sa) - (sample(T)[3] - g0)

        dt = [T - anchor for T in fit]
        coeff[6] = _dot(dt, [increment(T) for T in fit]) / _dot(dt, dt)

    ga = ha - anchor * (sa + coeff[6])
    diagnostics.update(
        entropy_method="autodiff-neg-dG0-dT" if exact else "gibbs-helmholtz-integral",
        entropy_convention="third-law-molar-entropy",
        anchor_temperature_K=anchor,
        benson_helgeson_gibbs_offset_J_per_mol=g0 - ga,
    )
    errors = dict(Cp_J_mol_K=[], H_J_mol=[], delta_G_J_mol=[])
    # Reaktoro's apparent S0 = (H0 - G0)/T includes the elemental offset.
    direct = not type(species).__module__.startswith("reaktoro.") or abs(
        sample(anchor)[2] - (sa + coeff[6])
    ) <= tolerances.get("S_J_mol_K", 0)
    for T in fit + check:
        cp, h, s = _shomate(T, coeff)
        cp0, h0, s0, g = sample(T)
        errors["Cp_J_mol_K"].append(cp - cp0)
        errors["H_J_mol"].append(h - h0)
        errors["delta_G_J_mol"].append((h - T * s - ga) - (g - g0))
        if exact or (
            direct and abs(h0 - T * s0 - g) <= tolerances.get("delta_G_J_mol", 0)
        ):
            errors.setdefault("S_J_mol_K", []).append(s - (entropy(T) if exact else s0))
    _verify(diagnostics, errors, tolerances)
    return dict(
        standard_pressure_Pa=pressure,
        intervals=[dict(lower_K=lo, upper_K=hi, form="shomate", coefficients=coeff)],
    )


def reaktoro_packet(
    *,
    database_name,
    valid_K,
    reference_pressure_Pa,
    ln_k_tol,
    database=None,
    database_kind=None,
    solids=(),
    reactions=(),
    species_map=None,
    T_ref_K=298.15,
    align_pressure=False,
    include_solid_calorics=False,
    caloric_tolerances=None,
    database_pressure_Pa=None,
):
    """The database name identifies the caller's live instance or embedded source."""
    try:
        import reaktoro as rkt
    except ImportError as exc:
        raise ImportError(
            "install optional reaktoro to read a Reaktoro database"
        ) from exc
    if not database_name.strip():
        raise ValueError("database identity required")
    if database is not None:
        kind = type(database).__name__
        if database_kind and database_kind != kind:
            raise ValueError("database kind mismatch")
        database_kind = kind
    pressures = {
        "PhreeqcDatabase": 101325.0,
        "SupcrtDatabase": 100000.0,
        "ThermoFunDatabase": 100000.0,
    }
    if (
        database_kind in pressures
        and database_pressure_Pa is not None
        and database_pressure_Pa != pressures[database_kind]
    ):
        raise ValueError("database pressure contradicts source convention")
    if database_kind == "Database" and database_pressure_Pa is not None:
        pressures["Database"] = _positive(database_pressure_Pa)
    if database_kind not in pressures:
        raise ValueError("unsupported database or missing declared pressure")
    expected = pressures[database_kind]
    domain = _domain(
        valid_K,
        T_ref_K,
        reference_pressure_Pa,
        reference_pressure_Pa if align_pressure else expected,
    )
    if include_solid_calorics and database_kind not in (
        "SupcrtDatabase",
        "ThermoFunDatabase",
    ):
        raise ValueError("unverified absolute solid calorics")
    if database is None:
        database = (
            rkt.Database.local(database_name)
            if database_kind == "Database"
            else getattr(rkt, database_kind)(database_name)
        )
    source = dict(
        database_kind=database_kind,
        database_name=database_name,
        reaktoro_version=rkt.__version__,
        database_pressure_Pa=expected,
        aligned_pressure=align_pressure,
    )
    if Path(database_name).is_file():
        source["sha256"] = hashlib.sha256(Path(database_name).read_bytes()).hexdigest()
    packet = _packet(domain, source)
    fit, check = _grid(domain)
    pressure = reference_pressure_Pa
    for solid, selection in [(True, solids), (False, reactions)]:
        for equation in selection:
            terms = _terms(equation, solid)
            species = {name: database.species(name) for name in terms}
            first = next(iter(species))
            for name, s in species.items():
                states = (
                    (rkt.AggregateState.Solid, rkt.AggregateState.CrystallineSolid)
                    if solid and name == first
                    else (rkt.AggregateState.Aqueous,)
                )
                if s.aggregateState() not in states:
                    raise ValueError(f"unsupported standard state {name}")
            formulas = {name: str(s.formula()) for name, s in species.items()}
            formula = _formula(terms, solid, species_map, formulas)
            samples = [
                -math.fsum(
                    n * _finite(species[name].props(T, pressure).G0)
                    for name, n in terms.items()
                )
                / (R * T)
                for T in fit + check
            ]
            rows = [_basis(T, T_ref_K) for T in fit + check]
            coeff = (
                _fit(rows[: len(fit)], samples[: len(fit)])
                if len(fit) > 1
                else [samples[0]] + [0.0] * 5
            )
            diagnostics = dict(
                fit_points=len(fit),
                verification_points=len(check),
                method="Chebyshev-Lobatto QR, uniform verification grid"
                if len(fit) > 1
                else "isothermal",
            )
            _verify(
                diagnostics,
                {"ln_k": (_dot(row, coeff) - v for row, v in zip(rows, samples))},
                {"ln_k": ln_k_tol},
            )
            row = dict(
                equation=equation,
                stoichiometry=terms,
                formulas=formulas,
                ln_k_samples_sha256=hashlib.sha256(
                    json.dumps(samples).encode()
                ).hexdigest(),
                diagnostics=diagnostics,
            )
            volume = calorics = None
            if solid:
                volume = getattr(species[first].props(T_ref_K, pressure), "V0", None)
                if volume is None:
                    raise ValueError("missing solid volume")
                if include_solid_calorics:
                    if not caloric_tolerances:
                        raise ValueError("explicit caloric tolerances required")
                    calorics = _calorics(
                        species[first], domain, diagnostics, caloric_tolerances
                    )
            _append(
                packet,
                first.lower() if solid else equation,
                solid,
                formula,
                domain,
                coeff,
                row,
                volume,
                calorics,
            )
    return packet


def emit_packet(packet, output_root, packet_id, packet_version):
    """Validate in a staging directory and publish a new immutable version."""
    version = str(packet_version)
    if not all(
        re.fullmatch("[A-Za-z0-9][A-Za-z0-9._-]*", s) for s in (packet_id, version)
    ):
        raise ValueError("unsafe packet identity")
    loc = packet["locators"]
    source = loc["source"]
    if not loc["records"]:
        raise ValueError("no selected records")
    payloads = {"sources/source-locators.json": loc}
    if packet["solids"]:
        payloads["parameters/parameters.json"] = dict(
            schema="pure-solid-caloric-records",
            schema_version=2,
            solids=packet["solids"],
        )
    if packet["reactions"]:
        payloads["parameters/reactions.json"] = dict(
            schema="reaction-equilibrium-records",
            schema_version=1,
            reactions=packet["reactions"],
            **{k: v for k, v in loc.items() if k not in ("source", "records")},
        )
    base = Path(output_root) / packet_id
    target = base / version
    if base.is_symlink() or target.exists() or target.is_symlink():
        raise FileExistsError(target)
    base.mkdir(parents=True, exist_ok=True)
    use = "Local extract subject to original database terms. No redistribution rights asserted."
    lo, hi = loc["valid_K"]

    def table(values):
        return "".join(
            f"{k} = {json.dumps(v, ensure_ascii=False, allow_nan=False)}\n"
            for k, v in values.items()
        )

    manifest = table(
        dict(
            schema_version=2,
            packet_id=packet_id,
            packet_version=version,
            title=f"{packet_id} standard states",
            description="Source-basis equilibrium constants and selected solid properties.",
            license_or_use_basis=use,
            tolerance_rationale="Direct conversions use roundoff. Sampled fits use caller absolute limits in source-locators.json, not experimental uncertainties.",
        )
    )
    manifest += "\n[[sources]]\n" + table(
        dict(
            source_id="database",
            citation=f"{source['database_kind']} {source['database_name']}",
            use_basis=use,
            **source,
        )
    )
    manifest += "\n[[domains]]\n" + table(
        dict(
            domain_id="selected",
            temperature_min=lo,
            temperature_max=hi,
            temperature_unit="kelvin",
            reference_pressure_Pa=loc["reference_pressure_Pa"],
            description="Caller-selected interval at fixed reference pressure. Solid pressure correction uses constant volume.",
        )
    )
    with TemporaryDirectory(dir=base) as stage:
        root = Path(stage) / packet_id / version
        for path, payload in payloads.items():
            file = root / path
            file.parent.mkdir(parents=True, exist_ok=True)
            raw = (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode()
            file.write_bytes(raw)
            manifest += "\n[[files]]\n" + table(
                dict(
                    path=path,
                    role="source" if path.startswith("sources/") else "parameters",
                    media_type="application/json",
                    sha256=hashlib.sha256(raw).hexdigest(),
                    source_refs=["database"],
                    domain_refs=["selected"],
                    units_basis="ln K, 1 mol/kg water, pure water and solid activity references, K, Pa, m3/mol. Raw PHREEQC log10 K and cm3/mol. Shomate t = T/1000, kJ/mol and J/(mol K).",
                )
            )
        file = root / "packet.toml"
        file.write_text(manifest, encoding="utf-8")
        errors = validate_packet(file)
        if errors:
            raise ValueError(errors)
        root.rename(target)
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for mode in ("phreeqc", "reaktoro"):
        sub = modes.add_parser(mode)
        sub.add_argument("database")
        sub.add_argument(
            "--solid",
            action="append",
            default=[],
            help="phase name (.dat) or dissolution equation (Reaktoro)",
        )
        sub.add_argument(
            "--reaction", action="append", default=[], help="source equation"
        )
        sub.add_argument(
            "--species-map",
            type=json.loads,
            help="JSON object mapping species to component IDs",
        )
        sub.add_argument("--valid-k", type=float, nargs=2, required=True)
        sub.add_argument("--reference-pressure-pa", type=float, required=True)
        sub.add_argument("--t-ref-k", type=float, default=298.15)
        sub.add_argument("--output-root", required=True)
        sub.add_argument("--packet-id", required=True)
        sub.add_argument("--packet-version", required=True)
        if mode == "reaktoro":
            sub.add_argument("--database-kind", required=True)
            sub.add_argument("--database-pressure-pa", type=float)
            sub.add_argument(
                "--align-pressure",
                action="store_true",
                help="sample database at requested pressure",
            )
            sub.add_argument("--ln-k-tol", type=float, required=True)
            sub.add_argument(
                "--caloric-tolerances",
                nargs=4,
                type=float,
                metavar=("CP", "H", "S", "DELTA_G"),
                help="include Shomate with SI limits on Cp, H, S and Gibbs increments from the anchor",
            )
    args = parser.parse_args()
    common = dict(
        valid_K=args.valid_k,
        T_ref_K=args.t_ref_k,
        reference_pressure_Pa=args.reference_pressure_pa,
        solids=args.solid,
        reactions=args.reaction,
        species_map=args.species_map,
    )
    try:
        if args.mode == "phreeqc":
            packet = phreeqc(args.database, **common)
        else:
            tolerances = args.caloric_tolerances
            packet = reaktoro_packet(
                database_kind=args.database_kind,
                database_name=args.database,
                ln_k_tol=args.ln_k_tol,
                align_pressure=args.align_pressure,
                database_pressure_Pa=args.database_pressure_pa,
                include_solid_calorics=bool(tolerances),
                caloric_tolerances=dict(
                    zip(
                        ("Cp_J_mol_K", "H_J_mol", "S_J_mol_K", "delta_G_J_mol"),
                        tolerances or [],
                    )
                ),
                **common,
            )
        print(
            emit_packet(packet, args.output_root, args.packet_id, args.packet_version)
        )
    except (ImportError, ValueError, OSError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
