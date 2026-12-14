#!/usr/bin/env python3
"""Structural rules for the native Engine and the public Python surface."""

from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
import sys
from pathlib import Path

from diffstat import architecture
from native_exports import NativeExports, export_self_test
from native_reuse import classify, inspect, self_test, table

ROOT = Path(__file__).resolve().parent.parent
NATIVE = ROOT / "engine" / "native"
MESON = ROOT / "engine" / "meson.build"

# Include direction: a layer may include itself and anything below it.
RANK = {name: index for index, name in enumerate(architecture("layers", ROOT))}

# Names that may only be defined in core/physical_constants.hpp. The tree
# this replaces had fifteen definitions of the gas constant.
CATEGORY_ONE = {
    "GAS_CONSTANT_J_PER_MOL_K",
    "BOLTZMANN_J_PER_K",
    "AVOGADRO_PER_MOL",
    "ELEMENTARY_CHARGE_C",
    "VACUUM_PERMITTIVITY_F_PER_M",
    "SPEED_OF_LIGHT_M_PER_S",
    "PI",
    "ANGSTROM_M",
    "DEBYE_C_M",
    "NUMBER_DENSITY_PER_ANGSTROM3",
}
CONSTANTS_HOME = "core/physical_constants.hpp"

# Declared stability requirements consume the existing measure through observations only.
# The options cross worker transport; no fit owns trial search or discovery.
STABILITY_SYMBOLS = ("stability_test", "discover_phases", "StabilityOptions", "stability_measure")
STABILITY_HOMES = {"StabilityOptions": {"observations.hpp"}, "stability_measure": {"observations.cpp"}}

INCLUDE = re.compile(r'^\s*#\s*include\s+"([^"]+)"', re.MULTILINE)
# Unanchored on purpose: a constexpr sharing a name across two translation
# units is drift whether it sits at namespace scope or inside a function.
CONSTEXPR = re.compile(r"\bconstexpr\s+[\w:<>,\s*&]+?\b(\w+)\s*(?:=|\{)")


def sources() -> list[Path]:
    if not NATIVE.is_dir():
        return []
    return sorted(p for p in NATIVE.rglob("*") if p.suffix in {".cpp", ".hpp"})


def layer_of(path: Path) -> str:
    return path.relative_to(NATIVE).parts[0]


def rule_one_archive() -> list[str]:
    if not MESON.is_file():
        return [f"{MESON} is missing"]
    text = MESON.read_text()
    archives = re.findall(r"(\w+)\s*=\s*static_library\s*\(\s*'([^']+)'", text)
    extensions = len(re.findall(r"\bextension_module\s*\(", text))
    bad = []
    if archives != [("nanobind_support", "nanobind_support"), ("epcsaft_private", "epcsaft_native")]:
        bad.append(f"expected one private native archive and nanobind support, found {archives}")
    if extensions != 1:
        bad.append(f"meson.build declares {extensions} extensions, expected 1")
    return bad


def rule_archive_is_python_free(build_dir: Path) -> list[str]:
    build_dir = build_dir.resolve()
    if not build_dir.is_dir():
        return [f"configured build directory does not exist: {build_dir}"]
    if not (build_dir / "meson-info" / "meson-info.json").is_file():
        return [f"not a configured Meson build: {build_dir}"]
    found = sorted(build_dir.glob("libepcsaft_native.a"))
    if len(found) != 1:
        return [f"expected one native archive in {build_dir}, found {found}"]
    out = subprocess.run(
        ["nm", "--defined-only", str(found[0])],
        capture_output=True,
        text=True,
        check=False,
    ).stdout
    leaked = sorted(
        {
            line.split()[-1]
            for line in out.splitlines()
            if line.split() and not line.endswith(":") and re.search(r"^_?Py\w*|pybind11|nanobind", line.split()[-1])
        }
    )
    if leaked:
        return [f"{found[0].name} exports Python symbols: {leaked[:5]}"]
    ninja = (build_dir / "build.ninja").read_text().splitlines()
    def link(name):
        return next((line.split(" |", 1)[0].split()[3:] for line in ninja
                     if line.startswith(f"build {name}: ")), [])
    archive_objects = link("libepcsaft_native.a")
    shared_objects = [word for word in link("libepcsaft_native.so") if word.endswith(".o")]
    if not archive_objects or archive_objects != shared_objects:
        return ["native shared library and private archive do not reuse one PIC object set"]
    meson_info = build_dir / "meson-info"
    test_commands = {test["cmd"][0] for test in json.loads((meson_info / "intro-tests.json").read_text())}
    private_tests = {
        Path(target["filename"][0]).relative_to(build_dir).as_posix()
        for target in json.loads((meson_info / "intro-targets.json").read_text())
        if target["type"] == "executable" and not target["installed"] and target["filename"][0] in test_commands
    }
    support_consumers = []
    for line in ninja:
        if line.startswith("build ") and ": cpp_LINKER " in line:
            output = line.split()[1].removesuffix(":")
            inputs = line.split()[3:]
            if "libnanobind_support.a" in inputs and output != "libcore_export_check.so":  # #41 relink of _core
                support_consumers.append(output)
            if "libepcsaft_native.a" in inputs and output != "libepcsaft_asl.so" and output not in private_tests:
                return [f"private archive used outside ASL and uninstalled native tests: {output}"]
    if len(support_consumers) != 1 or not support_consumers[0].startswith("_core."):
        return [f"nanobind support must link only into _core: {support_consumers}"]
    dynamic = subprocess.check_output(["readelf", "-d", str(build_dir / "libepcsaft_asl.so")], text=True)
    exports = subprocess.check_output(["nm", "-D", "--defined-only", str(build_dir / "libepcsaft_asl.so")], text=True)
    if "libepcsaft_native.so" in dynamic or [line.split()[-1] for line in exports.splitlines()] != ["funcadd_ASL"]:
        return ["ASL private native copy is not localized"]
    if not re.search(r"\(FLAGS_1\).*\bNODELETE\b", dynamic):
        return ["libepcsaft_asl.so can be unloaded while its thread-exit destructors are pending (#343)"]
    return []



# Ipopt's C++ and C names. An Engine function with an Ipopt type in its signature is not Ipopt's own symbol.
IPOPT_SYMBOL = re.compile(r"(?!_ZNK?7epcsaft)\w*?(?<!\d)5Ipopt\d|(?!_Z)\w*Ipopt|ip[a-z]+_$|SetIntermediateCallback$")
MUMPS_ARCHIVES = ("libdmumps_seq.a", "libmumps_common_seq.a", "libpord_seq.a", "libmpiseq_seq.a")
MUMPS_NEEDED = tuple(name[:-2] for name in MUMPS_ARCHIVES)


def _archive_symbols(archives: list[str]) -> set[str]:
    symbols = {"dmumps_c"}
    for archive in archives:
        out = subprocess.check_output(["nm", "-g", "--defined-only", archive], text=True, stderr=subprocess.DEVNULL)
        for line in out.splitlines():
            parts = line.split()
            if len(parts) >= 3 and parts[1] in ("T", "D", "B", "R", "W", "V", "C"):
                symbols.add(parts[2])
    return symbols


def rule_ipopt_is_hidden(build_dir: Path) -> list[str]:
    """Linux images hide Ipopt and, when linked statically, MUMPS (#348)."""
    if sys.platform != "linux":
        return []
    cores = sorted(build_dir.glob("_core.*.so"))
    if len(cores) != 1:
        return [f"expected one _core extension in {build_dir}, found {cores}"]
    dependencies = json.loads((build_dir / "meson-info/intro-dependencies.json").read_text())
    ipopt = next(dep for dep in dependencies if dep["name"] == "ipopt")
    mumps_archives = [arg for arg in ipopt["link_args"] if Path(arg).name in MUMPS_ARCHIVES]
    static_mumps = bool(mumps_archives)
    bad = []
    if static_mumps:
        missing = sorted(set(MUMPS_ARCHIVES) - {Path(arg).name for arg in mumps_archives})
        if missing:
            bad.append(f"static MUMPS link omits {missing}")
    mumps_symbols = _archive_symbols(mumps_archives) if static_mumps else set()
    for image in (build_dir / "libepcsaft_native.so", build_dir / "libepcsaft_asl.so", *cores):
        dynamic = subprocess.check_output(["readelf", "-d", str(image)], text=True)
        for name in re.findall(r"\(NEEDED\).*\[(.*)\]", dynamic):
            # Both Engine images import the mutex owner, which contains no Ipopt code.
            ipopt_needed = "ipopt" in name.lower() and name != "libepcsaft_ipopt_lock.so"
            if ipopt_needed or (static_mumps and name.startswith(MUMPS_NEEDED)):
                bad.append(f"{image.name} needs {name}")
        symbols = subprocess.check_output(["nm", "-D", str(image)], text=True).split("\n")
        names = {line.split()[-1].split("@")[0] for line in symbols if line}
        if static_mumps and (leaked_mumps := sorted(names & mumps_symbols)):
            bad.append(f"{image.name} has {len(leaked_mumps)} dynamic MUMPS symbols: {leaked_mumps[:5]}")
        if leaked := sorted(filter(IPOPT_SYMBOL.match, names)):
            bad.append(f"{image.name} has {len(leaked)} dynamic Ipopt symbols: {leaked[:5]}")
    return bad


def rule_include_direction() -> list[str]:
    bad = []
    for path in sources():
        here = layer_of(path)
        for target in INCLUDE.findall(path.read_text()):
            head = target.split("/")[0]
            if head not in RANK:
                continue  # a sibling header in the same directory
            if RANK[head] > RANK[here]:
                rel = path.relative_to(ROOT)
                bad.append(f"{rel} ({here}) includes {target} ({head}), upward")
    return bad


def rule_regression_stays_below_stability() -> list[str]:
    bad = []
    for path in sources():
        if layer_of(path) != "regression":
            continue
        text = path.read_text()
        for symbol in STABILITY_SYMBOLS:
            if symbol in text and path.name not in STABILITY_HOMES.get(symbol, set()):
                bad.append(f"{path.relative_to(ROOT)} reaches {symbol}")
    return bad


def rule_constants_defined_once() -> list[str]:
    homes: dict[str, list[str]] = {}
    for path in sources():
        rel = str(path.relative_to(NATIVE))
        for name in CONSTEXPR.findall(path.read_text()):
            homes.setdefault(name, []).append(rel)
    bad = []
    for name, files in sorted(homes.items()):
        if len(files) > 1:
            bad.append(f"constexpr {name} defined in {len(files)}: {sorted(files)}")
        if name in CATEGORY_ONE and files != [CONSTANTS_HOME]:
            bad.append(f"category-1 {name} defined outside {CONSTANTS_HOME}: {files}")
    return bad


# A threshold is a decision and belongs in numerical_policy.hpp. Only literals with a
# decimal point or exponent are considered: a bare integer after "<" is a template
# argument (std::array<double, 4>), not a comparison.
THRESHOLD = re.compile(
    r"(?:<=|>=|==|!=|<|>)\s*(\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)"
    r"|(\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)\s*(?:<=|>=|==|!=|<|>)"
)
THRESHOLD_EXEMPT = {"core/numerical_policy.hpp", "core/physical_constants.hpp"}
ALLOWED_THRESHOLDS = {"0.0", "1.0"}  # sign tests and normalisation, nothing else

# A solver receives rows. It may not know which kind of problem produced them: that is
# what makes the route general rather than a union of special cases. request_compile.cpp
# is the one file allowed to branch, and only on which variable is specified.
# Underscore counts as a boundary: snake_case is this tree's convention, so \b would let
# solve_reactive_case through and leave the rule vacuous.
CASE_TOKENS = re.compile(
    r"(?<![A-Za-z0-9])(reactive|nonreactive|incipient|electrolyte|charged|ionic|"
    r"neutral|binary|ternary|saturation|bubble|dew|vle|lle|amine|aqueous|salt)"
    r"(?![A-Za-z0-9])", re.IGNORECASE)
SOLVER_FILES = {
    "equilibrium/gibbs_minimizer.hpp", "equilibrium/gibbs_minimizer.cpp",
    "equilibrium/phase_boundary.cpp", "equilibrium/continuation.hpp", "equilibrium/continuation.cpp", "equilibrium/implicit_sensitivity.cpp",
    "equilibrium/request_compile.cpp", "equilibrium/row_evaluation.cpp", "equilibrium/reaction_activities.cpp",
    "equilibrium/phase_stability.cpp",
}

COMMENT = re.compile(r"//[^\n]*|/\*.*?\*/", re.S)


def without_comments(text: str) -> str:
    return COMMENT.sub("", text)


def rule_no_threshold_literals() -> list[str]:
    bad = []
    for path in sources():
        rel = str(path.relative_to(NATIVE))
        if rel in THRESHOLD_EXEMPT:
            continue
        for number, line in enumerate(without_comments(path.read_text()).splitlines(), 1):
            for match in THRESHOLD.finditer(line):
                literal = match.group(1) or match.group(2)
                if literal not in ALLOWED_THRESHOLDS:
                    bad.append(f"{rel}:{number}: threshold literal {literal}")
    return bad


def rule_solvers_are_case_blind() -> list[str]:
    bad = []
    for path in sources():
        rel = str(path.relative_to(NATIVE))
        if rel not in SOLVER_FILES:
            continue
        # Diagnostic strings describe physics; they do not select a solver.
        # 'finite' likewise describes a quantity or split, not a problem kind.
        text = re.sub(r'"(?:\\.|[^"\\])*"', '""', without_comments(path.read_text()))
        # Public one-component two-density entry point folded into gibbs_minimizer.cpp.
        text = re.sub(r'\bsolve_saturation\b', 'solve_entry', text)
        for match in CASE_TOKENS.finditer(text):
            bad.append(f"{rel}: names a problem kind: {match.group()}")
    return bad


def rule_policy_entries_name_themselves() -> list[str]:
    path = NATIVE / "core" / "numerical_policy.hpp"
    if not path.is_file():
        return [f"{path.relative_to(ROOT)} is missing"]
    text = path.read_text()
    bad = []
    for identifier, name in re.findall(
        r"inline\s+constexpr\s+Tolerance\s+(\w+)\s*\{\s*\"([^\"]+)\"",
        text,
    ):
        if identifier != name:
            bad.append(f"{path.relative_to(ROOT)}: {identifier} names itself {name}")
    for identifier, name in re.findall(
        r"inline\s+constexpr\s+Tolerance\s+(\w+)\s*=\s*derived\([^;]*?\"([^\"]+)\"",
        text,
        re.S,
    ):
        if identifier != name:
            bad.append(f"{path.relative_to(ROOT)}: {identifier} names itself {name}")
    listed = set(re.findall(r"&(\w+)", text.split("ENTRIES[]", 1)[1])) if "ENTRIES[]" in text else set()
    consumers = "\n".join(without_comments(source.read_text()) for source in sources() if source != path)
    # The six-option owner consumes policies through its indexed default table.
    options = re.search(r"SOLVER_POLICIES = \{([^}]+)\}", text)
    if options and "value_or(SOLVER_POLICIES.at(i)->value)" in text:
        consumers += options.group(1)
    for identifier in re.findall(r"inline\s+constexpr\s+Tolerance\s+(\w+)\s*[{=]", text):
        if identifier not in listed:
            bad.append(f"{path.relative_to(ROOT)}: {identifier} is missing from ENTRIES")
        if not re.search(rf"\b{identifier}\b", consumers) and not re.search(rf"derived\({identifier}\b", text):
            bad.append(f"{path.relative_to(ROOT)}: {identifier} has no consumer in engine/native")
    if "inline const Tolerance" in text:
        bad.append(f"{path.relative_to(ROOT)} still has inline const Tolerance")
    return bad


def rule_budget_readers_carry_records() -> list[str]:
    budget = re.compile(r"policy::\w+_(?:MAX_ITERATIONS|BUDGET)\b")
    bad = []
    files = sources()
    includes = [(p, (p.parent / t).resolve() if (p.parent / t).is_file() else (NATIVE / t).resolve())
                for p in files for t in INCLUDE.findall(p.read_text())]
    for path in files:
        if layer_of(path) in {"core", "bindings"}:
            continue
        text = without_comments(path.read_text())
        # A private piece ("// Included once, by fit.cpp ...") is judged with its one includer's translation unit,
        # only when that sibling .cpp is in fact its sole includer, including it once.
        includer = re.match(r"// Included once, by (\w+\.cpp)\b", path.read_text())
        if includer:
            owner = path.parent / includer[1]
            actual = [p for p, target in includes if target == path.resolve()]
            if path.suffix != ".hpp" or actual != [owner]:
                bad.append(f"{path.relative_to(ROOT)} names {includer[1]} as its only includer; included by "
                           f"{sorted(str(p.relative_to(ROOT)) for p in actual) or 'nothing'}")
                continue
            text += without_comments(owner.read_text())
        if budget.search(text) and ("core::Scope" not in text or "Convergence" not in text):
            bad.append(f"{path.relative_to(ROOT)} reads a budget without a convergence record")
    return bad


def rule_core_and_trace_boundaries() -> list[str]:
    bad = []
    forbidden = re.compile(
        r"#\s*include\s+<(cppad|Eigen|Ipopt|coin|ceres|Highs|pybind11|nanobind|Python\.h)",
        re.IGNORECASE,
    )
    # An explicit operation may own a Capture for observed work counts. It
    # must not consult the ambient trace to choose or alter a calculation.
    read_back = re.compile(r"(?<![A-Za-z0-9_])(core::)?active\s*\(")
    for path in sources():
        rel = path.relative_to(NATIVE)
        parts = rel.parts
        text = without_comments(path.read_text())
        if parts[0] != "bindings" and re.search(r'#\s*include\s*[<"](?:nanobind/|pybind11/|Python\.h)', text):
            bad.append(f"{path.relative_to(ROOT)} includes Python binding headers")
        if parts[0] == "core":
            if path.name != "scalar.hpp" and forbidden.search(text):
                bad.append(f"{path.relative_to(ROOT)} includes a numerical library")
            for target in INCLUDE.findall(text):
                if target.split("/")[0] != "core":
                    bad.append(f"{path.relative_to(ROOT)} includes {target} outside core")
        elif parts[0] != "bindings" and read_back.search(text):
            bad.append(f"{path.relative_to(ROOT)} reads the active trace")
    return bad


# Preserve offsets so findings refer to the original source, including comments.
CPP_NON_CODE = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'', re.S)
TRACE_CALL = re.compile(r'(?:\.|->)\s*(?:probe|emit)\s*\(')
PAYLOAD_TYPE = r'std::(?:vector|array|deque|list|map|unordered_map|set|unordered_set|string|basic_string)(?:\s*<[^;{}()]*>)?'
PAYLOAD_TEMPORARY = re.compile(r"\b" + PAYLOAD_TYPE + r"\s*[({]|\bstd::to_string\s*\(")
PAYLOAD_DECLARATION = re.compile(
    rf'\b(?:{PAYLOAD_TYPE}|auto(?=\s+\w+\s*=\s*(?:{PAYLOAD_TYPE}|std::to_string)))\s+([^;]+);'
)


def rule_known_eager_trace_payload_forms() -> list[str]:
    # Regression guard for observed eager-temporary and named-local patterns, not a complete allocation-safety proof.
    bad = []
    returned_payloads = set()
    for path in sources():
        for match in re.finditer(rf'\b{PAYLOAD_TYPE}\s+(\w+(?:::\w+)*)\s*\(', without_comments(path.read_text())):
            returned_payloads.add(match.group(1).split('::')[-1])
    returned_names = '|'.join(sorted(returned_payloads)) or r'(?!)'
    returned_call = rf'\b(?:{returned_names})\s*\('
    temporary = re.compile(PAYLOAD_TEMPORARY.pattern + '|' + returned_call)
    declaration_pattern = re.compile(PAYLOAD_DECLARATION.pattern.replace('|std::to_string)', '|std::to_string|' + returned_names + ')'))
    for path in sources():
        text = CPP_NON_CODE.sub(lambda m: re.sub(r'[^\n]', ' ', m.group()), path.read_text())
        # Pair statement blocks and calls; initializer braces are harmless here.
        pairs, stack = {}, []
        for i, char in enumerate(text):
            if char in '({':
                stack.append(i)
            elif char in ')}' and stack and text[stack[-1]] == ('(' if char == ')' else '{'):
                pairs[stack.pop()] = i
        observations = []
        for match in re.finditer(r'\bobserve\s*\([^;{}]*\[[^\]]*\][^{]*\{', text):
            start = match.end() - 1
            if start in pairs:
                observations.append((start, pairs[start]))
        calls = [(m.start(), pairs[m.end() - 1]) for m in TRACE_CALL.finditer(text)
                 if m.end() - 1 in pairs]
        for start, end in calls:
            payloads = []
            observed = any(left < start < right for left, right in observations)
            if not observed and temporary.search(text[start:end]):
                payloads.append('container/string temporary')
            blocks = [(left, right) for left, right in pairs.items()
                      if text[left] == '{' and left < start < right]
            for left, right in blocks:
                block = text[left + 1:right]
                # Remove emissions before checking whether a local is only a payload.
                remaining = block
                for call_start, call_end in reversed(calls):
                    if left < call_start < call_end < right:
                        a, b = call_start - left - 1, call_end - left
                        remaining = remaining[:a] + ' ' * (b - a) + remaining[b:]
                for declaration in declaration_pattern.finditer(block[:start - left - 1]):
                    position = left + 1 + declaration.start()
                    if any(a < position < b for a, b in observations):
                        continue
                    if any(a < position < b and a > left for a, b in blocks):
                        continue
                    names = re.findall(r'(?:^|,)\s*(\w+)\s*(?=[({=]|$)', declaration.group(1))
                    for name in names:
                        if not re.search(rf'\b{name}\b', text[start:end]):
                            continue
                        uses = remaining[:declaration.start()] + ' ' * len(declaration.group()) + remaining[declaration.end():]
                        # Filling the payload is allowed; any other read earns numerical ownership.
                        uses = re.sub(rf'\b{name}\s*(?:\[[^\]]*\]\s*=|\.(?:push_back|emplace_back|reserve|resize)\s*\()', '', uses)
                        if not re.search(rf'\b{name}\b', uses):
                            payloads.append(name)
            if payloads:
                line = text.count('\n', 0, start) + 1
                bad.append(f'{path.relative_to(ROOT)}:{line}: eager trace payload: {", ".join(sorted(set(payloads)))}')
    return bad


def rule_declared_selectors() -> list[str]:
    path = NATIVE / "core" / "parameters.hpp"
    if not path.is_file():
        return [f"{path.relative_to(ROOT)} is missing"]
    text = path.read_text()
    bad = []
    if "Unspecified" in text:
        bad.append(f"{path.relative_to(ROOT)} contains Unspecified")
    enum_names = re.findall(r"enum\s+class\s+(\w+)", text)
    match = re.search(r"struct\s+Parameters\b.*?\n};", text, re.S)
    if match and enum_names:
        enum_pattern = "|".join(map(re.escape, enum_names))
        bare = re.compile(rf"^\s*(?:{enum_pattern})\s+\w+\s*[=;{{]")
        for number, line in enumerate(match.group().splitlines(), 1):
            if bare.search(line):
                bad.append(f"{path.relative_to(ROOT)}:{number}: bare enum selector")
    return bad


def rule_surface_defaults() -> list[str]:
    bad = []
    surface = ROOT / "engine" / "src" / "epcsaft"
    for path in sorted(surface.rglob("*.py")):
        try:
            tree = ast.parse(path.read_text())
        except SyntaxError as error:
            bad.append(f"{path.relative_to(ROOT)}:{error.lineno}: syntax error")
            continue
        top_level = {id(item) for item in tree.body}
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            # The module-level flash API declares an empty reaction/solid set and Full
            # search explicitly. These choices supply no physical input (ADR 0017).
            flash = path == surface / "equilibrium/problem.py" and id(node) in top_level and node.name == "flash"
            defaults = [(None, value) for value in node.args.defaults]
            defaults.extend((arg.arg, value) for arg, value in zip(node.args.kwonlyargs, node.args.kw_defaults)
                            if value is not None)
            for name, default in defaults:
                if isinstance(default, ast.Constant) and default.value is None:
                    continue
                # The record version only selects the legacy ASL declaration contract.
                if (path == surface / "equilibrium/problem.py" and id(node) in top_level and node.name == "asl_record"
                        and name == "candidate_solids" and isinstance(default, ast.Constant) and default.value is False):
                    continue
                if flash and name in ("reactions", "solids") and isinstance(default, ast.Tuple) and not default.elts:
                    continue
                if flash and name == "mode" and isinstance(default, ast.Constant) and default.value == "full":
                    continue
                bad.append(f"{path.relative_to(ROOT)}:{node.lineno}: unexpected physical default for {name or 'positional argument'}")
    return bad


BOUND_FUNCTION = re.compile(
    r'\.def\(\s*"[^"]+"\s*,\s*&(?:epcsaft::)?'
    r'(?:(?P<class>\w+)::)?(?P<function>\w+)'
)
HAND_NAMED_RESIDUAL_STOP = re.compile(
    r'(?:\.stop|->stop)\s*=\s*core::Stop::'
    r'(?:converged|converged_to_floor|stalled|budget_exhausted)\b'
)


def rule_bound_functions_open_a_scope() -> list[str]:
    bound = []
    for path in sorted((NATIVE / "bindings").glob("*.cpp")):
        for match in BOUND_FUNCTION.finditer(without_comments(path.read_text())):
            bound.append((match.group("class"), match.group("function")))
    bad = []
    for owner, function in bound:
        qualified = f"{owner}::{function}" if owner else function
        pattern = re.compile(
            rf"\b{re.escape(qualified)}\s*\([^;{{]*\)\s*(?:const\s*)?\{{"
            r"\s*core::Scope\s+scope\s*\(",
            re.S,
        )
        if not any(pattern.search(without_comments(path.read_text())) for path in sources()):
            bad.append(f"bound function {qualified} must open core::Scope at entry")
    return bad


def rule_no_hand_named_residual_stop() -> list[str]:
    bad = []
    for path in sources():
        text = without_comments(path.read_text())
        for number, line in enumerate(text.splitlines(), 1):
            if HAND_NAMED_RESIDUAL_STOP.search(line):
                bad.append(f"{path.relative_to(ROOT)}:{number}: residual stop must use classify")
    return bad


DRIVER_HANDLER = re.compile(
    r"\bcatch\s*\(\s*(?:(?:const\s+std::exception|std::exception(?:\s+const)?)\s*&?\s*(\w*)|\.\.\.)\s*\)\s*\{"
)
CPP_COMMENT_OR_LITERAL = re.compile(r"""//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\\n])'""", re.S)


def handler_rethrows(body: str) -> bool:
    if re.search(r"\b(?:return|goto)\b", body):
        return False
    tail = re.search(r"(?:^|[;}])\s*throw\s*;\s*$", body)
    if not tail:
        return False

    # Match C++ delimiters before identifying loop and switch bodies. A transfer
    # within one of these bodies can still reach the final rethrow.
    openings = []
    closed = {}
    for token in re.finditer(r"[(){}]", body):
        if token[0] in "({":
            openings.append(token.start())
        elif openings:
            closed[openings.pop()] = token.start()
    def statement_end(start: int) -> int:
        start += re.match(r"\s*", body[start:]).end()
        if body[start:start + 1] == "{":
            return closed[start] + 1
        control = re.match(r"(if|for|while|switch)(?:\s+constexpr)?\s*\(", body[start:])
        if control:
            end = statement_end(closed[start + control.end() - 1] + 1)
            alternative = re.match(r"\s*else\b", body[end:]) if control[1] == "if" else None
            return statement_end(end + alternative.end()) if alternative else end
        if repeat := re.match(r"do\b", body[start:]):
            start = statement_end(start + repeat.end())
        while start < len(body) and body[start] != ";":
            start = closed.get(start, start) + 1
        return min(start + 1, len(body))

    transfers = []
    for control in re.finditer(r"\b(?:(for|while|switch)\s*\(|(do)\b)", body):
        kind = control[1] or control[2]
        start = control.end() if kind == "do" else closed[control.end() - 1] + 1
        transfers.append((start, statement_end(start), kind))
    return all(
        any(start <= jump.start() < end and (jump[0] == "break" or kind != "switch")
            for start, end, kind in transfers)
        for jump in re.finditer(r"\b(?:break|continue)\b", body)
    )


def rule_driver_defects_propagate() -> list[str]:
    files = ("gibbs_minimizer.cpp", "one_component_two_density.cpp", "phase_boundary.cpp",
             "continuation.cpp", "phase_stability.cpp")
    findings = []
    for file in files:
        path = NATIVE / "equilibrium" / file
        source = path.read_text()
        # Keep line numbers and ignore braces or handler syntax in comments and literals.
        code = CPP_COMMENT_OR_LITERAL.sub(lambda match: re.sub(r"[^\n]", " ", match[0]), source)
        if file == "gibbs_minimizer.cpp" and not re.search(
            r"(?m)^[ \t]*nlp->publish_observations\s*\(\s*result\s*\)\s*;\s*"
            r"capture_driver\s*\([^;{}]*\)\s*;\s*"
            r"nlp->rethrow_callback_defects\s*\(\s*\)\s*;", code,
        ):
            findings.append(f"{path.relative_to(ROOT)}: Ipopt return must dispatch rethrow_callback_defects")
        for handler in DRIVER_HANDLER.finditer(code):
            start = handler.end()
            name = handler[1]
            calls = r"(?:\s*(?!(?:return|co_return|throw)\b)[\w.>:-]+\([^;{}]*\)\s*;)*"
            if name and re.match(rf"{calls}\s*rethrow_driver_defect\(\s*{name}\s*\)\s*;", code[start:]):
                continue
            if file == "gibbs_minimizer.cpp" and re.match(r"\s*retain_callback_failure\(", code[start:]):
                continue
            depth = 1
            for brace in re.finditer(r"[{}]", code[start:]):
                depth += 1 if brace[0] == "{" else -1
                if depth == 0:
                    break
            body = code[start:start + brace.start()]
            if handler_rethrows(body):
                continue
            line = code.count("\n", 0, handler.start()) + 1
            findings.append(f"{path.relative_to(ROOT)}:{line}: generic driver handler must call rethrow_driver_defect")
    return findings


def rule_exact_hessian_callback() -> list[str]:
    """The flash driver must expose the exact Lagrangian Hessian to Ipopt."""
    path = NATIVE / "equilibrium" / "gibbs_minimizer.cpp"
    if not path.is_file():
        return [f"{path.relative_to(ROOT)} is missing"]
    text = without_comments(path.read_text())
    bad = []
    if "GibbsMinimizer::eval_h" not in text:
        bad.append("equilibrium/gibbs_minimizer.cpp has no eval_h callback")
    options = without_comments((NATIVE / "equilibrium" / "ipopt.hpp").read_text())
    call = re.search(r"run_ipopt\((.*?)\);", text, re.S)
    if call is None or not re.search(r",\s*true,\s*1\.0 / declared\.feed_total,", call.group(1)) or not re.search(
        r'"hessian_approximation",\s*exact\s*\?\s*"exact"\s*:\s*"limited-memory"', options
    ):
        bad.append("solve_equilibrium must request exact curvature from the common Ipopt owner")
    if "limited-memory" in text:
        bad.append("limited-memory Hessian is forbidden")
    return bad


def rule_stub_matches_extension() -> list[str]:
    """_core.pyi declares exactly the installed extension's public names, class members and argument names."""
    from epcsaft import _core

    def declared(body: list[ast.stmt]) -> set[str]:
        names = {node.name for node in body if isinstance(node, (ast.ClassDef, ast.FunctionDef))}
        names |= {node.target.id for node in body if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name)}
        return {name for name in names if not name.startswith("_")}

    def mismatch(where: str, stub: set[str], native: set[str]) -> list[str]:
        return [f"{where}: stub only {sorted(stub - native)}, extension only {sorted(native - stub)}"] if stub != native else []

    def arguments(function: ast.FunctionDef) -> list[str]:
        return [a.arg for a in (*function.args.posonlyargs, *function.args.args, *function.args.kwonlyargs)]

    def argument_names(where: str, body: list[ast.stmt], owner: object) -> list[str]:
        # Each stub definition matches one bound overload; a nanobind default prints as \N, which is not Python.
        findings = []
        for node in body:
            if not isinstance(node, ast.FunctionDef) or node.name.startswith("_"):
                continue
            signatures = getattr(getattr(owner, node.name, None), "__nb_signature__", ())
            native = [arguments(ast.parse(re.sub(r"\\\d+", "0", text) + ": ...").body[0]) for text, *_ in signatures]
            if native and arguments(node) not in native:
                findings.append(f"{where}{node.name}: stub arguments {arguments(node)}, extension {native}")
        return findings

    tree = ast.parse((ROOT / "engine" / "src" / "epcsaft" / "_core.pyi").read_text())
    findings = mismatch("_core", declared(tree.body), {name for name in dir(_core) if not name.startswith("_")})
    findings += argument_names("", tree.body, _core)
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and hasattr(_core, node.name):
            native = getattr(_core, node.name)
            # Enum implementations supply name/value accessors.
            implicit = {"name", "value"} if hasattr(native, "__members__") else set()
            members = {name for name in vars(native) if not name.startswith("_")} - implicit
            instance_fields = {n.target.id for n in node.body if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name)} if issubclass(native, BaseException) else set()
            # Native translators attach exception fields to instances, not their classes.
            findings += mismatch(node.name, declared(node.body) - instance_fields, members)
            findings += argument_names(f"{node.name}.", node.body, native)
    return findings


def report_checks(checks) -> int:
    failed = 0
    for name, findings in checks:
        print(f"{'FAIL' if findings else 'ok  '}  {name}")
        for finding in findings:
            print(f"        {finding}")
        failed += bool(findings)
    return failed


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--build-dir", type=Path)
    parser.add_argument("--jobs", type=int, help="limit parallel AST scans (1 runs serially)")
    linked = parser.add_mutually_exclusive_group()
    linked.add_argument("--linked", action="store_true", help="also check the editable extension and linked images")
    linked.add_argument("--linked-stub-only", action="store_true", help="only compare the stub to the editable extension")
    linked.add_argument("--linked-images", action="store_true", help="also check linked images without importing the extension")
    reuse = parser.add_mutually_exclusive_group()
    reuse.add_argument("--reuse-inventory", metavar="REVISION", help="generate a Markdown inventory of a production revision")
    reuse.add_argument("--reuse-self-test", action="store_true", help="run the retained-operand mutation controls")
    reuse.add_argument("--reuse-ledger", action="store_true", help="refresh current keys and counts in the per-layer classification TSVs")
    reuse.add_argument("--skip-reuse", action="store_true", help="skip the Clang inventory and reuse ledger checks")
    arguments = parser.parse_args()
    if arguments.jobs is not None and arguments.jobs < 1:
        parser.error("--jobs must be a positive integer")
    if arguments.linked_stub_only:
        return report_checks([("type stub matches the extension", rule_stub_matches_extension())])
    if not arguments.build_dir:
        parser.error("--build-dir must point to the configured production Meson build")

    linked_images = arguments.linked or arguments.linked_images
    reuse_checks = []
    if not arguments.skip_reuse:
        try:
            if arguments.reuse_self_test:
                for result in export_self_test():
                    print("ok  ", result)
                for result in self_test(ROOT, arguments.build_dir, jobs=arguments.jobs):
                    print("ok  ", result)
                return 0
            ledger = ROOT / "tools/native-reuse-classifications"
            exports = NativeExports(arguments.build_dir / "libepcsaft_native.so", ledger) if linked_images else None
            units, retained = inspect(ROOT, arguments.build_dir, arguments.reuse_inventory, exports, jobs=arguments.jobs)
            if exports is not None:
                reuse_checks.append(("confined readers and phase-point operands stay private", exports.findings()))
        except (RuntimeError, OSError, ValueError, subprocess.CalledProcessError) as error:
            print(f"FAIL  native reuse inventory: {error}", file=sys.stderr)
            return 1
        if arguments.reuse_inventory:
            print(table(arguments.reuse_inventory, units, retained), end="")
            return 0
        if arguments.reuse_ledger:
            classify(ledger, retained, update=True)
            return 0
        reuse_checks.insert(0, (
            f"native reuse ({units} production translation units, {len({s.key for s in retained})} keys, {len(retained)} occurrences)",
            classify(ledger, retained),
        ))

    checks = [
        ("one PIC object set, shared/private libraries, one extension", rule_one_archive()),
        ("include direction is downward", rule_include_direction()),
        ("regression stays below stability", rule_regression_stays_below_stability()),
        ("constants defined once", rule_constants_defined_once()),
        ("no threshold literals", rule_no_threshold_literals()),
        ("solvers are case-blind", rule_solvers_are_case_blind()),
        ("policy entries are named, listed and consumed", rule_policy_entries_name_themselves()),
        ("budget readers carry records", rule_budget_readers_carry_records()),
        ("core and trace boundaries", rule_core_and_trace_boundaries()),
        ("known eager trace-payload forms are absent", rule_known_eager_trace_payload_forms()),
        ("selectors are declared", rule_declared_selectors()),
        ("surface has no physical defaults", rule_surface_defaults()),
        ("bound functions open a Scope", rule_bound_functions_open_a_scope()),
        ("no hand-named residual stops", rule_no_hand_named_residual_stop()),
        ("driver defects propagate through fallback", rule_driver_defects_propagate()),
        ("exact Hessian callback", rule_exact_hessian_callback()),
    ]
    checks += reuse_checks
    if linked_images:
        checks += [("archive is Python-free", rule_archive_is_python_free(arguments.build_dir)),
                   ("Ipopt and any static MUMPS are hidden", rule_ipopt_is_hidden(arguments.build_dir))]
    if arguments.linked:
        checks.append(("type stub matches the extension", rule_stub_matches_extension()))
    failed = report_checks(checks)
    print(f"\n{len(sources())} sources under engine/native, {failed} rule(s) failing")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
