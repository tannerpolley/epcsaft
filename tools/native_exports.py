"""Match native reader declarations to the overloads in a linked ELF image."""

import csv
import ctypes as C
import json
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from native_reuse import LEDGER_COLUMNS, ledger_rows, scan

# This overload accepts a point only if it is the result's retained endpoint.
POINT_ESTIMATE = (
    "epcsaft::equilibrium::equilibrium_numerical_estimates [epcsaft::equilibrium::EquilibriumNumericalEstimates "
    "(const epcsaft::equilibrium::CompiledSystem &, const epcsaft::equilibrium::EquilibriumResult &, "
    "const epcsaft::equilibrium::PhasePointValues<double> *, bool, bool, const std::vector<double> &, bool)]"
)


def demangle(symbols, *flags):
    return subprocess.check_output(
        ["c++filt", *flags], input="\n".join(symbols) + "\n", text=True
    ).splitlines()


class NativeExports:
    def __init__(self, image, ledger):
        nm = subprocess.check_output(
            ["nm", "-D", "--defined-only", str(image)], text=True
        )
        symbols = [
            words[2]
            for line in nm.splitlines()
            if len(words := line.split()) == 3 and words[1] in {"T", "W"}
        ]
        self.signatures = dict(zip(symbols, demangle(symbols), strict=True))
        self.families = defaultdict(set)
        for symbol, name in zip(symbols, demangle(symbols, "--no-params"), strict=True):
            # The demangler retains template arguments in name-only mode. Strip
            # balanced argument lists, including nested class specializations.
            while re.search(r"<[^<>]*>", name):
                name = re.sub(r"<[^<>]*>", "", name)
            self.families[re.sub(r"\[abi:[^]]+\]", "", name)].add(symbol)
        self.owners = defaultdict(set)
        self.templates = defaultdict(dict)
        self.units = defaultdict(set)
        self.ledger = ledger_rows(ledger)
        self.readers = {
            owner.partition(" [")[0]
            for kind, owner, _ in self.ledger
            if kind == "reader"
        }
        self.command = None

    def observe(self, inventory, cursor, owner, file):
        name = owner.partition(" [")[0]
        if name not in self.families or name not in self.readers:
            return
        clang = inventory.clang
        if clang.kind(cursor) == "FunctionTemplate":
            offset = C.c_uint()
            clang.getExpansionLocation(
                clang.getCursorLocation(cursor), None, None, None, C.byref(offset)
            )
            self.templates[name][Path(inventory.native, file), offset.value] = owner
            self.units[name].add(self.command)
        else:
            symbol = clang.string(clang.Cursor_getMangling(cursor))
            if symbol in self.signatures:
                self.owners[symbol].add(owner)

    def resolve_templates(self):
        # libclang exposes the primary template, but omits explicit instantiations
        # from its cursor traversal. Clang's AST lists their ABI names under the
        # exact primary declaration. Inspect only families present in the ELF.
        for name, locations in self.templates.items():
            unresolved = self.families[name] - self.owners.keys()
            definitions = {path for path, _ in locations}
            commands = sorted(
                self.units[name], key=lambda unit: (unit[1] not in definitions, unit[1])
            )
            for directory, source, args in commands:
                if not unresolved:
                    break
                dump = subprocess.check_output(
                    [
                        "clang++-18",
                        *args,
                        "-fsyntax-only",
                        "-Xclang",
                        "-ast-dump=json",
                        "-Xclang",
                        "-ast-dump-filter=" + name,
                        str(source),
                    ],
                    cwd=directory,
                    text=True,
                    stderr=subprocess.DEVNULL,
                ).lstrip()
                while dump:
                    node, end = json.JSONDecoder().raw_decode(dump)
                    dump = dump[end:].lstrip()
                    if node.get("kind") != "FunctionTemplateDecl":
                        continue
                    loc = node["loc"]
                    owner = locations.get(
                        ((directory / loc["file"]).resolve(), loc["offset"])
                    )
                    if owner:
                        for child in node.get("inner", ()):
                            symbol = child.get("mangledName")
                            if symbol in unresolved:
                                self.owners[symbol].add(owner)
                                unresolved.remove(symbol)

    def findings(self):
        self.resolve_templates()
        confined = {
            owner
            for (kind, owner, _), (_, disposition, _) in self.ledger.items()
            if kind == "reader" and disposition == "confined"
        }
        admitted_points = {
            owner
            for (kind, owner, operand), (_, disposition, _) in self.ledger.items()
            if kind == "reader"
            and disposition == "contract"
            and owner == POINT_ESTIMATE
            and operand
            == "parameter 3: const epcsaft::equilibrium::PhasePointValues<double> *"
        }
        errors = []
        # An unrecognized ABI spelling cannot silently clear a confined reader.
        for name in {owner.partition(" [")[0] for owner in confined}:
            for symbol in self.families[name] - self.owners.keys():
                errors.append(
                    "cannot resolve exported overload: " + self.signatures[symbol]
                )
        for symbol, signature in self.signatures.items():
            owners = self.owners.get(symbol, set())
            if owners & confined:
                errors.append("exported confined reader: " + signature)
            if (
                "epcsaft::equilibrium::PhasePointValues<" in signature.partition("(")[2]
                and not owners & admitted_points
            ):
                errors.append("exported phase-point operand: " + signature)
        return sorted(errors)


def export_self_test():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        native = root / "engine/native"
        native.mkdir(parents=True)
        source = native / "overloads.cpp"
        source.write_text("""
namespace epcsaft {
struct State { double value; };
void read(const State&) {}
__attribute__((visibility("hidden"))) void read(State*) {}
template<class T> void read(const State&, T) {}
template<class T> __attribute__((visibility("hidden"))) void read(State*, T) {}
template void read(const State&, int);
template void read(State*, int);
namespace equilibrium {
template<class T> struct PhasePointValues {};
void point_reader(PhasePointValues<double>*) {}
}
}
""")
        image = root / "overloads.so"
        subprocess.run(
            ["clang++-18", "-shared", "-fPIC", str(source), "-o", str(image)],
            check=True,
        )
        commands = [(native, source, ("-std=c++20",))]
        sites = scan(root, commands)
        ledger = root / "ledger.tsv"
        with ledger.open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(LEDGER_COLUMNS)
            for site in sites:
                disposition = (
                    "contract" if "::point_reader [" in site.owner else "confined"
                )
                writer.writerow((*site.key, 1, disposition, "test operand"))
        exports = NativeExports(image, ledger)
        scan(root, commands, exports=exports)
        errors = exports.findings()
        leaked = [
            error for error in errors if error.startswith("exported confined reader:")
        ]
        assert len(leaked) == 2 and all("epcsaft::State const&" in e for e in leaked), (
            errors
        )
        assert any(
            error.startswith("exported phase-point operand:")
            and "point_reader(" in error
            for error in errors
        ), errors
        yield "ELF rejects exported confined strong and weak readers and distinguishes both hidden overloads"
