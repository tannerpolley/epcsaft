"""Index native result storage and operand readers from the production compile database."""

from __future__ import annotations

import csv
import ctypes as C
import ctypes.util
import json
import os
import pickle
import re
import shlex
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from functools import cache, partial
from multiprocessing import get_context
from multiprocessing.connection import wait as wait_connections
from pathlib import Path


@dataclass(frozen=True, order=True)
class Site:
    kind: str
    owner: str
    operand: str
    file: str
    line: int

    @property
    def key(self):
        return self.kind, self.owner, self.operand


class Cursor(C.Structure):
    _fields_ = [("kind", C.c_uint), ("data_index", C.c_int), ("data", C.c_void_p * 3)]


class Type(C.Structure):
    _fields_ = [("kind", C.c_uint), ("data", C.c_void_p * 2)]


class String(C.Structure):
    _fields_ = [("data", C.c_void_p), ("flags", C.c_uint)]


class Location(C.Structure):
    _fields_ = [("data", C.c_void_p * 2), ("integer", C.c_uint)]


class UnsavedFile(C.Structure):
    _fields_ = [
        ("filename", C.c_char_p),
        ("contents", C.c_char_p),
        ("length", C.c_ulong),
    ]


P = C.c_void_p
Visit = C.CFUNCTYPE(C.c_uint, Cursor, Cursor, P)
FieldVisit = C.CFUNCTYPE(C.c_uint, Cursor, P)
InclusionVisit = C.CFUNCTYPE(None, P, C.POINTER(Location), C.c_uint, P)


class Clang:
    def __init__(self):
        library = ctypes.util.find_library("clang-18")
        if library is None:
            raise RuntimeError("native reuse inventory requires libclang 18")
        self.library = C.CDLL(library)
        for name, result, args in (
            ("createIndex", P, [C.c_int, C.c_int]),
            ("disposeIndex", None, [P]),
            (
                "parseTranslationUnit",
                P,
                [P, C.c_char_p, C.POINTER(C.c_char_p), C.c_int, P, C.c_uint, C.c_uint],
            ),
            ("disposeTranslationUnit", None, [P]),
            ("getNumDiagnostics", C.c_uint, [P]),
            ("getDiagnostic", P, [P, C.c_uint]),
            ("getDiagnosticSeverity", C.c_uint, [P]),
            ("formatDiagnostic", String, [P, C.c_uint]),
            ("disposeDiagnostic", None, [P]),
            ("getTranslationUnitCursor", Cursor, [P]),
            ("visitChildren", C.c_uint, [Cursor, Visit, P]),
            ("getCursorKindSpelling", String, [C.c_uint]),
            ("getCursorSpelling", String, [Cursor]),
            ("getCursorType", Type, [Cursor]),
            ("getCursorResultType", Type, [Cursor]),
            ("getCanonicalCursor", Cursor, [Cursor]),
            ("Cursor_getMangling", String, [Cursor]),
            ("getCursorUSR", String, [Cursor]),
            ("CXXConstructor_isCopyConstructor", C.c_uint, [Cursor]),
            ("CXXConstructor_isMoveConstructor", C.c_uint, [Cursor]),
            ("CXXField_isMutable", C.c_uint, [Cursor]),
            ("Type_visitFields", C.c_uint, [Type, FieldVisit, P]),
            ("getCanonicalType", Type, [Type]),
            ("getTypeSpelling", String, [Type]),
            ("getTypeDeclaration", Cursor, [Type]),
            ("getPointeeType", Type, [Type]),
            ("getArrayElementType", Type, [Type]),
            ("Type_getNumTemplateArguments", C.c_int, [Type]),
            ("Type_getTemplateArgumentAsType", Type, [Type, C.c_uint]),
            ("getSpecializedCursorTemplate", Cursor, [Cursor]),
            ("getCursorSemanticParent", Cursor, [Cursor]),
            ("getCursorReferenced", Cursor, [Cursor]),
            ("getCursorLocation", Location, [Cursor]),
            (
                "getExpansionLocation",
                None,
                [Location, C.POINTER(P), C.POINTER(C.c_uint), P, P],
            ),
            ("getFileName", String, [P]),
            ("getInclusions", None, [P, InclusionVisit, P]),
            ("Location_isInSystemHeader", C.c_int, [Location]),
            ("Cursor_isNull", C.c_int, [Cursor]),
            ("Cursor_getStorageClass", C.c_uint, [Cursor]),
            ("getCursorTLSKind", C.c_uint, [Cursor]),
            ("isConstQualifiedType", C.c_uint, [Type]),
            ("getCString", C.c_char_p, [String]),
            ("disposeString", None, [String]),
        ):
            fn = getattr(self.library, "clang_" + name)
            fn.restype = result
            fn.argtypes = args
            setattr(self, name, fn)
        self.kinds = {}

    def string(self, value):
        try:
            return (self.getCString(value) or b"").decode()
        finally:
            self.disposeString(value)

    def kind(self, cursor):
        if cursor.kind not in self.kinds:
            self.kinds[cursor.kind] = self.string(self.getCursorKindSpelling(cursor.kind))
        return self.kinds[cursor.kind]

    def spelling(self, cursor):
        return self.string(self.getCursorSpelling(cursor))

    def usr(self, cursor):
        return self.string(self.getCursorUSR(self.getCanonicalCursor(cursor)))

    def fields(self, ty):
        fields = []

        @FieldVisit
        def collect(field, data):
            fields.append(field)
            return 1

        self.Type_visitFields(ty, collect, None)
        return fields

    def location(self, cursor):
        location = self.getCursorLocation(cursor)
        if self.Location_isInSystemHeader(location):
            return "", 0
        file, line = P(), C.c_uint()
        self.getExpansionLocation(location, C.byref(file), C.byref(line), None, None)
        return (self.string(self.getFileName(file)), line.value) if file else ("", 0)

    def children(self, cursor):
        children = []

        @Visit
        def collect(child, parent, data):
            children.append(child)
            return 1  # CXChildVisit_Continue

        self.visitChildren(cursor, collect, None)
        return children


FUNCTION = {
    "FunctionDecl",
    "CXXMethod",
    "Constructor",
    "Destructor",
    "ConversionFunction",
    "FunctionTemplate",
}
RECORD = {
    "StructDecl",
    "ClassDecl",
    "UnionDecl",
    "ClassTemplate",
    "ClassTemplatePartialSpecialization",
}

# Numerical records that can be supplied separately from the calculation that
# produced them. C++ aliases and containers are resolved by record_types().
RESULTS = frozenset(
    [
        "AssociationAction",
        "AssociationJacobian",
        "CheckResult",
        "CompiledSystem",
        "DensityRoot",
        "DensityScanCache",
        "ElectrolyteActivity",
        "EquilibriumNumericalEstimates",
        "EquilibriumResult",
        "FitResult",
        "GibbsDifference",
        "GibbsDifferenceReference",
        "HelmholtzDerivativeValues",
        "InfiniteDilutionReference",
        "IsothermMoments",
        "NeutralReferenceReactionDiagnostic",
        "NeutralReferenceTrace",
        "ObservationEvaluation",
        "OptimizerState",
        "ParameterStandard",
        "PhasePointValues",
        "PointEvaluationValues",
        "Prediction",
        "PredictionGradient",
        "PressureRootSlot",
        "PreparedSuppliedPoints",
        "PreparedSuppliedTrials",
        "PureIsothermalValues",
        "ReferenceCache",
        "ReferenceCalorics",
        "ReferenceTaylor",
        "ReferenceTaylorBatch",
        "ReferenceTaylorPreparation",
        "SolvedStateActionWorkspace",
        "SolvedStateCaloricCenter",
        "SolventActivity",
        "SpinodalSearch",
        "StabilityMeasure",
        "StabilityReport",
        "StabilityTrial",
        "StandardTerm",
        "epcsaft::State",
    ]
)

# Objects reused across requests or callbacks. A field holding one of these
# owners, or a static holding a native record, extends that storage graph.
OWNERS = frozenset(
    [
        "CompiledSystem",
        "DensityScanCache",
        "EquilibriumContext",
        "GibbsMinimizer",
        "HelmholtzEvaluation",
        "HelmholtzModel",
        "HelmholtzTape",
        "epcsaft::regression::ObservationEvaluator::Impl",
        "Prepared",
        "PressureRootSlot",
        "PropertyContext",
        "ReferenceCache",
        "ReferenceTaylorBatch",
        "ReferenceTaylorPreparation",
        "SolvedStateActionWorkspace",
        "SolvedStateCaloricCenter",
        "Trial",
    ]
)


def record_named(name, names):
    return name in names or name.rsplit("::", 1)[-1] in names


@dataclass(frozen=True)
class Operand:
    name: str
    type: str
    records: frozenset[str]
    mutable: bool


class Inventory:
    def __init__(self, clang, native, directory, exported_readers):
        self.clang = clang
        self.native = str(native) + "/"
        self.directory = directory
        self.exported_readers = exported_readers
        self.facts = UnitFacts()
        self.locations = {}
        self.occurrences = Counter()
        self.aliases = {}

    def normalized(self, spelling):
        return re.sub(r"\((lambda|unnamed \w+|anonymous \w+) at [^)]*\)", r"(\1)", spelling).replace(self.native, "")

    def occurrence(self, cursor, item):
        # An expansion can evaluate one argument twice at the very same offset.
        # Reset the ordinal each TU so re-reading an inline body counts it once.
        offset = C.c_uint()
        self.clang.getExpansionLocation(self.clang.getCursorLocation(cursor), None, None, None, C.byref(offset))
        key = item, offset.value
        self.occurrences[key] += 1
        return item, offset.value, self.occurrences[key]

    def location(self, cursor):
        path, line = self.clang.location(cursor)
        if not path:
            return "", line
        if path not in self.locations:
            self.locations[path] = str((self.directory / path).resolve()).removeprefix(self.native)
        relative = self.locations[path]
        return ("", line) if relative.startswith("/") else (relative, line)

    def identity(self, cursor):
        clang = self.clang
        parts = []
        while not clang.Cursor_isNull(cursor) and clang.kind(cursor) != "TranslationUnit":
            name = self.normalized(clang.spelling(cursor))
            if not name:
                name = "(" + self.location(cursor)[0] + ")"
            if clang.kind(cursor) in FUNCTION:
                signature = clang.string(clang.getTypeSpelling(clang.getCanonicalType(clang.getCursorType(cursor))))
                name += " [" + self.normalized(signature) + "]"
            parts.append(name)
            cursor = clang.getCursorSemanticParent(cursor)
        return "::".join(reversed(parts))

    def record_types(self, ty, seen=None):
        """Unwrap aliases, arrays, pointers and type arguments using Clang's type graph."""
        if not ty.kind:
            return set()
        clang = self.clang
        ty = clang.getCanonicalType(ty)
        key = ty.kind, *ty.data
        if seen is None:
            seen = set()
        if key in seen:
            return set()
        seen.add(key)
        records = set()
        decl = clang.getTypeDeclaration(ty)
        if clang.spelling(decl) == "class_" and clang.spelling(clang.getCursorSemanticParent(decl)) == "nanobind":
            return set()
        if clang.kind(decl) in RECORD and self.location(decl)[0]:
            template = clang.getSpecializedCursorTemplate(decl)
            records.add(self.identity(decl if clang.Cursor_isNull(template) else template))
        records.update(self.record_types(clang.getPointeeType(ty), seen))
        records.update(self.record_types(clang.getArrayElementType(ty), seen))
        for i in range(clang.Type_getNumTemplateArguments(ty)):
            records.update(self.record_types(clang.Type_getTemplateArgumentAsType(ty, i), seen))
        return records

    def operand(self, cursor):
        clang = self.clang
        ty = clang.getCursorType(cursor)
        records = self.record_types(ty)
        base = clang.getCanonicalType(ty)
        while base.kind in {101, 103, 104}:
            base = clang.getPointeeType(base)
        if clang.kind(cursor) == "ParmDecl" and base.kind in {1, 26}:  # unexposed or dependent
            # Dependent argument types expose their declaration through
            # TemplateRef even when getTypeDeclaration cannot resolve it.
            for child in clang.children(cursor):
                if clang.kind(child) in {"TemplateRef", "TypeRef"}:
                    declaration = clang.getCursorReferenced(child)
                    if clang.kind(declaration) in RECORD and self.location(declaration)[0]:
                        records.add(self.identity(declaration))
        return Operand(
            clang.spelling(cursor),
            self.normalized(clang.string(clang.getTypeSpelling(clang.getCanonicalType(ty)))),
            frozenset(records),
            bool(clang.CXXField_isMutable(cursor)),
        )

    def is_static(self, cursor):
        clang = self.clang
        parent = clang.getCursorSemanticParent(cursor)
        return (
            clang.kind(parent) in RECORD | {"Namespace", "TranslationUnit"}
            or clang.Cursor_getStorageClass(cursor) == 3
            or clang.getCursorTLSKind(cursor)
        )

    def callable_target(self, cursor, inherited):
        clang = self.clang
        kind = clang.kind(cursor)
        if kind == "ReturnStmt":
            return "return value"
        if kind in {"FieldDecl", "VarDecl"}:
            if kind == "FieldDecl" or self.is_static(cursor):
                return self.identity(cursor)
            return ""
        if kind in {"BinaryOperator", "CallExpr"}:
            children = clang.children(cursor)
            if (kind == "BinaryOperator" or clang.spelling(clang.getCursorReferenced(cursor)) == "operator=") and (
                len(children) >= 2 and clang.kind(children[0]) == "MemberRefExpr"
            ):
                return self.identity(clang.getCursorReferenced(children[0]))
        return inherited

    def immutable_element(self, ty, seen):
        clang = self.clang
        ty = clang.getCanonicalType(ty)
        element = clang.getArrayElementType(ty)
        if element.kind:
            return self.immutable_element(element, seen)
        if ty.kind in {101, 103, 104}:  # pointer and references
            return bool(clang.isConstQualifiedType(clang.getPointeeType(ty)))
        if ty.kind != 105:  # CXType_Record
            return 3 <= ty.kind <= 23 or ty.kind == 106  # arithmetic or enum
        key = tuple(ty.data)
        if key in seen:
            return True
        seen.add(key)
        decl = clang.getTypeDeclaration(ty)
        return all(
            not clang.CXXField_isMutable(field) and self.immutable_element(clang.getCursorType(field), seen)
            for field in clang.fields(ty) or clang.children(decl)
            if clang.kind(field) == "FieldDecl"
        ) and all(
            self.immutable_element(clang.getCursorType(base), seen)
            for base in clang.children(decl)
            if clang.kind(base) == "C++ base class specifier"
        )

    def descendants(self, cursor):
        yield cursor
        for child in self.clang.children(cursor):
            yield from self.descendants(child)

    def source_fields(self, expression):
        clang = self.clang
        kind = clang.kind(expression)
        if kind == "MemberRefExpr":
            field = clang.getCursorReferenced(expression)
            if clang.kind(field) == "FieldDecl" and self.location(field)[0]:
                yield self.identity(clang.getCursorSemanticParent(field)), self.operand(field)
            elif clang.kind(field) == "CXXMethod" and clang.spelling(field) in {"value", "get"}:
                for child in clang.children(expression):
                    yield from self.source_fields(child)
        elif kind == "DeclRefExpr":
            yield from self.aliases.get(clang.usr(clang.getCursorReferenced(expression)), ())
        elif kind in {"VarDecl", "UnexposedExpr", "ParenExpr", "UnaryOperator"} or (
            kind == "CallExpr" and (clang.spelling(expression) in {"get", "value", "operator*", "operator->"}
                or clang.CXXConstructor_isCopyConstructor(clang.getCursorReferenced(expression))
                or clang.CXXConstructor_isMoveConstructor(clang.getCursorReferenced(expression)))
        ):
            for child in clang.children(expression):
                yield from self.source_fields(child)

    def retained_default(self, condition, alternatives):
        clang = self.clang

        def literal(cursor):
            while clang.kind(cursor) in {"UnexposedExpr", "ParenExpr", "UnaryOperator"}:
                children = clang.children(cursor)
                if len(children) != 1:
                    return False
                cursor = children[0]
            return clang.kind(cursor).endswith(("Literal", "LiteralExpr"))

        if all(literal(alt) for alt in alternatives):
            return None
        for node in self.descendants(condition):
            if clang.kind(node) != "MemberRefExpr":
                continue
            ref = clang.getCursorReferenced(node)
            if not self.location(ref)[0] or clang.kind(ref) != "FieldDecl":
                continue
            owner = self.identity(clang.getCursorSemanticParent(ref))
            if record_named(owner, RESULTS | OWNERS) and any(
                record_named(name, RESULTS) for name in self.operand(ref).records
            ):
                return self.identity(ref)
        return None

    def observe_export(self, cursor, kind, owner, file):
        name = owner.partition(" [")[0]
        if name not in self.exported_readers:
            return
        clang = self.clang
        if kind == "FunctionTemplate":
            offset = C.c_uint()
            clang.getExpansionLocation(clang.getCursorLocation(cursor), None, None, None, C.byref(offset))
            self.facts.export_templates[name, Path(self.native, file), offset.value] = owner
        else:
            symbol = clang.string(clang.Cursor_getMangling(cursor))
            self.facts.export_owners[symbol].add(owner)

    def visit(self, cursor, function="", call="", target="", record=""):
        clang = self.clang
        kind = clang.kind(cursor)
        file, line = self.location(cursor)
        if not file and kind != "TranslationUnit":
            return
        if kind in RECORD:
            record = self.identity(cursor)
        if kind in FUNCTION:
            function = self.identity(cursor)
            if self.exported_readers:
                self.observe_export(cursor, kind, function, file)
            call = target = ""
            parameters = [child for child in clang.children(cursor) if clang.kind(child) == "ParmDecl"]
            operands = [self.operand(child) for child in parameters]
            records = [name.rsplit("::", 1)[-1] for op in operands for name in op.records]
            single_system = records.count("CompiledSystem") == 1 and not {
                "EquilibriumProblem",
                "Observation",
                "FitRequest",
                "HelmholtzModel",
            }.intersection(records)
            for position, (child, operand) in enumerate(zip(parameters, operands), 1):
                arg_file, arg_line = self.location(child)
                omit = single_system and bool(re.fullmatch(r"const (?:\w+::)*CompiledSystem &", operand.type))
                self.facts.parameters.setdefault(
                    (clang.usr(cursor), position), (function, position, operand, arg_file, arg_line, omit)
                )
        if kind in {"FieldDecl", "C++ base class specifier"} or (kind == "VarDecl" and self.is_static(cursor)):
            operand = self.operand(cursor)
            if kind == "VarDecl":
                ty = clang.getCanonicalType(clang.getCursorType(cursor))
                if not (clang.isConstQualifiedType(ty) and self.immutable_element(ty, set())):
                    self.facts.storage.setdefault(
                        clang.usr(cursor),
                        (
                            "static",
                            self.identity(clang.getCursorSemanticParent(cursor)),
                            operand,
                            file,
                            line,
                        ),
                    )
            else:
                self.facts.record_operands[record].update(operand.records)
                self.facts.storage.setdefault(
                    clang.usr(cursor) or (record, operand, file, line), ("member", record, operand, file, line)
                )
        elif kind == "VarDecl" and function:
            records = self.record_types(clang.getCursorType(cursor))
            if records:
                fields = {
                    (owner, operand)
                    for owner, operand in self.source_fields(cursor)
                    if records.intersection(operand.records)
                }
                if fields:
                    self.aliases[clang.usr(cursor)] = fields
        if kind == "CallExpr" and function:
            called = clang.getCursorReferenced(cursor)
            if self.location(called)[0]:
                call = self.identity(called)
        if kind == "MemberRefExpr" and function and call:
            ref = clang.getCursorReferenced(cursor)
            if clang.kind(ref) == "FieldDecl" and self.location(ref)[0]:
                operand = self.operand(ref)
                if operand.records:
                    source = self.identity(clang.getCursorSemanticParent(ref))
                    self.facts.uses.add(self.occurrence(cursor, (function, source, operand, call, file, line)))
        if kind == "DeclRefExpr" and function and call:
            for source, operand in self.aliases.get(clang.usr(clang.getCursorReferenced(cursor)), ()):
                self.facts.uses.add(self.occurrence(cursor, (function, source, operand, call, file, line)))
        target = self.callable_target(cursor, target)
        children = clang.children(cursor)
        if kind == "ConditionalOperator" and function and len(children) == 3:
            field = self.retained_default(children[0], children[1:])
            if field:
                self.facts.expressions.add(
                    self.occurrence(cursor, Site("default", function, f"{field} selects an alternative", file, line))
                )
        if kind == "LambdaExpr" and function and target:
            if any(
                clang.getCanonicalType(clang.getCursorType(field)).kind in {101, 103, 104}
                for field in clang.fields(clang.getCursorType(cursor))
            ):
                self.facts.expressions.add(self.occurrence(cursor, Site("callback", function, target, file, line)))
            target = ""
        for child in children:
            self.visit(child, function, call, target, record)


class UnitFacts:
    def __init__(self):
        self.record_operands = defaultdict(set)
        self.storage = {}
        self.parameters = {}
        self.uses = set()
        self.expressions = set()
        self.inclusions = set()
        self.export_owners = defaultdict(set)
        self.export_templates = {}

    def merge(self, unit):
        for record, operands in unit.record_operands.items():
            self.record_operands[record].update(operands)
        for key, declaration in unit.storage.items():
            self.storage.setdefault(key, declaration)
        for key, parameter in unit.parameters.items():
            self.parameters.setdefault(key, parameter)
        self.uses.update(unit.uses)
        self.expressions.update(unit.expressions)

    def sites(self):
        storage = self.storage.values()
        retained = {name for _, _, op, _, _ in storage for name in op.records if record_named(name, RESULTS)}
        roots = {name for name in self.record_operands if record_named(name, OWNERS) or record_named(name, {"Trace"})}
        roots.update(name for form, _, operand, _, _ in storage if form == "static" for name in operand.records)
        declarations = {"FixedParameters", "Observation", "EquilibriumProblem", "FitRequest"}

        def reachable(filter_declarations):
            pending = list(roots)
            reached = set()
            while pending:
                owner = pending.pop()
                if owner in reached or (filter_declarations and record_named(owner, declarations)):
                    continue
                reached.add(owner)
                pending.extend(self.record_operands.get(owner, set()) - retained)
            return reached

        owners = reachable(False)
        unfiltered = reachable(True)

        def is_retained(operand):
            return any(record_named(name, RESULTS) for name in operand.records)

        sites = [site for site, _, _ in self.expressions]
        for form, owner, operand, file, line in storage:
            callable_member = operand.type.startswith("std::function<")
            if (
                form == "static"
                or owner in unfiltered
                or callable_member
                or owner in owners
                and (operand.mutable or any(record_named(name, RESULTS | OWNERS) for name in operand.records))
            ):
                sites.append(Site(form, owner, f"{operand.name}: {operand.type}", file, line))

        readers = set()
        for owner, position, operand, file, line, omit in self.parameters.values():
            if is_retained(operand):
                readers.add(owner)
                if omit:
                    continue
                sites.append(
                    Site(
                        "reader",
                        owner,
                        f"parameter {position}: {operand.type}",
                        file,
                        line,
                    )
                )
        for (reader, owner, operand, call, file, line), _, _ in self.uses:
            if call in readers and is_retained(operand) and (owner in owners or record_named(owner, RESULTS)):
                sites.append(
                    Site(
                        "forward",
                        reader,
                        f"{call} ← {owner}::{operand.name}",
                        file,
                        line,
                    )
                )
        return sorted(sites)


def production_commands(root, build):
    native = root / "engine/native"
    declared = set(
        re.findall(
            r"['\"](native/[^'\"\s]+\.cpp)['\"]",
            (root / "engine/meson.build").read_text(),
        )
    )
    sources = {str(path.relative_to(root / "engine")) for path in native.rglob("*.cpp")}
    if sources != declared:
        raise RuntimeError(f"native sources and Meson disagree: {sorted(sources ^ declared)}")
    commands = []
    seen = set()
    for entry in json.loads((build / "compile_commands.json").read_text()):
        directory = Path(entry["directory"])
        source = (directory / entry["file"]).resolve()
        if not source.is_relative_to(native):
            continue
        relative = str(source.relative_to(root / "engine"))
        seen.add(relative)
        args = list(entry["arguments"]) if "arguments" in entry else shlex.split(entry["command"])
        if Path(args[0]).name in {"ccache", "sccache"}:
            args.pop(0)
        args.pop(0)  # libclang supplies its own compiler driver
        filtered = iter(args)
        compile_args = []
        for arg in filtered:
            if arg in {"-o", "-MF", "-MQ", "-MT"}:
                next(filtered)
            elif arg not in {"-c", "-MD", "-MMD"} and arg != entry["file"]:
                compile_args.append(arg)
        commands.append((directory, source, tuple(compile_args)))
    if seen != declared:
        raise RuntimeError(f"production compile database coverage differs from Meson: {sorted(seen ^ declared)}")
    return list(dict.fromkeys(commands))


@cache
def clang_library():
    return Clang()


def extract_unit(root, resource, overlays, exported_readers, track_inclusions, command):
    directory, source, args = command
    clang = clang_library()
    inventory = Inventory(clang, root / "engine/native", directory, exported_readers)
    unsaved = (UnsavedFile * len(overlays))(
        *(UnsavedFile(str(path).encode(), contents, len(contents)) for path, contents in overlays.items())
    )
    arguments = [f"-working-directory={directory}", f"-resource-dir={resource}", *args]
    argv = (C.c_char_p * len(arguments))(*(arg.encode() for arg in arguments))
    index = clang.createIndex(0, 0)
    try:
        unit = clang.parseTranslationUnit(index, str(source).encode(), argv, len(argv), unsaved, len(unsaved), 0)
        if not unit:
            raise RuntimeError(f"Clang could not inspect {source.relative_to(root)}")
        try:
            errors = []
            for i in range(clang.getNumDiagnostics(unit)):
                diagnostic = clang.getDiagnostic(unit, i)
                if clang.getDiagnosticSeverity(diagnostic) >= 3:  # CXDiagnostic_Error
                    errors.append(clang.string(clang.formatDiagnostic(diagnostic, 0)))
                clang.disposeDiagnostic(diagnostic)
            if errors:
                raise RuntimeError(f"Clang could not inspect {source.relative_to(root)}: " + "\n".join(errors))
            inventory.visit(clang.getTranslationUnitCursor(unit))
            if track_inclusions:
                @InclusionVisit
                def record_inclusion(file, stack, depth, data):
                    name = clang.string(clang.getFileName(file))
                    inventory.facts.inclusions.add((directory / name).resolve())

                clang.getInclusions(unit, record_inclusion, None)
            return inventory.facts
        finally:
            clang.disposeTranslationUnit(unit)
    finally:
        clang.disposeIndex(index)


def _extract_worker(
    extractor, root, resource, overlays, exported_readers, track_inclusions, result_dir, task_conn, done_conn,
):
    try:
        while True:
            try:
                item = task_conn.recv()
            except EOFError:
                break
            if item is None:
                break
            index, command = item
            try:
                payload = (True, extractor(root, resource, overlays, exported_readers, track_inclusions, command))
            except Exception as error:
                try:
                    pickle.dumps(error, protocol=pickle.HIGHEST_PROTOCOL)
                except Exception:
                    error = RuntimeError(str(error))
                payload = (False, error)
            target = Path(result_dir) / f"{index}.pkl"
            part = Path(result_dir) / f"{index}.pkl.tmp"
            with part.open("wb") as handle:
                pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(part, target)
            done_conn.send(index)
    finally:
        task_conn.close()
        done_conn.close()


def extract_units(root, commands, overlays, jobs, *, exported_readers=(), track_inclusions=False, timeout=None):
    if not commands:
        return
    resource = subprocess.check_output(["clang++-18", "-print-resource-dir"], text=True).strip()
    extract = partial(extract_unit, root, resource, overlays, exported_readers, track_inclusions)
    workers = 1
    if jobs != 1 and len(commands) > 1:
        limit = int(subprocess.check_output([Path(__file__).with_name("build-jobs"), "1024"], text=True))
        workers = min(limit, jobs or limit, len(commands))
    if workers == 1:
        yield from map(extract, commands)
        return
    budget = float(os.environ.get("EPCSAFT_NATIVE_REUSE_TIMEOUT", "600")) if timeout is None else float(timeout)
    deadline = time.monotonic() + budget
    results: list[UnitFacts | None] = [None] * len(commands)
    ctx = get_context("spawn")
    with tempfile.TemporaryDirectory(prefix="epcsaft-native-reuse-") as result_dir:
        procs = []
        task_sends = []
        done_recvs = []
        alive = [True] * workers
        try:
            for _ in range(workers):
                task_recv, task_send = ctx.Pipe(duplex=False)
                done_recv, done_send = ctx.Pipe(duplex=False)
                proc = ctx.Process(
                    target=_extract_worker,
                    args=(
                        extract_unit, root, resource, overlays, exported_readers,
                        track_inclusions, result_dir, task_recv, done_send,
                    ),
                )
                proc.start()
                task_recv.close()
                done_send.close()
                procs.append(proc)
                task_sends.append(task_send)
                done_recvs.append(done_recv)

            next_index = 0
            active: dict[int, int] = {}
            earliest_error: tuple[int, BaseException] | None = None

            def dispatch() -> None:
                nonlocal next_index
                if earliest_error is not None:
                    return
                for wid in range(workers):
                    if next_index >= len(commands):
                        break
                    if alive[wid] and wid not in active:
                        task_sends[wid].send((next_index, commands[next_index]))
                        active[wid] = next_index
                        next_index += 1

            dispatch()
            while active:
                if earliest_error is not None and all(idx > earliest_error[0] for idx in active.values()):
                    break
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    detail = f"; earlier completed error: {earliest_error[1]}" if earliest_error else ""
                    raise TimeoutError(
                        f"native reuse AST extraction timed out after {budget:.1f}s with {len(active)} unit(s) running{detail}"
                    )
                handle_to_worker: dict[object, tuple[int, str]] = {}
                for wid in active:
                    handle_to_worker[done_recvs[wid]] = (wid, "done")
                    handle_to_worker[procs[wid].sentinel] = (wid, "exit")
                ready = wait_connections(list(handle_to_worker), timeout=remaining)
                if not ready:
                    detail = f"; earlier completed error: {earliest_error[1]}" if earliest_error else ""
                    raise TimeoutError(
                        f"native reuse AST extraction timed out after {budget:.1f}s with {len(active)} unit(s) running{detail}"
                    )
                for handle in ready:
                    wid, kind = handle_to_worker[handle]
                    if wid not in active:
                        continue
                    if kind == "done":
                        try:
                            index = done_recvs[wid].recv()
                        except EOFError:
                            continue
                        active.pop(wid, None)
                        with (Path(result_dir) / f"{index}.pkl").open("rb") as f:
                            ok, value = pickle.load(f)
                        if ok:
                            results[index] = value
                        elif earliest_error is None or index < earliest_error[0]:
                            earliest_error = (index, value)
                    elif kind == "exit":
                        index = active.pop(wid)
                        alive[wid] = False
                        err = RuntimeError(
                            f"native reuse worker exited unexpectedly (code {procs[wid].exitcode}) "
                            f"while inspecting {commands[index][1]}"
                        )
                        if earliest_error is None or index < earliest_error[0]:
                            earliest_error = (index, err)
                dispatch()

            if earliest_error is not None:
                raise earliest_error[1]
            for wid, send in enumerate(task_sends):
                if alive[wid]:
                    try:
                        send.send(None)
                    except OSError:
                        pass
            for proc in procs:
                proc.join(timeout=2.0)
        finally:
            for send in task_sends:
                send.close()
            for recv in done_recvs:
                recv.close()
            for proc in procs:
                if proc.is_alive():
                    proc.terminate()
            for proc in procs:
                proc.join(timeout=2.0)
                if proc.is_alive():
                    proc.kill()
                    proc.join(timeout=1.0)
    # The first declaration wins in the merge, so yield in compile database order.
    for unit in results:
        assert unit is not None
        yield unit


def scan(root, commands, overlays=None, exports=None, *, jobs=None, baseline=None):
    overlays = overlays or {}
    unchanged = {
        command: unit
        for command, unit in (baseline or {}).items()
        if command[1] not in overlays and unit.inclusions.isdisjoint(overlays)
    }
    pending = [command for command in commands if command not in unchanged]
    readers = exports.readers if exports is not None else ()
    facts = UnitFacts()
    with closing(extract_units(root, pending, overlays, jobs, exported_readers=readers)) as updated:
        for command in commands:
            unit = unchanged[command] if command in unchanged else next(updated)
            facts.merge(unit)
            if exports is not None:
                exports.merge(command, unit)
    return facts.sites()


def inspect(root: Path, build: Path, revision: str | None = None, exports=None, *, jobs=None) -> tuple[int, list[Site]]:
    commands = production_commands(root, build)
    overlays = {}
    if revision:
        revision = subprocess.check_output(["git", "rev-parse", "--verify", revision], cwd=root, text=True).strip()
        changed = subprocess.check_output(
            [
                "git",
                "diff",
                "--name-status",
                "--no-renames",
                "-z",
                revision,
                "--",
                "engine/native",
                "engine/meson.build",
            ],
            cwd=root,
        )
        fields = iter(changed.decode().split("\0"))
        for status, path in zip(fields, fields):
            if path == "engine/meson.build" or path.endswith(".cpp") and status in {"A", "D"}:
                raise RuntimeError("the requested revision needs a production compile database of its own")
            if status != "A":
                overlays[root / path] = subprocess.check_output(["git", "show", f"{revision}:{path}"], cwd=root)
    return len(commands), scan(root, commands, overlays, exports, jobs=jobs)


def table(revision: str, units: int, sites: list[Site]) -> str:
    counts = Counter(site.kind for site in sites)
    lines = [
        "# Native retained-result inventory",
        "",
        f"Generated from production revision `{revision}` with Clang 18.",
        f"Inspected {units} translation units and flagged {len(sites)} entries.",
        "",
        "| Kind | Entries |",
        "| --- | ---: |",
        *(f"| {kind} | {count} |" for kind, count in sorted(counts.items())),
        "",
        "| Kind | Owner or reader | Operand | Location under engine/native |",
        "| --- | --- | --- | --- |",
    ]
    for site in sites:
        owner = site.owner.replace("|", r"\|")
        operand = site.operand.replace("|", r"\|")
        lines.append(f"| {site.kind} | `{owner}` | `{operand}` | `{site.file}:{site.line}` |")
    return "\n".join(lines) + "\n"


LEDGER_COLUMNS = ("kind", "owner", "operand", "count", "disposition", "reason")
DISPOSITIONS = {"contract", "confined", "removed", "false positive"}


def ledger_rows(path):
    rows = {}
    if path.exists():
        with path.open(newline="") as source:
            reader = csv.reader(source, delimiter="\t")
            if next(reader, None) != list(LEDGER_COLUMNS):
                raise ValueError(f"{path}: invalid ledger header")
            for row in reader:
                if len(row) != len(LEDGER_COLUMNS) or tuple(row[:3]) in rows:
                    raise ValueError(f"{path}:{reader.line_num}: malformed or duplicate classification")
                rows[tuple(row[:3])] = tuple(row[3:])
    return rows


def classify(path, sites, update=False):
    actual = defaultdict(list)
    for site in sites:
        actual[site.key].append(f"{site.file}:{site.line}")
    rows = ledger_rows(path)
    if update:
        with path.open("w", newline="") as target:
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            writer.writerow(LEDGER_COLUMNS)
            for key in sorted(actual):
                _, disposition, reason = rows.get(key, ("", "", ""))
                writer.writerow((*key, len(actual[key]), disposition, reason))
    failures = []
    for key in sorted(actual.keys() | rows.keys()):
        count, disposition, reason = rows.get(key, ("0", "", ""))
        locations = actual.get(key, [])
        if key not in rows:
            problem = "unclassified key"
        elif not locations:
            problem = "stale row"
        elif str(len(locations)) != count:
            problem = "count mismatch"
        elif disposition not in DISPOSITIONS:
            problem = "unknown disposition"
        elif not reason.strip():
            problem = "empty reason"
        else:
            continue
        failures.append(
            f"{problem}: {' | '.join(key)}; recorded={count} actual={len(locations)}; {', '.join(locations)}"
        )
    return failures


def self_test(root, build, *, jobs=None):
    commands = production_commands(root, build)

    entries = json.loads((build / "compile_commands.json").read_text())
    without_asl = [entry for entry in entries if Path(entry["file"]).name != "asl_adapter.cpp"]
    with tempfile.TemporaryDirectory(dir=build) as temporary:
        incomplete = Path(temporary)
        (incomplete / "compile_commands.json").write_text(json.dumps(without_asl))
        try:
            production_commands(root, incomplete)
        except RuntimeError as error:
            assert "native/bindings/asl_adapter.cpp" in str(error), error
        else:
            raise AssertionError("omitted native ASL translation unit was accepted")
    yield "compile database missing the production ASL translation unit refused"

    # The production controls each compare one source file, under all its compile commands.
    mutation_files = {"fit.cpp", "phase_boundary.cpp", "observations.cpp", "helmholtz_model.cpp"}
    mutation_commands = [command for command in commands if command[1].name in mutation_files]
    baseline = dict(zip(
        mutation_commands, extract_units(root, mutation_commands, {}, jobs, track_inclusions=True), strict=True
    ))

    def compare(file, mutate):
        selected = [command for command in mutation_commands if command[1].name == file]
        assert selected, f"missing mutation translation unit {file}"
        source = selected[0][1]
        before = scan(root, selected, baseline=baseline)
        after = scan(root, selected, {source: mutate(source.read_text()).encode()}, jobs=jobs, baseline=baseline)
        return before, after

    def additions(file, mutate):
        before, after = compare(file, mutate)
        counts = Counter(site.key for site in before)
        growth = Counter(site.key for site in after) - counts
        return [site for site in after if site.key in growth]

    for name in ("column_buffer", "trial_dimension"):

        def alias(text, name=name):
            text = text.replace(
                "struct ObservationEvaluator::Impl final {",
                f"struct ObservationEvaluator::Impl final {{\n"
                f"    using Column = std::optional<Prediction>;\n"
                f"    Column {name};\n",
                1,
            )
            marker = '        core::Scope scope("fit_evaluation");'
            assert marker in text
            return text.replace(
                marker,
                f"        if ({name} && {name}->value) {{ out.predictions = {{*{name}->value}}; return true; }}\n{marker}",
                1,
            )

        sites = additions("fit.cpp", alias)
        assert any(
            site.kind == "member" and "ObservationEvaluator::Impl" in site.owner and site.operand.startswith(name + ":")
            for site in sites
        ), sites
        yield f"aliased std::optional<Prediction> in ObservationEvaluator::Impl::{name} flagged"

    def stale(text):
        current = "density_branches_at(c, c.prepare(result.coordinates, true), anchors, initial, scope, limits)"
        assert current in text
        return text.replace(
            current,
            "density_branches_at(c, *result.prepared_endpoint, anchors, initial, scope, limits)",
            1,
        )

    sites = additions("phase_boundary.cpp", stale)
    assert any(
        site.kind == "forward"
        and "::check_density_branches " in site.owner
        and "::density_branches_at " in site.operand
        and "::prepared_endpoint" in site.operand
        for site in sites
    ), sites
    assert not any(site.kind == "reader" for site in sites), sites
    yield "stale PhasePoint forwarding flagged in check_density_branches with its declaration unchanged"

    def static_cache(text):
        marker = '        core::Scope scope("fit_evaluation");'
        assert marker in text
        return text.replace(
            marker,
            """        static thread_local std::optional<Prediction> saved_row;
        if (saved_row && saved_row->value) {
            out.predictions = {*saved_row->value};
            return true;
        }
"""
            + marker,
            1,
        )

    sites = additions("fit.cpp", static_cache)
    assert any(site.kind == "static" and site.operand.startswith("saved_row:") for site in sites), sites
    yield "thread-local static Prediction cache flagged"

    def raw_pointer(text):
        return (
            text
            + """
namespace epcsaft {
std::function<double()> retained_pressure(const State* state) {
    return [state] { return state->pressure; };
}
}
"""
        )

    sites = additions("phase_boundary.cpp", raw_pointer)
    assert any(site.kind == "callback" and "::retained_pressure " in site.owner for site in sites), sites
    yield "returned callable capturing a raw State pointer flagged"

    def refused_projection(text):
        return (
            text
            + """
namespace epcsaft::regression {
double replay_activity(const Prediction& prediction) {
    return prediction.activity ? prediction.activity->mean_ionic_molality_scale : 1.0;
}
}
"""
        )

    sites = additions("observations.cpp", refused_projection)
    assert any(
        site.kind == "default" and "::replay_activity " in site.owner and "::Prediction::activity" in site.operand
        for site in sites
    ), sites
    yield "numeric fallback from an absent retained activity flagged"

    def shared_spinodal_output(text):
        marker = "    static SpinodalSearch scan(const CompiledSystem&, const DriverLimits*, double anchor,"
        assert marker in text
        plant = """    static void shared_output(const CompiledSystem& c, const SpinodalSearch& carried) {
        static SpinodalWorkspace shared;
        shared.diagnostics.emplace();
        spinodal_search(c, nullptr, carried.seed, &carried, &*shared.diagnostics);
    }
"""
        return text.replace(marker, plant + marker, 1)

    sites = additions("phase_boundary.cpp", shared_spinodal_output)
    assert any(
        site.kind == "forward" and "::shared_output " in site.owner and "::SpinodalWorkspace::diagnostics" in site.operand
        for site in sites
    ), sites
    yield "carried spinodal output forwarded into shared diagnostics flagged"

    def move_lambda(text):
        marker = "const bool cppad_initialized ="
        assert marker in text
        return text.replace(marker, "\n" + marker, 1)

    before, after = compare("helmholtz_model.cpp", move_lambda)
    assert Counter(site.key for site in before) == Counter(site.key for site in after)
    assert not any(str(root) in part for site in after for part in site.key)
    yield "moving cppad_initialized by a line preserves all production keys and counts"

    with tempfile.TemporaryDirectory(dir=build) as temporary:
        fixture = Path(temporary)
        native = fixture / "engine/native"
        native.mkdir(parents=True)
        header = native / "fixture.hpp"
        header.write_text("""
#pragma once
#include <functional>
#include <optional>
namespace nanobind { template<class T> struct class_ {}; template<class T> struct ref { T* p; }; }
namespace epcsaft {
struct State { int value; };
namespace foreign { struct State {}; }
struct Hidden { int plain; };
struct Shared { int reachable; };
struct FixedParameters { int plain; mutable int scratch; State* kept; Hidden hidden; Shared shared; std::function<int()> fn; };
struct CompiledSystem { State* result; };
struct HelmholtzModel { FixedParameters params; Shared shared; CompiledSystem system; std::optional<CompiledSystem> prepared; };
struct Trace { int spans; };
struct Writable { State* p; };
struct ReadOnly { const State* p; };
struct Changed { mutable int value; };
inline const Writable writable{};
inline const ReadOnly readonly{};
inline const Changed changed{};
inline const int constant[] = {1, 2};
void read(const CompiledSystem&);
void read_two(const CompiledSystem&, const CompiledSystem&);
void provenance(const CompiledSystem&, const HelmholtzModel&);
void write(CompiledSystem&);
void read_state(const State&);
void bound(nanobind::class_<State>);
void ref(nanobind::ref<State>);
void other(foreign::State);
#define TWICE(x) x; x
inline void replay(const HelmholtzModel& model) {
    const auto& alias = model.system;
    read(alias);
    TWICE(read(model.system));
}
inline void copied_system(const HelmholtzModel& m) { const auto local = m.system; read(local); }
inline void prepared_value(const HelmholtzModel& m) { const auto& local = m.prepared.value(); read(local); }
inline int fallback(const CompiledSystem& s, int x) { return s.result ? x : 1; }
inline int choice(const CompiledSystem& s) { return s.result ? 4 : 3; }
inline auto captured(int& x) { return [&] { return x; }; }
inline auto copied(int State::* p) { return [p](State s) { return s.*p; }; }
}
""")
        first, second = native / "a.cpp", native / "b.cpp"
        first.write_text('#include "fixture.hpp"\nvoid epcsaft::read_state(const State&) {}\n')
        second.write_text('#include "fixture.hpp"\n')
        two = [(native, path, ("-std=c++20",)) for path in (first, second)]
        baseline = dict(zip(two, extract_units(fixture, two, {}, jobs, track_inclusions=True), strict=True))
        sites = scan(fixture, two, baseline=baseline)

        def matching(kind, owner, operand=""):
            return [s for s in sites if s.kind == kind and owner in s.owner and operand in s.operand]

        assert len(matching("reader", "::read_state ")) == 1
        assert len(matching("forward", "::replay ", "::system")) == 3
        for owner, field in (("::copied_system ", "::system"), ("::prepared_value ", "::prepared")):
            assert len(matching("forward", owner, field)) == 1, f"missing retained-field alias in {owner}"
        duplicate = header.read_text().replace("read(alias);", "read(alias); read(alias);")
        planted = scan(fixture, two, {header: duplicate.encode()}, jobs=jobs, baseline=baseline)
        key = matching("forward", "::replay ", "::system")[0].key
        assert Counter(s.key for s in planted)[key] == 4
        yield "two translation units count one reader, a local alias and both macro evaluations; duplicate call increases count"
        assert matching("member", "FixedParameters", "scratch:") and matching("member", "FixedParameters", "kept:")
        assert matching("member", "FixedParameters", "fn:") and not matching("member", "FixedParameters", "plain:")
        assert matching("member", "::Shared", "reachable:") and not matching("member", "::Hidden", "plain:")
        assert matching("member", "::Trace", "spans:")
        assert (
            not matching("reader", "::read ")
            and not matching("reader", "::bound ")
            and not matching("reader", "::other ")
        )
        assert len(matching("reader", "::read_two ")) == 2 and matching("reader", "::write ")
        assert matching("reader", "::provenance ", "CompiledSystem") and matching("reader", "::ref ")
        assert matching("static", "epcsaft", "writable:") and matching("static", "epcsaft", "changed:")
        assert not matching("static", "epcsaft", "readonly:") and not matching("static", "epcsaft", "constant:")
        assert matching("callback", "::captured ") and not matching("callback", "::copied ")
        assert matching("default", "::fallback ") and not matching("default", "::choice ")
        yield "declaration reachability, compiled-system operands, State and bindings, const storage, closure captures and ternaries classified"
        ledger = fixture / "classification.tsv"
        site = sites[0]
        for problem, entries, count, disposition, reason in (
            ("unclassified key", [site], None, "", ""),
            ("stale row", [], 1, "contract", "bound"),
            ("count mismatch", [site, site], 1, "contract", "bound"),
            ("empty reason", [site], 1, "contract", " "),
            ("unknown disposition", [site], 1, "unchecked", "bound"),
        ):
            with ledger.open("w", newline="") as target:
                writer = csv.writer(target, delimiter="\t")
                writer.writerow(LEDGER_COLUMNS)
                if count is not None:
                    writer.writerow((*site.key, count, disposition, reason))
            errors = classify(ledger, entries)
            assert len(errors) == 1 and errors[0].startswith(problem), errors
        yield "ledger refuses unclassified keys, stale rows, differing counts, empty reasons and unknown dispositions"
