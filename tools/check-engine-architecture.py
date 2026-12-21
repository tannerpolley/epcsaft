#!/usr/bin/env python3
"""Structural rules for the native Engine and the public Python surface."""

from __future__ import annotations
import __future__

import ast
import dataclasses
import enum
import inspect
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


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
        findings = []
        for node in body:
            if not isinstance(node, ast.FunctionDef) or node.name.startswith("_"):
                continue
            if any(isinstance(d, ast.Name) and d.id == "property" for d in node.decorator_list):
                if callable(getattr(owner, node.name, None)):
                    findings.append(f"{where}{node.name}: stub property is callable in the extension")
                continue
            if any(isinstance(d, ast.Attribute) and d.attr == "setter" for d in node.decorator_list):
                if getattr(getattr(owner, node.name, None), "fset", None) is None:
                    findings.append(f"{where}{node.name}: missing property setter")
                continue
            try:
                signature = inspect.signature(getattr(owner, node.name))
            except (AttributeError, TypeError, ValueError) as error:
                findings.append(f"{where}{node.name}: missing signature ({error})")
                continue
            native = list(signature.parameters)
            overload = any(isinstance(d, ast.Name) and d.id == "overload" for d in node.decorator_list)
            if overload:
                # Shorter overloads may omit optional trailing parameters.
                size = len(arguments(node))
                if all(p.default is not inspect.Parameter.empty for p in list(signature.parameters.values())[size:]):
                    native = native[:size]
            if arguments(node) != native:
                findings.append(f"{where}{node.name}: stub arguments {arguments(node)}, extension {native}")
        return findings

    tree = ast.parse((ROOT / "engine" / "src" / "epcsaft" / "_core.pyi").read_text(encoding="utf-8"))
    public = {name for name in dir(_core) if not name.startswith("_")
              and getattr(_core, name) is not __future__.annotations}
    findings = mismatch("_core", declared(tree.body), public)
    findings += argument_names("", tree.body, _core)
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and hasattr(_core, node.name):
            native = getattr(_core, node.name)
            if issubclass(native, enum.Enum):
                members = set(native.__members__)
            else:
                members = {name for name in vars(native) if not name.startswith("_")}
                if dataclasses.is_dataclass(native):
                    inherited = {field.name for base in native.__bases__ if dataclasses.is_dataclass(base)
                                 for field in dataclasses.fields(base)}
                    members.update(field.name for field in dataclasses.fields(native)
                                   if not field.name.startswith("_") and field.name not in inherited)
            instance_fields = {n.target.id for n in node.body if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name)} if issubclass(native, BaseException) else set()
            # Native translators attach exception fields to instances, not their classes.
            findings += mismatch(node.name, declared(node.body) - instance_fields, members)
            findings += argument_names(f"{node.name}.", node.body, native)
    return findings


if __name__ == "__main__":
    errors = rule_stub_matches_extension()
    for error in errors:
        print(error)
    raise SystemExit(bool(errors))
