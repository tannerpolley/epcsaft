"""Audit a Linux release cdylib and compare its sibling rlib with funcadd.h."""

import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
RUST = HERE.parents[2]
HEADER = HERE.parent / "include"


def output(*args):
    return subprocess.check_output(args, text=True)


def audit(library):
    exports = output("nm", "-D", "--defined-only", library).splitlines()
    if len(exports) != 1 or exports[0].split()[1:] != ["T", "funcadd_ASL"]:
        raise RuntimeError(f"unexpected dynamic exports {exports}")
    print(f"sole export: {exports[0]}")
    dynamic = output("readelf", "-d", library)
    flags = next((line for line in dynamic.splitlines() if "(FLAGS_1)" in line), "")
    if not {"NOW", "NODELETE"}.issubset(flags.split()):
        raise RuntimeError(f"NOW or NODELETE missing: {flags}")
    print(flags.strip())
    needed = re.findall(r"\(NEEDED\).*?\[(.*?)\]", dynamic)
    resolved = output("ldd", library)
    if "not found" in resolved:
        raise RuntimeError(resolved)
    if any(
        re.search(
            r"lib(?:stdc|c)\+\+|python|epcsaft_native|fortran|ifcore|ifport|ipopt|blas|lapack|mumps|pounce|highs|sundials|gurobi|cplex|quadmath|flang",
            dep,
            re.I,
        )
        for dep in needed + resolved.splitlines()
    ):
        raise RuntimeError(f"forbidden dependency in {needed}")
    print("NEEDED:", ", ".join(needed))


def probe(library, directory):
    binary = directory / "abi"
    subprocess.run(
        [
            "clang-18",
            "-std=c11",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-I",
            HEADER,
            HERE / "abi.c",
            "-ldl",
            "-o",
            binary,
        ],
        check=True,
    )
    prop = (RUST.parent / "tests/fixtures/asl/property.v5.txt").read_text()
    # Use the same serialized model for all three wire envelopes.
    model = prop.removeprefix("23:epcsaft.asl.property.v5,1:0,").removesuffix("6:solids,1:0,")
    ionic = (
        "30:epcsaft.asl.ionic_reference.v1," + model
        + "17:solvent_fractions,1:3,6:0x1p+0,6:0x0p+0,6:0x0p+0,"
        "4:ions,1:2,1:1,1:2,13:stoichiometry,1:2,1:1,1:1,"
    )
    equilibrium = (RUST.parent / "tests/fixtures/asl/equilibrium.v9.txt").read_text()
    margin = (
        "27:epcsaft.asl.phase_margin.v1," + model
        + "6:parent,1:0,5:trial,1:1,7:support,1:1,1:0,11:composition,1:1,6:0x1p+0,"
    )
    rows = output(binary, library, prop, ionic, equilibrium, margin).splitlines()
    # Compile C's measured sizes, alignments and offsets as Rust const assertions.
    checks = ["use epcsaft_asl::ffi::{AmplExports, Arglist as arglist};"]
    for row in rows:
        struct, field, value = row.split()
        if field.isdigit():
            checks.append(f"const _: () = assert!(size_of::<{struct}>() == {field});")
            checks.append(f"const _: () = assert!(align_of::<{struct}>() == {value});")
        else:
            checks.append(
                f"const _: () = assert!(std::mem::offset_of!({struct}, {field}) == {value});"
            )
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "--crate-type=lib",
            "--emit=metadata",
            "-L",
            f"dependency={library.parent / 'deps'}",
            "--extern",
            f"epcsaft_asl={library.with_suffix('.rlib')}",
            "--out-dir",
            directory,
            "-",
        ],
        input="\n".join(checks),
        cwd=RUST,
        text=True,
        check=True,
    )
    print("dlopen/dlsym/funcadd_ASL: PASS (45 registrations and live equilibrium, pressure, ionic and margin calls)")
    for name in ("AmplExports", "arglist"):
        layout = [row.split() for row in rows if row.startswith(name + " ")]
        _, size, alignment = layout[0]
        print(f"{name}: size={size} align={alignment} offsets={len(layout) - 1} PASS")


if __name__ == "__main__":
    path = Path(sys.argv[1]).resolve(strict=True)
    audit(path)
    with TemporaryDirectory() as temp:
        probe(path, Path(temp))
