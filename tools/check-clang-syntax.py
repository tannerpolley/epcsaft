#!/usr/bin/env python3
"""Clang 18 syntax check of the native units a change reaches, before CI builds them with Clang (#592).

  tools/check-clang-syntax.py <meson build dir> [--base REF] <changed path>...

Changed .cpp files and the units that include a changed header are compiled with -fsyntax-only and the
flags in compile_commands.json. Headers are resolved from Ninja's dependency log; a unit not built yet
has its quoted includes followed instead. EPCSAFT_SKIP_CLANG_SYNTAX=1 skips the check.

Compile errors always fail. A newer-standard extension, which GCC and Clang accept in this C++17 tree
but CI's clang-tidy can reject (PR #578), fails when its warning or note is on a line changed since REF
(without --base: anywhere), so the uses already in the tree do not block unrelated changes."""
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NATIVE = ("engine/native/", "engine/tests/native/")
FLAGS = ["-fno-color-diagnostics", "-fno-diagnostics-color", "-Wno-unknown-warning-option",
         "-Wno-unused-command-line-argument", "-fsyntax-only"]


def arguments(entry):
    """The unit's compile command without the ccache and compiler prefix and the output options."""
    args = shlex.split(entry["command"])
    args = args[2 if Path(args[0]).name == "ccache" else 1:]
    kept, skip = [], False
    for arg in args:
        if skip:
            skip = False
        elif arg in ("-o", "-MF", "-MQ", "-MT"):
            skip = True
        elif arg not in ("-c", "-MD", "-MMD"):
            kept.append(arg)
    return kept


def logged_dependencies(build):
    """Object path -> the files it was compiled from, for the objects Ninja has built."""
    text = subprocess.run([ROOT / "tools/locked-ninja", "-C", build, "-t", "deps"],
                          check=True, capture_output=True, text=True).stdout
    found, current = {}, None
    for line in text.splitlines():
        if line.startswith("    ") and current is not None:
            current.add((build / line.strip()).resolve())
        elif ": #deps " in line:
            current = found.setdefault(line.split(": #deps ")[0], set()) if "(VALID)" in line else None
    return found


@cache
def included(path, search):
    """Files named by the quoted includes of one file."""
    try:
        text = path.read_text(errors="replace")
    except OSError:
        return ()
    found = []
    for name in re.findall(r'^\s*#\s*include\s*"([^"]+)"', text, re.MULTILINE):
        for directory in (path.parent, *search):
            if (directory / name).is_file():
                found.append((directory / name).resolve())
                break
    return tuple(found)


def scanned_dependencies(source, args, directory):
    search = tuple((directory / a[2:]).resolve() for a in args if a.startswith("-I") and len(a) > 2)
    seen, todo = {source}, [source]
    while todo:
        for path in included(todo.pop(), search):
            if path not in seen and path.is_relative_to(ROOT):
                seen.add(path)
                todo.append(path)
    return seen


def git(*args):
    return subprocess.run(["git", "-C", ROOT, *args], check=True, capture_output=True, text=True).stdout


def changed_lines(base):
    """File -> line numbers added or changed since merge-base(base, HEAD); None for an untracked file (every line)."""
    try:
        base = git("merge-base", base, "HEAD").strip() or base
    except subprocess.CalledProcessError:
        pass
    lines, current = {}, None
    for line in git("diff", "-U0", "--find-renames", "--no-ext-diff", "--src-prefix=a/", "--dst-prefix=b/",
                    base, "--", "engine").splitlines():
        if line.startswith("+++ "):
            current = lines.setdefault(ROOT / line[6:], set()) if line.startswith("+++ b/") else None
        elif current is not None and (hunk := re.match(r"@@ \S+ \+(\d+)(?:,(\d+))? @@", line)):
            start = int(hunk[1])
            current.update(range(start, start + int(hunk[2] or 1)))
    for name in git("ls-files", "--others", "--exclude-standard", "--", "engine").splitlines():
        lines[ROOT / name] = None
    return lines


def new_extension(text, directory, lines):
    """True if an extension warning, or a note under it, points at a changed line (lines None: any)."""
    extension = False
    for match in re.finditer(r"^(.+?):(\d+):\d+: (warning|error|note): (.*)$", text, re.MULTILINE):
        path, number, kind, message = match.groups()
        if kind != "note":
            extension = kind == "warning" and re.search(r"\[-Wc\+\+2[0-9a-z]-", message) is not None
        if extension:
            if lines is None:
                return True
            touched = lines.get((directory / path).resolve(), set())
            if touched is None or int(number) in touched:
                return True
    return False


def units(build, changed):
    """(source, arguments, directory) for every distinct compile command the changed files reach."""
    headers = {p for p in changed if p.suffix != ".cpp"}
    logged = logged_dependencies(build) if headers else {}
    selected = {}
    for entry in json.loads((build / "compile_commands.json").read_text()):
        directory = Path(entry["directory"])
        source = (directory / entry["file"]).resolve()
        if not source.is_file() or not source.is_relative_to(ROOT):
            continue
        if not source.relative_to(ROOT).as_posix().startswith(NATIVE):
            continue
        args = arguments(entry)
        hit = source in changed
        if not hit and headers:
            files = logged.get(entry.get("output"))
            hit = bool(headers & (files if files is not None else scanned_dependencies(source, args, directory)))
        if hit:
            selected[tuple(args), directory] = source
    return [(source, list(args), directory) for (args, directory), source in selected.items()]


def main(argv):
    if not argv:
        sys.exit(__doc__)
    if os.environ.get("EPCSAFT_SKIP_CLANG_SYNTAX") == "1":
        print("clang-18 syntax: skipped (EPCSAFT_SKIP_CLANG_SYNTAX=1)")
        return 0
    clang = shutil.which("clang++-18")
    if clang is None:
        print("clang-18 syntax: skipped (clang++-18 not installed)")
        return 0
    build, rest, lines = Path(argv[0]).resolve(), argv[1:], None
    if rest[:1] == ["--base"]:
        if len(rest) < 2:
            sys.exit("check-clang-syntax.py: --base requires a revision argument")
        lines, rest = changed_lines(rest[1]), rest[2:]
    changed = {(ROOT / p).resolve() for p in rest
               if p.startswith(NATIVE) and p.endswith((".cpp", ".hpp", ".h"))}
    todo = units(build, changed) if changed else []
    extra = list(FLAGS)
    if todo and shutil.which("gcc"):
        # Clang finds GCC's quadmath.h only through GCC's own include directory.
        gcc_include = subprocess.check_output(["gcc", "-print-file-name=include"], text=True).strip()
        extra.append("-idirafter" + gcc_include)

    def check(unit):
        source, args, directory = unit
        run = subprocess.run([clang, *args, *extra], cwd=directory, capture_output=True, text=True, check=False)
        text = run.stdout + run.stderr
        return run.returncode != 0 or new_extension(text, directory, lines), source, text

    jobs = int(subprocess.check_output([ROOT / "tools/build-jobs"], text=True))
    with ThreadPoolExecutor(jobs) as pool:
        failed = [(source, text) for bad, source, text in pool.map(check, todo) if bad]
    for source, text in failed:
        print(f"== {source.relative_to(ROOT)}\n{text}", file=sys.stderr)
    if failed:
        print(f"clang-18 syntax: {len(failed)} of {len(todo)} unit(s) failed", file=sys.stderr)
        return 1
    print(f"clang-18 syntax: {len(todo)} unit(s) ok")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
