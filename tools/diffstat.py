#!/usr/bin/env python3
"""Report runtime source size by project-map layer. Budget enforcement is paused (#464)."""
import ast
import io
import subprocess
import sys
import tokenize
from collections import Counter
from importlib import import_module
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
RUFF = TOOLS.parent / ".venv/bin/ruff"


def python_lines(source: str) -> int:
    """Mask actual docstring byte spans, then count lines occupied by executable tokens."""
    tree = ast.parse(source)
    lines = source.encode("utf-8").split(b"\n")
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                for number in range(first.lineno, first.end_lineno + 1):
                    line = lines[number - 1]
                    start = first.col_offset if number == first.lineno else 0
                    end = first.end_col_offset if number == first.end_lineno else len(line)
                    lines[number - 1] = line[:start] + b" " * (end - start) + line[end:]
    layout = {tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT,
              tokenize.ENDMARKER, tokenize.ENCODING}
    occupied = set()
    for token in tokenize.generate_tokens(io.StringIO(b"\n".join(lines).decode("utf-8")).readline):
        if token.type == tokenize.ERRORTOKEN and not token.string.isspace():
            raise ValueError(f"unrecognised Python token at {token.start}")
        if token.type not in layout and not (token.type == tokenize.ERRORTOKEN and token.string.isspace()):
            occupied.update(range(token.start[0], token.end[0] + 1))
    return len(occupied)


def formatted_lines(path):
    if path.is_symlink():
        raise ValueError(f"runtime symlink bypasses source accounting: {path}")
    if path.suffix == ".py":
        command = [RUFF, "format", "--isolated", "--line-length=120", "--target-version=py313",
                   "--config=format.skip-magic-trailing-comma=true", "--config=lint.isort.split-on-trailing-comma=false",
                   f"--stdin-filename={path.name}", "-"]
    else:
        command = ["rustfmt", "--edition", "2024", "--config", "skip_children=true"]
    text = subprocess.check_output(command, input=path.read_bytes(), cwd=TOOLS.parent / "engine").decode()
    if path.suffix == ".py":
        return python_lines(text)
    return sum(bool(line.strip()) and not line.lstrip().startswith("//") for line in text.splitlines())


def main():
    if sys.argv[1:] != ["--budgets"]:
        raise SystemExit("usage: tools/diffstat.py --budgets")
    project = import_module("project-map").project_map()
    if not project["complete"]:
        raise ValueError("resolve incomplete project map before counting runtime files")
    counts = Counter()
    for node in project["nodes"]:
        for name in node["files"].get("runtime", []):
            path = TOOLS.parent / name
            if path.suffix in (".py", ".rs"):
                layer = "python" if path.suffix == ".py" else node["id"].removeprefix("engine.")
                counts[layer] += formatted_lines(path)
    print("Informational only (#464). Formatted Rust lines excluding blanks and // lines, Python executable lines.")
    for layer, count in sorted(counts.items()):
        print(f"{count:6}  {layer}")
    print(f"{counts.total():6}  total")


if __name__ == "__main__":
    main()
