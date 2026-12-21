#!/usr/bin/env python3
"""Check local links and retired repository references in active agent docs."""

import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
ACTIVE = (
    "AGENTS.md", "CLAUDE.md", "CODING_STANDARDS.md", "GLOSSARY.md", "README.md",
    "data/AGENTS.md", "downstream/README.md", "engine/README.md",
    ".agents/**/*.md", ".claude/**/*.md", ".codex/**/*.md", ".github/**/*.md", "docs/agents/**/*.md",
    "docs/site/**/*.md", "engine/docs/**/*.md", "engine/PYPI_README.md", "engine/data/superancillary/README.md",
    "docs/scientific/code-budgets.md", "docs/scientific/decisions/0020-*.md", "docs/scientific/README.md", "docs/scientific/CONTEXT.md", "docs/scientific/test-system-design.md",
    "tools/time-key-solves.md", "tools/time-key-properties.md",
)
LINK = re.compile(r"\]\(<?([^\s)>]+)>?(?:\s+\"[^\"]*\")?\)|^\s*\[[^]]+\]:\s*<?([^\s>]+)>?")


def anchors(path):
    text = path.read_text(encoding="utf-8")
    for included in re.findall(r"^`{3}\{include\} (\S+)$", text, re.MULTILINE):
        result_path = path.parent / included
        if result_path.is_file():
            text = text.replace(f"```{{include}} {included}\n```", result_path.read_text(encoding="utf-8"))
    result = set(re.findall(r'''(?:id|name)=["']([^"']+)["']''', text))
    counts = {}
    for heading in re.findall(r"^#{1,6}\s+(.+?)#*\s*$", text, re.MULTILINE):
        slug = re.sub(r"[^\w -]", "", heading.lower().strip()).replace(" ", "-")
        count = counts.get(slug, 0)
        result.add(f"{slug}-{count}" if count else slug)
        counts[slug] = count + 1
    return result


def check():
    paths = {path for pattern in ACTIVE for path in ROOT.glob(pattern) if path.is_file()}
    failed = False
    for path in sorted(paths):
        fence = ""
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            problem = None
            if re.search(r"tannerpolley/ePC-SAFT(?![\w-])", line):
                problem = "use tannerpolley/epcsaft"
            elif re.search(r"(?<![\w-])analyses/(?!authority\.json\b)", line):
                problem = "use the current validation path"
            marker = re.match(r"^\s*(`{3,}|~{3,})", line)
            if marker:
                token = marker[1]
                if not fence:
                    fence = token
                elif token.startswith(fence):
                    fence = ""
            elif not fence and not problem:
                for first, second in LINK.findall(line):
                    link = urlsplit(first or second)
                    if link.scheme or link.netloc:
                        continue
                    target = path.parent / unquote(link.path) if link.path else path
                    anchor = unquote(link.fragment)
                    if not target.exists() or (anchor and target.suffix == ".md" and anchor not in anchors(target)):
                        problem = f"broken local link {first or second!r}"
                        break
            if problem:
                print(f"{path.relative_to(ROOT)}:{number}: {problem}")
                failed = True
    if not failed:
        print(f"agent docs checked ({len(paths)} files)")
    return failed


if __name__ == "__main__":
    raise SystemExit(check())
