"""Extend the rendered package recipe with the installed qualification suite."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from render_recipe import RECIPE, render, replace_once

archive, revision, digest = sys.argv[1:]
text = render(
    RECIPE.read_text(),
    local_archive=Path(archive),
    revision=revision,
    expected_sha256=digest,
)
evidence = 'EPCSAFT_QUALIFICATION_EVIDENCE: ${{ env.get("EPCSAFT_QUALIFICATION_EVIDENCE", default="qualification-evidence") }}'
text = replace_once(text, "    env:\n", f"    env:\n      {evidence}\n")
text = replace_once(
    text,
    "\nabout:\n",
    f"""
  - script:
      file: qualification/run_test.py
      env:
        {evidence}
    requirements:
      run: [pytest, pyomo, numpy, scipy, pandas, idaes-pse, pip]
    files:
      source:
        - qualification-runtime/

about:
""",
)
RECIPE.with_name("qualification-recipe.yaml").write_text(text, encoding="utf-8")
