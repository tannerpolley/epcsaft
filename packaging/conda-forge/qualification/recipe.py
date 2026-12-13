"""Write qualification-recipe.yaml beside recipe.yaml: the shipped recipe plus the qualification.

The shipped recipe owns sources, build and mandatory tests; this adds only the qualification build
script, its development-record host packages and the installed qualification test.
Usage: recipe.py [ARCHIVE REVISION [SHA256]]. A candidate archive replaces the release source; its SHA-256 and revision
become the recorded source identity, and rattler-build refuses an archive that does not match that SHA-256.
"""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from render_recipe import PLACEHOLDER, render

recipe = Path(__file__).resolve().parents[1] / 'recipe.yaml'
text = recipe.read_text()

if len(sys.argv) in (3, 4):
    text = render(text, local_archive=Path(sys.argv[1]), revision=sys.argv[2],
                  expected_sha256=sys.argv[3] if len(sys.argv) == 4 else None)
elif len(sys.argv) == 1 and PLACEHOLDER in text:
    raise SystemExit("unrendered recipe: supply the candidate ARCHIVE and REVISION")
elif len(sys.argv) != 1:
    raise SystemExit('usage: recipe.py [ARCHIVE REVISION [SHA256]]')
timing = os.environ.get('EPCSAFT_QUALIFICATION_TIMING', '1')
if timing not in {'0', '1'}:
    raise SystemExit('EPCSAFT_QUALIFICATION_TIMING must be 0 or 1')
for old, new in [
    ('          EPCSAFT_SOURCE_SHA256: ${{ source_sha256 }}',
     ('          EPCSAFT_SOURCE_SHA256: ${{ source_sha256 }}\n'
      '          IPOPT_PROBE_EVIDENCE: ${{ env.get("IPOPT_PROBE_EVIDENCE", default="") }}\n'
      f'          EPCSAFT_QUALIFICATION_TIMING: "{timing}"')),
    ('        file: ${{ "build-native.bat" if win else "build-native.sh" }}',
     ('          EPCSAFT_QUALIFICATION: "1"\n'
      '        file: ${{ "build-native.bat" if win else "build-native.sh" }}')),
    ('file: ${{ "build.bat" if win else "build.sh" }}',
     'file: ${{ "qualification/build.bat" if win else "qualification/build.sh" }}'),
    ('        - pip\n',
     '        - pip\n' + ''.join(f'        - {name}\n' for name in ('pytest', 'numpy', 'scipy', 'pandas', 'pyomo', 'idaes-pse'))),
    ('      - script:\n          file: run_test.py\n',
     '''      - script:
          file: run_test.py
      - script:
          file: qualification/run_test.py
          env:
            IPOPT_PROBE_EVIDENCE: ${{ env.get("IPOPT_PROBE_EVIDENCE", default="qualification-evidence") }}
            EPCSAFT_QUALIFICATION_TIMING: "@TIMING@"
        requirements:
          run: [pytest, pyomo, numpy, scipy, pandas, idaes-pse]
        files:
          source:
            - qualification-runtime/
'''.replace('@TIMING@', timing)),
]:
    if text.count(old) != 1:
        raise SystemExit(f'recipe.yaml no longer has exactly one {old!r}')
    text = text.replace(old, new)
boost_old = '        - if: win or (osx and arm64)\n          then: libboost-headers ==1.89.0\n'
boost_new = '        - if: win or osx\n          then: libboost-headers ==1.89.0\n'
if text.count(boost_old) != 2:
    raise SystemExit(f'recipe.yaml no longer has exactly two {boost_old!r}')
text = text.replace(boost_old, boost_new)
recipe.with_name('qualification-recipe.yaml').write_text(text)
print(recipe.with_name('qualification-recipe.yaml'))
