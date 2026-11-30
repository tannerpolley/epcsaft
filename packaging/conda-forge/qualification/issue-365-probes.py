"""Temporary macOS qualification probes for #365."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

from platform_names import NATIVE, library_environment

image, source = sys.argv[1], Path(sys.argv[2])
q = Path(__file__).resolve().parent
out = Path(os.environ['IPOPT_PROBE_EVIDENCE'])/'issue-365'/image
out.mkdir(parents=True)
env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
for name in ('EPCSAFT_IPOPT_OPTIONS_FILE', 'EPCSAFT_IPOPT_LINEAR_SOLVER', 'EPCSAFT_HSL_LIBRARY'):
    env.pop(name, None)


def run(name, args, changes=None):
    with (out/f'{name}.log').open('w') as log:
        rc = subprocess.run([str(a) for a in args], cwd=source, env={**env, **(changes or {})},
                            stdout=log, stderr=subprocess.STDOUT).returncode
    (out/f'{name}.status').write_text(str(rc)+'\n')
    print(f'#365 {image} {name} exit {rc}', flush=True)


baseline = source/'engine/tests/cases/tpd-phase-discovery/scripts/baseline.py'
for mode in ('default', 'mumps'):
    run(f'asl-{mode}', [sys.executable, baseline, '--section', 'asl', '--output', out/f'asl-{mode}'],
        {'EPCSAFT_IPOPT_LINEAR_SOLVER': 'mumps'} if mode == 'mumps' else {})

family = source/'engine/tests/cases/mea-flash-family-seed/scripts/family.py'
for mode in ('default', 'retry'):
    run(f'mea-47-{mode}', [sys.executable, '-c',
        'import json, runpy, sys; f=runpy.run_path(sys.argv[1]); print(json.dumps(f["solve"](47)))', family],
        {'EPCSAFT_PROBE_STEP_ERROR_RETRY': '1'} if mode == 'retry' else {})

if image == 'installed':
    from epcsaft import _core
    package = Path(_core.__file__).resolve().parent
    driver = q/'qualification-939-r2-qualify'
    netlib = q/'probe-netlib'
    inputs = out/'853.txt'
    inputs.write_text(''.join(line for line in (q/'near-inputs.txt').read_text().splitlines(keepends=True)
                             if line.split()[0] == '853' and 56 <= int(line.split()[1]) <= 60))
    (out/'implementation.json').write_text(json.dumps({
        str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (driver, package/NATIVE, *netlib.glob('*.dylib'))
    }, indent=2))
    for mode in ('default', 'netlib'):
        libraries = library_environment(package)
        if mode == 'netlib':
            libraries['DYLD_LIBRARY_PATH'] += os.pathsep + str(netlib)
        run(f'853-{mode}', [driver, inputs, out/f'853-{mode}-events.csv', 'first-limit'],
            {**libraries, 'DYLD_PRINT_LIBRARIES': '1', 'EPCSAFT_QUALIFICATION_IDENTITY': '1'})
