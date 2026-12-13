import json
import shutil
import subprocess
import sys
from pathlib import Path

from platform_names import EXE, VENV_PYTHON

r=Path('qualification-runtime');r.mkdir(exist_ok=True)
if sys.argv[1] == '--compile':
 b, jobs = Path(sys.argv[2]), sys.argv[3]
 targets=json.loads(subprocess.check_output(['meson','introspect','--targets',str(b)]))
 selected=[x for x in targets if x['name'].startswith('qualification-') or x['name'] in ['equilibrium_private_checks','surface_example','properties_checks']]
 with (r/'compile.log').open('w') as log:
  result=subprocess.run(['ninja','-C',str(b),'-j',jobs,'-k','0',*[Path(x['filename'][0]).name for x in selected]],stdout=log,stderr=subprocess.STDOUT,check=False)
 (r/'build-status.json').write_text(json.dumps({'returncode': result.returncode,'targets': [x['name'] for x in selected]},indent=2))
 print((r/'compile.log').read_text(),flush=True)
 for x in selected:
  p=Path(x['filename'][0])
  if p.exists():shutil.copy2(p,r/p.name)
 sys.exit(result.returncode)

jobs = sys.argv[1]
for name in ['inputs.txt','near-inputs.txt','compare-endpoints.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)
shutil.copy2('packaging/conda-forge/run_test.py',r/'conda-test.py')

for name in ['python-callers.py','platform_names.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

shutil.copy2('packaging/conda-forge/qualification/asl-load.py',r/'asl-load.py')

for name in ['binary128-roots.csv','endpoints.txt','pure-reference.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

for name in ['dependency-test.py','linux-reference.json']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

shutil.copy2('packaging/conda-forge/qualification/summarize-timing.py',r/'summarize-timing.py')

for name in ['source-binary128.csv','source-reference-compare.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

for name in ['association-binary128.csv','association-compare.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

(r/'candidate.txt').write_text(__import__('os').environ['EPCSAFT_SOURCE_REVISION']+'\n'+__import__('os').environ['EPCSAFT_SOURCE_SHA256']+'\n')

# Keep test declarations and development numbers outside the installed package.
import os

source = r/'comparison-source'
source.mkdir()
for directory in ['tools','data','engine']:
 shutil.copytree(directory,source/directory,ignore=shutil.ignore_patterns('results','__pycache__','build','build-bindings','conda-native','qualification-939','*.png','*.pdf','*.svg','*.ipynb'))
p=source/'engine/tests/regression/test_worker_processes.py'
s=p.read_text().replace('    assert a == b', '    print("serial", json.dumps(a), "parallel", json.dumps(b), flush=True)\n    assert a == b')
p.write_text(s)

import runpy

for name in runpy.run_path('tools/check-equilibrium-corpora')['RETAINED_INPUTS']:
 target=source/name
 target.parent.mkdir(parents=True,exist_ok=True)
 shutil.copy2(name,target)
shutil.copy2('uv.lock',source/'uv.lock')
identity={'revision': os.environ['EPCSAFT_SOURCE_REVISION'],'sha256': os.environ['EPCSAFT_SOURCE_SHA256']}
Path('source-identity.json').write_text(json.dumps(identity))
(source/'source-identity.json').write_text(json.dumps(identity))
subprocess.run([sys.executable,'-m','venv','--system-site-packages','development'],check=True)
# Keep the venv executable path for the independently built development wheel.
dev=(Path('development')/VENV_PYTHON).absolute()
wheel_dir = Path('development-wheel').resolve()
subprocess.run([str(dev),'-m','pip','wheel','./engine','--wheel-dir',str(wheel_dir),'--no-deps','--no-build-isolation',
 '--config-settings=build-dir='+str(Path('engine/build-development').resolve()),
 '--config-settings=setup-args=--wrap-mode=nodownload',f'--config-settings=compile-args=-j{jobs}'],check=True)
wheel, = wheel_dir.glob('epcsaft-*.whl')
subprocess.run([str(dev),'-m','pip','install','--no-deps',str(wheel)],check=True)
os.environ['EPCSAFT_SOURCE_ROOT'] = str(Path.cwd())
collections=[]
commands = ['check-equilibrium-corpora']
if os.environ.get('EPCSAFT_QUALIFICATION_TIMING', '1') == '1':
    commands.append('time-key-solves')
for command in commands:
 args=['--fit'] if command=='time-key-solves' else []
 for suffix in ['', '-repeat'] if command == 'check-equilibrium-corpora' else ['']:
  collected=Path('build/qualification')/('development-'+command+suffix)
  code=subprocess.run([str(dev),'tools/'+command,'--collect-only','--out',str(collected),*args],check=False).returncode
  collections.append({'command': command,'suffix': suffix,'returncode': code})
  if collected.exists():shutil.copytree(collected,source/'build'/collected.name)
subprocess.run(['ninja','-C','engine/build-development','-j',jobs, *['qualification-939-'+driver+EXE for driver in ['r2-qualify','r2-frozen','timing-qualify','timing-frozen','timing-pure-reference']]],check=True)
try:
 code=subprocess.run([str(dev),'packaging/conda-forge/qualification/collect-additional.py',str(Path('engine/build-development').resolve()),str(Path('build/qualification/development-additional').resolve())],check=False).returncode
 collections.append({'command': 'development-additional','suffix': '','returncode': code})
 code=subprocess.run([str(dev),r/'source-reference-compare.py','build/qualification/development-additional'],check=False).returncode
 collections.append({'command':'development-source-reference','suffix':'','returncode':code})
 (r/'development-collections.json').write_text(json.dumps(collections,indent=2))
finally:
 evidence = os.environ.get('IPOPT_PROBE_EVIDENCE')
 records = Path('build/qualification')
 if evidence and records.is_dir():
  shutil.copytree(records,Path(evidence)/'engine'/'development',dirs_exist_ok=True,
                  ignore=shutil.ignore_patterns('qualification-939-*'))
shutil.copytree('build/qualification/development-additional',source/'build/development-additional')
shutil.copy2('packaging/conda-forge/qualification/collect-additional.py',r/'collect-additional.py')
