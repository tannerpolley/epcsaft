from pathlib import Path
import shutil,subprocess,json,sys
from platform_names import EXE,VENV_PYTHON
r=Path('qualification-runtime');r.mkdir(exist_ok=True)
if sys.argv[1] == '--compile':
 b, jobs = Path(sys.argv[2]), sys.argv[3]
 targets=json.loads(subprocess.check_output(['meson','introspect','--targets',str(b)]))
 selected=[x for x in targets if x['name'].startswith('qualification-') or x['name'] in ['equilibrium_checks','surface_example','fit_windows_checks','properties_checks']]
 with (r/'compile.log').open('w') as log:
  result=subprocess.run(['ninja','-C',str(b),'-j',jobs,'-k','0',*[Path(x['filename'][0]).name for x in selected]],stdout=log,stderr=subprocess.STDOUT)
 (r/'build-status.json').write_text(json.dumps(dict(returncode=result.returncode,targets=[x['name'] for x in selected]),indent=2))
 print((r/'compile.log').read_text(),flush=True)
 for x in selected:
  p=Path(x['filename'][0])
  if p.exists():shutil.copy2(p,r/p.name)
 sys.exit(result.returncode)

jobs = sys.argv[1]
for name in ['inputs.txt','near-inputs.txt','compare-endpoints.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)
shutil.copytree('engine/tests',r/'tests',ignore=shutil.ignore_patterns('__pycache__'))
shutil.copytree('engine/native/bindings',r/'native/bindings')
shutil.copy2('packaging/conda-forge/run_test.py',r/'conda-test.py')

for name in ['python-callers.py','platform_names.py']:
 shutil.copy2(Path('packaging/conda-forge/qualification')/name,r/name)

p=r/'tests/regression/test_worker_processes.py'
s=p.read_text().replace('    assert a == b', '    print("serial", json.dumps(a), "parallel", json.dumps(b), flush=True)\n    assert a == b')
p.write_text(s)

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
import runpy
for name in runpy.run_path('tools/check-equilibrium-corpora')['RETAINED_INPUTS']:
 target=source/name
 target.parent.mkdir(parents=True,exist_ok=True)
 shutil.copy2(name,target)
shutil.copy2('uv.lock',source/'uv.lock')
identity=dict(revision=os.environ['EPCSAFT_SOURCE_REVISION'],sha256=os.environ['EPCSAFT_SOURCE_SHA256'])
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
q = Path('packaging/conda-forge/qualification')
subprocess.run([str(dev), str(q/'issue-365-probes.py'), 'development', str(Path.cwd())], check=True)
b = Path('engine/build-development')
subprocess.run(['ninja', '-C', str(b), '-j', jobs, 'qualification-939-r2-qualify'+EXE], check=True)
shutil.copy2(b/('qualification-939-r2-qualify'+EXE), r)
shutil.copy2(q/'issue-365-probes.py', r)
# Copy only the three Netlib libraries to override dyld for the paired run.
netlib = r/'probe-netlib'
netlib.mkdir()
record_dir = Path(os.environ['PREFIX'])/'conda-meta'
for lib in ('libblas', 'liblapack', 'libcblas'):
    record, = record_dir.glob(lib+'-*-*netlib.json')
    shutil.copy2(record, netlib)
    for name in json.loads(record.read_text())['files']:
        file = Path(os.environ['PREFIX'])/name
        if file.suffix == '.dylib':
            shutil.copy2(file, netlib)
