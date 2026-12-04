from pathlib import Path
import json, os, subprocess, sys
b,out=map(lambda x:Path(x).resolve(),sys.argv[1:3]);out.mkdir(parents=True)
q=Path(__file__).resolve().parent
sys.path.insert(0,str(q))
from platform_names import EXE,NATIVE,library_environment
# Resolve shared dependencies from the selected installation. The private Engine is in each driver.
from epcsaft import _core
native=Path(_core.__file__).resolve().parent
os.environ.update(EPCSAFT_QUALIFICATION_IDENTITY='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
os.environ.update(library_environment(native))
import hashlib
implementation=dict(native=str(native/NATIVE),sha256=hashlib.sha256((native/NATIVE).read_bytes()).hexdigest(),drivers={})
import shutil
timing = os.environ.get('EPCSAFT_QUALIFICATION_TIMING', '1') == '1'
drivers = ['r2-qualify', 'r2-frozen']
if timing:
 drivers.extend(['timing-qualify', 'timing-frozen'])
drivers.append('timing-pure-reference')
for driver in drivers:
 exe=out/('qualification-939-'+driver+EXE);shutil.copy2(b/exe.name,exe)
 implementation['drivers'][exe.name]=hashlib.sha256(exe.read_bytes()).hexdigest()
 (out/'implementation.json').write_text(json.dumps(implementation,indent=2))
 name='software-'+driver[3:] if driver.startswith('r2-') else driver
 args=[exe] if driver.endswith('pure-reference') else [exe,q/'near-inputs.txt',out/(driver+'-events.csv')]
 stderr=out/(name+'-identity.log')
 with (out/(name+'.log')).open('w') as log, stderr.open('w') as identity:
  result=subprocess.run(list(map(str,args)),stdout=log,stderr=identity,cwd=out)
 if name.startswith('software-'):shutil.copy2(out/(name+'.log'),out/(name+'.csv'))
 if result.returncode:
  print(stderr.read_text(errors='replace'),file=sys.stderr,flush=True)
  result.check_returncode()
if timing:
 subprocess.run([sys.executable,q/'summarize-timing.py',out],check=True,stdout=subprocess.DEVNULL)
shutil.copy2(q/'compare-endpoints.py',out/'compare-endpoints.py')
subprocess.run([sys.executable,out/'compare-endpoints.py'],cwd=out,check=True)
