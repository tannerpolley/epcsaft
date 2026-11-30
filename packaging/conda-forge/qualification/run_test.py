from pathlib import Path
import os, subprocess, sys
r = Path('qualification-runtime').resolve()
source = r/'comparison-source'
os.environ['EPCSAFT_SOURCE_ROOT'] = str(source)
subprocess.run([sys.executable, str(r/'issue-365-probes.py'), 'installed', str(source)], check=True)
