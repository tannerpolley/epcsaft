nanobind_paths = run_command(
  py, '-c',
  '''
import nanobind
from pathlib import Path
import sys, tomllib
pyproject = Path(sys.argv[1])
requirements = tomllib.loads(pyproject.read_text(encoding="utf-8"))["build-system"]["requires"]
pin = next((d for d in requirements if d.startswith("nanobind==")), None)
if pin is None:
    raise SystemExit("Build requirements must pin nanobind to an exact version")
if pin != f"nanobind=={nanobind.__version__}":
    raise SystemExit(f"Expected {pin}, found nanobind=={nanobind.__version__}")
for path in (nanobind.include_dir(), nanobind.source_dir(), Path(nanobind.__file__).parent / "ext/robin_map/include"):
    print(path)
''',
  meson.project_source_root() / 'pyproject.toml',
  check: true,
).stdout().strip().split('\n')
nanobind_dep = declare_dependency(
  include_directories: include_directories(nanobind_paths[0], is_system: true),
)

# Bundled data is installed exclusively from the validated build staging tree.
install_subdir(
  meson.project_source_root() / 'src/epcsaft',
  exclude_directories: [
    '__pycache__',
    'ad/__pycache__',
    'equilibrium/__pycache__',
    'idaes/__pycache__',
    'data',
  ],
  install_dir: py.get_install_dir(),
)
packet_data = meson.current_build_dir() / 'data'
configure_file(
  input: '../tools/stage_bundled_packets.py',
  output: 'bundled-packets.stamp',
  depfile: 'bundled-packets.d',
  command: [py, '-B', '@INPUT@', 'stage', packet_data, '--depfile', '@DEPFILE@', '--stamp', '@OUTPUT@'],
)
install_subdir(packet_data, install_dir: py.get_install_dir() / 'epcsaft')

# Inputs for the experimental lithium bicarbonate flash in this development wheel.
install_data(
  meson.project_source_root() / 'tests/cases/li-bicarbonate/model.py',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/parameters.json',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/reactions.json',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/README.md',
  install_dir: py.get_install_dir() / 'epcsaft' / 'examples' / 'li_bicarbonate',
)
