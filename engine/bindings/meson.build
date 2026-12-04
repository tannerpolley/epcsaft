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
nanobind_support = static_library(
  'nanobind_support', nanobind_paths[1] / 'nb_combined.cpp',
  dependencies: [nanobind_dep, py.dependency()],
  include_directories: include_directories(nanobind_paths[2], is_system: true),
  cpp_args: windows ? ['/EHsc'] : ['-fno-strict-aliasing', '-ffunction-sections', '-fdata-sections'],
  override_options: ['b_lto=false'],
  gnu_symbol_visibility: 'hidden',
  install: false,
)

core_extension = py.extension_module(
  '_core',
  files('../native/bindings/module.cpp', '../native/bindings/eos_bindings.cpp',
        '../native/bindings/diagnostics_bindings.cpp',
        '../native/bindings/equilibrium_bindings.cpp',
        '../native/bindings/regression_bindings.cpp'),
  cpp_args: native_warnings,
  # Keep binding -O1 for the measured framework comparison; native calculations stay at -O3.
  override_options: ['optimization=1', 'b_lto=false'],
  dependencies: [
    nanobind_dep,
    native_link_dep,
    ipopt_headers_dep,
    eigen_dep,
    ceres_dep,
    cppad_headers_dep,
  ],
  include_directories: native_inc,
  install: true,
  link_args: release_link_args,
  link_with: nanobind_support,
  build_rpath: native_rpath,
  install_rpath: native_rpath,
  subdir: 'epcsaft',
)
if linux
  # An extension module links with unresolved Python symbols, so a binding call to a symbol without EPC_API fails only
  # at import. Relinking its objects with every symbol resolved fails the build the way the Windows link does (#41).
  shared_module('core_export_check', objects: core_extension.extract_all_objects(recursive: false),
    link_with: nanobind_support, dependencies: [py.dependency(embed: true), native_link_dep, ipopt_headers_dep, ceres_dep],
    link_args: ['-Wl,-z,defs'], install: false)
endif

# Python ships alone: the native tree lives outside src/, so there is nothing
# to exclude but caches.
install_subdir(
  meson.project_source_root() / 'src/epcsaft',
  exclude_directories: [
    '__pycache__',
    'equilibrium/__pycache__',
  ],
  install_dir: py.get_install_dir(),
)

# Inputs for the experimental lithium bicarbonate flash in this development wheel.
install_data(
  meson.project_source_root() / 'tests/cases/li-bicarbonate/model.py',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/parameters.json',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/reactions.json',
  meson.project_source_root() / 'tests/cases/li-bicarbonate/README.md',
  install_dir: py.get_install_dir() / 'epcsaft' / 'examples' / 'li_bicarbonate',
)
