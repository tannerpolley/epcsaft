project(
  'epcsaft',
  'c',
  'cpp',
  version: files('VERSION.txt'),
  meson_version: '>=1.8',
  subproject_dir: 'build/subprojects',
  default_options: [
    'b_ndebug=if-release',
    'buildtype=release',
    'cpp_std=c++17',
    'strip=true',
    'b_staticpic=true',
    'backend_max_links=1',
  ],
)
build_mode = get_option('epcsaft_build')
if build_mode == 'native'
  py = import('python').find_installation(pure: false)
else
  py = import('python').find_installation('python3', pure: false)
  meson.add_dist_script(py, '-B', files('tools/stage_bundled_packets.py'), 'dist')
endif
cpp = meson.get_compiler('cpp')
windows = host_machine.system() == 'windows'
linux = host_machine.system() == 'linux'
native_rpath = {'windows': '', 'darwin': '@loader_path'}.get(host_machine.system(), '$ORIGIN')
# Off Windows, the MSVC linkage model: functions hidden unless EPC_API, types and their typeinfo visible, so an unmarked
# function fails the Linux link as it fails the Windows one (#41).
native_export_args = windows ? ['-DEPCSAFT_NATIVE_BUILD'] : ['-fvisibility-ms-compat']
# Only uninstalled verification programs use libquadmath. GCC on Linux
# AArch64 has no separate quadmath library, including in manylinux_2_28.
quadmath_dep = linux and host_machine.cpu_family() != 'aarch64' ? [cpp.find_library('quadmath')] : []
# On Linux, localize every archive (including Ipopt and static MUMPS) and export only funcadd_ASL.
asl_link_args = {'windows': [], 'darwin': ['-Wl,-exported_symbol,_funcadd_ASL']}.get(host_machine.system(), [
  '-Wl,--exclude-libs,ALL',
  '-Wl,--version-script=' + meson.current_source_dir() + '/build/subprojects/packagefiles/asl/asl.exports',
  # Thread-exit destructors outlive the caller's dlclose (#343).
  '-Wl,-z,nodelete',
])
native_warnings = windows ? ['/W4', '/EHsc'] : cpp.get_supported_arguments('-Wall', '-Wextra', '-Wpedantic')
# Pinned alignment makes key-solve timing less sensitive to code placement on the measured host, at no measurable cost
# and +1.2% .text (#356; build/issue-356/alignment).
add_project_arguments(windows ? [] : cpp.get_supported_arguments('-falign-functions=64'), language: 'cpp')
release_link_args = linux and get_option('buildtype') == 'release' \
  ? cpp.get_supported_link_arguments('-s') \
  : []
# Conda-forge's GCC activation adds -O2 after Meson's release flags. Keep the measured native release level (#361).
native_release_args = linux and cpp.get_id() == 'gcc' and get_option('buildtype') == 'release' ? ['-O3'] : []

threads_dep = dependency('threads')
# The public amount-step callbacks and equilibrium corpora are qualified on this release.
ipopt_dep = dependency('ipopt', method: 'pkg-config', version: '==3.14.20', include_type: 'system')
# Test the production declarations with the LAPACK provider on Ipopt's link line.
# Each scalar has a high word so an ILP64 provider fails the query safely.
lapack_probe = '''
#include "equilibrium/dense_kkt_solver.hpp"
using namespace epcsaft::equilibrium::lapack;
int main() {
  constexpr char lower = 'L';
  alignas(8) const Int two[] = {2, 0}, query[] = {-1, -1}, length[] = {2, 0};
  alignas(8) Int ipiv[] = {0, 0, 91, 91}, info[] = {-1, 91};
  double a[] = {0, 1, 0, 0}, work[2] = {}, rhs[] = {2, 3, -1, 4};
  dsytrf_(&lower, two, a, two, ipiv, work, query, info, 1);
  if (info[0] != 0 || info[1] != 91 || !(work[0] >= 1)) return 1;
  dsytrf_(&lower, two, a, two, ipiv, work, length, info, 1);
  if (info[0] != 0 || info[1] != 91 || ipiv[0] != -2 || ipiv[1] != -2 || ipiv[2] != 91) return 2;
  dsytrs_(&lower, two, two, a, two, ipiv, rhs, two, info, 1);
  return info[0] != 0 || info[1] != 91 || rhs[0] != 3 || rhs[1] != 2 || rhs[2] != 4 || rhs[3] != -1;
}
'''
lapack_probe_inc = include_directories('native')
assert(cpp.links(lapack_probe, dependencies: ipopt_dep, include_directories: lapack_probe_inc,
  name: 'Ipopt-linked LAPACK dsytrf_ and dsytrs_'), 'Ipopt must link LAPACK with dsytrf_ and dsytrs_')
lapack_abi = cpp.run(lapack_probe, dependencies: ipopt_dep, include_directories: lapack_probe_inc,
  name: 'Ipopt-linked LAPACK LP64 Bunch–Kaufman factor and solve')
assert(lapack_abi.compiled() and lapack_abi.returncode() == 0, 'Dense KKT requires the tested LP64 Fortran LAPACK ABI')
# On Linux the native library and ASL adapter each carry hidden static Ipopt (#348).
# Targets linked to the native library need only the headers.
ipopt_headers_dep = ipopt_dep
ipopt_hide_args = []
ipopt_hide_depends = []
if linux
  fs = import('fs')
  ipopt_libdir = ipopt_dep.get_variable(pkgconfig: 'libdir')
  assert(fs.is_file(ipopt_libdir / 'libipopt.a') and not fs.exists(ipopt_libdir / 'libipopt.so'),
    'Ipopt in ' + ipopt_libdir + ' must be static-only; build it with tools/build-ipopt.sh (#348)')
  ipopt_headers_dep = ipopt_dep.partial_dependency(compile_args: true, includes: true)
  ipopt_hide_args = [
    '-Wl,--exclude-libs,libceres.a:libdmumps.a:libmumps_common.a:libpord.a:libmpiseq.a:libipopt.a:libdmumps_seq.a:libmumps_common_seq.a:libpord_seq.a:libmpiseq_seq.a',
    '-Wl,--version-script=' + meson.current_source_dir() + '/ipopt-hidden.map']
  ipopt_hide_depends = files('ipopt-hidden.map')
endif
eigen_dep = dependency('eigen3', method: 'pkg-config', version: ['>=3.4', '<3.5'], include_type: 'system')
ceres_dep = dependency(
  'Ceres',
  method: 'cmake',
  modules: ['Ceres::ceres'],
  version: ['>=2.2.0', '<2.3.0'],
)

if build_mode != 'native'
  subdir('bindings')
  nanobind_support = static_library(
    'nanobind_support', nanobind_paths[1] / 'nb_combined.cpp',
    dependencies: [nanobind_dep, py.dependency()],
    include_directories: include_directories(nanobind_paths[2], is_system: true),
    cpp_args: windows ? ['/EHsc'] : ['-fno-strict-aliasing', '-ffunction-sections', '-fdata-sections'],
    override_options: ['b_lto=false'],
    gnu_symbol_visibility: 'hidden',
    install: false,
  )
endif

# One include root. A layer names its neighbours by path ("properties/density.hpp"),
# which is what makes the include direction checkable.
native_inc = include_directories('native')
if build_mode == 'python'
  fs = import('fs')
  staged = meson.current_source_dir() / 'conda-native'
  suffix = {'windows': '.dll', 'darwin': '.dylib'}.get(host_machine.system(), '.so')
  lib_prefix = windows ? '' : 'lib'
  staged_files = []
  foreach name : ['epcsaft_native', 'epcsaft_asl', 'epcsaft_ipopt_lock']
    staged_files += [staged / (lib_prefix + name + suffix)]
    if windows
      staged_files += [staged / (name + '.lib')]
    endif
  endforeach
  foreach path : staged_files + [staged / 'cppad/configure.hpp']
    assert(fs.is_file(path), 'Missing staged native file: ' + path)
  endforeach
  install_data(staged_files, install_dir: py.get_install_dir() / 'epcsaft')
  native_link_dep = declare_dependency(link_args: [
    staged / (windows ? 'epcsaft_native.lib' : (lib_prefix + 'epcsaft_native' + suffix)),
  ])
  cppad_headers_dep = declare_dependency(include_directories: include_directories(
    'conda-native', 'build/subprojects/CppAD-20250000.3/include', is_system: true,
  ))
else
  cppad_project = subproject('cppad')
  cppad_headers_dep = cppad_project.get_variable('cppad_headers_dep')
  cppad_temp_file = cppad_project.get_variable('cppad_temp_file')
  assert(
    cppad_project.get_variable('cppad_configuration').get('cppad_tape_id_type') == 'size_t',
    'Stale CppAD overlay: run meson subprojects packagefiles --apply --sourcedir engine cppad',
  )

  # tools/build-engine.sh supplies a shared HiGHS build with these options (#319).
  highs_dep = dependency('epcsaft-highs', method: 'pkg-config', required: false)
  highs_conf_file = []
  if not highs_dep.found()
    highs_project = subproject(
      'highs',
      default_options: [
        'default_library=static',
        'do_install=false',
        'fast_build=true',
        'highsint64=false',
        'use_zlib=disabled',
        'with_pybind11=false',
        'with_tests=false',
      ],
    )
    highs_dep = highs_project.get_variable('highs_dep')
    highs_conf_file = highs_project.get_variable('highs_conf_file')
  endif
  # Static HiGHS uses dlopen and friends, separate from libc on the Conda Linux sysroot.
  if linux
    highs_dep = declare_dependency(dependencies: [highs_dep, cpp.find_library('dl')])
  endif

  # The order is the layer order. Nothing here may include nanobind — that is
  # bindings/, and it is the only place. contributions/ is header-only: the terms
  # are templated so one source both evaluates a double and records a tape.
  superancillary_table = custom_target('pcsaft_superancillary',
    input: 'data/superancillary/pcsaft.json',
    output: 'pcsaft_superancillary_table.hpp',
    command: [py, files('tools/pcsaft_superancillary_table.py'), '@INPUT@', '@OUTPUT@'],
  )
  properties_sources = files(
    'native/properties/helmholtz_model.cpp',
    'native/properties/density.cpp',
    'native/properties/infinite_dilution_reference.cpp',
    'native/properties/thermochemistry.cpp',
  )
  surface_sources = files('native/surface/parameter_builder.cpp')
  equilibrium_sources = files(
    'native/equilibrium/stoichiometry.cpp',
    'native/equilibrium/request_compile.cpp',
    'native/equilibrium/row_evaluation.cpp',
    'native/equilibrium/dense_kkt_solver.cpp',
    'native/equilibrium/gibbs_minimizer.cpp',
    'native/equilibrium/reaction_activities.cpp',
    'native/equilibrium/one_component_two_density.cpp',
    'native/equilibrium/phase_stability.cpp',
    'native/equilibrium/phase_boundary.cpp',
    'native/equilibrium/characteristic.cpp',
    'native/equilibrium/continuation.cpp',
    'native/equilibrium/superancillary.cpp',
    'native/equilibrium/implicit_sensitivity.cpp',
    'native/equilibrium/boundary_event.cpp',
    'native/equilibrium/singular_value_decompositions.cpp',
  )
  regression_sources = files(
    'native/regression/coordinates.cpp',
    'native/regression/observations.cpp',
    'native/regression/fit.cpp',
    'native/regression/global_search.cpp',
    'native/regression/profile.cpp',
    'native/regression/design.cpp',
    'native/regression/bootstrap.cpp',
    'native/regression/minimax.cpp',
  )

  native_sources = ['native/core/trace.cpp', properties_sources, superancillary_table, surface_sources,
    equilibrium_sources, regression_sources, cppad_temp_file, highs_conf_file]
  native_deps = [threads_dep, ipopt_dep, eigen_dep, ceres_dep, highs_dep, cppad_headers_dep]

  sparse_ipopt_lock = shared_library(
    'epcsaft_ipopt_lock',
    'native/equilibrium/sparse_ipopt_lock.cpp',
    cpp_args: native_warnings + ['-DEPCSAFT_IPOPT_LOCK_BUILD'],
    gnu_symbol_visibility: 'hidden',
    dependencies: threads_dep,
    include_directories: native_inc,
    install: build_mode == 'all',
    install_dir: build_mode == 'all' ? py.get_install_dir() / 'epcsaft' : false,
  )
  sparse_ipopt_lock_dep = declare_dependency(link_with: sparse_ipopt_lock)

  epcsaft_native = shared_library(
    'epcsaft_native',
    native_sources,
    cpp_args: native_warnings + native_export_args + native_release_args,
    dependencies: native_deps + [sparse_ipopt_lock_dep],
    include_directories: native_inc,
    link_args: ipopt_hide_args,
    link_depends: ipopt_hide_depends,
    install: build_mode == 'all',
    install_dir: build_mode == 'all' ? py.get_install_dir() / 'epcsaft' : false,
    build_rpath: native_rpath,
    install_rpath: native_rpath,
  )

  private_sources = []
  if windows
    private_sources = native_sources
    private_options = {
      'cpp_args': native_warnings + ['-DEPCSAFT_NATIVE_STATIC'],
      'dependencies': native_deps,
      'include_directories': native_inc,
    }
  else
    private_options = {'objects': epcsaft_native.extract_all_objects(recursive: true)}
  endif
  epcsaft_private = static_library(
    'epcsaft_native', private_sources,
    link_with: sparse_ipopt_lock,
    kwargs: private_options,
    install: false,
  )

  asl_export_options = windows ? {'vs_module_defs': files('asl.def')[0]} : {}
  asl_library = shared_library(
    'epcsaft_asl',
    'native/bindings/asl_adapter.cpp',
    cpp_args: native_warnings + (windows ? ['-DEPCSAFT_NATIVE_STATIC'] : []),
    dependencies: native_deps,
    include_directories: native_inc,
    link_args: release_link_args + asl_link_args,
    kwargs: asl_export_options,
    link_with: epcsaft_private,
    build_rpath: native_rpath,
    install_rpath: native_rpath,
    install: build_mode == 'all',
    install_dir: build_mode == 'all' ? py.get_install_dir() / 'epcsaft' : false,
  )
  native_link_dep = declare_dependency(link_with: epcsaft_native)
endif

if build_mode != 'native'
  # Keep the extension beside the ASL library in editable builds.
  core_extension = py.extension_module(
    '_core',
    files('native/bindings/module.cpp', 'native/bindings/eos_bindings.cpp',
          'native/bindings/diagnostics_bindings.cpp',
          'native/bindings/equilibrium_bindings.cpp',
          'native/bindings/regression_bindings.cpp'),
    cpp_args: native_warnings,
    # Keep binding -O1 for the measured framework comparison; native calculations stay at -O3.
    override_options: ['optimization=1', 'b_lto=false'],
    dependencies: [
      nanobind_dep,
      native_link_dep,
      eigen_dep,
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
      link_with: nanobind_support, dependencies: [py.dependency(embed: true), native_link_dep],
      link_args: ['-Wl,-z,defs'], install: false)
  endif
endif

if build_mode == 'python'
  subdir_done()
endif

contributions_checks = executable(
  'contributions_checks',
  'tests/native/contributions_checks.cpp',
  cppad_temp_file,
  objects: epcsaft_native.extract_objects('native/core/trace.cpp'),
  cpp_args: native_warnings + native_export_args,
  gnu_symbol_visibility: 'inlineshidden',
  dependencies: [eigen_dep, cppad_headers_dep],
  include_directories: native_inc,
  install: false,
  build_by_default: false,
)
test('contributions', contributions_checks)

# Public native checks exercise the same library as the extension.
check_kwargs = {
  'override_options': ['optimization=1', 'b_lto=false'],
  'cpp_args': native_warnings,
  'gnu_symbol_visibility': 'inlineshidden',
  'include_directories': native_inc,
  'link_with': epcsaft_native,
  # CppAD's own temp_file stays hidden in the library; debug builds call it out of line.
  'objects': epcsaft_native.extract_objects(cppad_temp_file),
  'build_rpath': native_rpath,
  'install': false,
  'build_by_default': false,
}

rust_oracle = executable(
  'rust_oracle',
  'tests/native/rust_oracle.cpp',
  dependencies: [ipopt_headers_dep, eigen_dep, cppad_headers_dep],
  kwargs: check_kwargs,
)

# Static-linked checks still need the solver libraries to resolve their Engine objects.
private_check_deps = [
  threads_dep,
  ipopt_dep.partial_dependency(link_args: true, links: true),
  eigen_dep,
  ceres_dep.partial_dependency(link_args: true, links: true),
  highs_dep, cppad_headers_dep,
] + quadmath_dep

private_check_kwargs = {
  'override_options': ['optimization=1', 'b_lto=false'],
  'cpp_args': native_warnings + (windows ? ['-DEPCSAFT_NATIVE_STATIC'] : []),
  'include_directories': native_inc,
  'link_with': epcsaft_private,
  'install': false,
  'build_by_default': false,
}

properties_checks = executable(
  'properties_checks',
  files('tests/native/properties_checks.cpp',
        'tests/native/properties_p1_m3_checks.cpp',
        'tests/native/properties_m4_c2_checks.cpp',
        'tests/native/properties_p2_checks.cpp',
        'tests/native/properties_p3_f9_checks.cpp',
        'tests/native/properties_msa_checks.cpp',
        'tests/native/properties_ion_pair_checks.cpp',
        'tests/native/properties_p4_checks.cpp',
        'tests/native/properties_log_fugacity_checks.cpp',
        'tests/native/properties_virial_checks.cpp',
        'tests/native/properties_multipole_checks.cpp',
        'tests/native/properties_temperature_law_checks.cpp',
        'tests/native/properties_pathway_weight_checks.cpp',
        'tests/native/properties_ion_mixing_checks.cpp',
        'tests/native/properties_cation_mixing_checks.cpp'),
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
# One test per case, named properties/<case> from the case table, as for equilibrium below.
properties_cases = import('fs').read('tests/native/properties_checks.cpp').split('{{"native.properties.')
foreach index : range(1, properties_cases.length())
  name = properties_cases[index].split('"')[0]
  test('properties/' + name, properties_checks, args: ['native.properties.' + name])
endforeach

properties_thread_checks = executable(
  'properties_thread_checks',
  'tests/native/properties_thread_checks.cpp',
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
test('properties/Automatic_fast/thread-workspaces', properties_thread_checks)

diagnostics_checks = executable(
  'diagnostics_checks',
  'tests/native/diagnostics_checks.cpp',
  dependencies: [ipopt_headers_dep, eigen_dep, cppad_headers_dep],
  kwargs: check_kwargs,
)
test('diagnostics', diagnostics_checks)

equilibrium_checks = executable(
  'equilibrium_checks',
  files('tests/native/equilibrium_checks.cpp',
        'tests/native/equilibrium_s1_s2_checks.cpp',
        'tests/native/equilibrium_s6_e2_checks.cpp',
        'tests/native/equilibrium_e5_checks.cpp',
        'tests/native/equilibrium_tpd_checks.cpp',
        'tests/native/equilibrium_caloric_specification_checks.cpp',
        'tests/native/equilibrium_critical_envelope_checks.cpp',
        'tests/native/equilibrium_superancillary_checks.cpp',
        'tests/native/equilibrium_characteristic_checks.cpp',
        'tests/native/equilibrium_reactive_caloric_checks.cpp'),
  dependencies: private_check_deps + [ipopt_headers_dep],
  kwargs: private_check_kwargs,
)
# Two composite cases share compiled fixtures between the private-linked suites.
equilibrium_fixture_sources = files('tests/native/equilibrium_s6_e2_checks.cpp',
                                    'tests/native/equilibrium_reactive_caloric_checks.cpp')
equilibrium_dense_solver_checks = executable(
  'equilibrium_dense_solver_checks',
  'tests/native/equilibrium_dense_solver_checks.cpp',
  dependencies: private_check_deps + [ipopt_headers_dep],
  kwargs: private_check_kwargs,
)
foreach case : ['algebra', 'dispatch', 'source-recovery']
  test('equilibrium/Automatic_fast/dense-' + case, equilibrium_dense_solver_checks,
    args: [case, meson.current_build_dir()], timeout: 600)
endforeach
equilibrium_concurrency_checks = executable(
  'equilibrium_concurrency_checks',
  'tests/native/equilibrium_concurrency_checks.cpp',
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
foreach backend : ['', 'mumps', 'dense']
  concurrency_env = environment({'EPCSAFT_IPOPT_LINEAR_SOLVER': backend})
  concurrency_env.unset('EPCSAFT_IPOPT_OPTIONS_FILE')
  test('equilibrium/Automatic_fast/concurrency-' + (backend == '' ? 'default' : backend),
    equilibrium_concurrency_checks, env: concurrency_env, timeout: 120)
endforeach
equilibrium_private_checks = executable(
  'equilibrium_private_checks',
  files('tests/native/equilibrium_private_checks.cpp', 'tests/native/equilibrium_phase_point_checks.cpp',
        'tests/native/equilibrium_phase_point_caloric_checks.cpp'),
  objects: equilibrium_checks.extract_objects(equilibrium_fixture_sources),
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
# One test per case, named equilibrium/<execution_policy>/<case> from the case table,
# so the slow group runs in parallel and check-affected.sh can honor the policy.
foreach suite : [[equilibrium_checks, 'equilibrium_checks'], [equilibrium_private_checks, 'equilibrium_private_checks']]
  equilibrium_cases = import('fs').read('tests/native/' + suite[1] + '.cpp').split('{{"native.equilibrium.')
  foreach index : range(1, equilibrium_cases.length())
    fields = equilibrium_cases[index].split('"')
    assert(fields[4] in ['Automatic_fast', 'Explicit', 'Release', 'Application'], 'bad execution_policy for ' + fields[0])
    if not linux and (fields[0].startswith('reactive-caloric-E-') or fields[0].startswith('reactive-caloric-I-') or fields[0] == 'reactive-caloric-U' or fields[0].startswith('reactive-caloric-F6-'))
      continue
    endif
    test('equilibrium/' + fields[4] + '/' + fields[0], suite[0],
      args: ['native.equilibrium.' + fields[0]], timeout: 600)
  endforeach
endforeach

equilibrium_source_iterate_checks = executable(
  'equilibrium_source_iterate_checks',
  'tests/native/equilibrium_source_iterate_checks.cpp',
  dependencies: [eigen_dep, cppad_headers_dep] + (linux ? [cpp.find_library('dl')] : []),
  export_dynamic: linux,
  kwargs: check_kwargs,
)
test('equilibrium/Automatic_fast/polish-row-defect', equilibrium_source_iterate_checks, args: ['polish-row-defect'])
if linux
  # Ipopt is hidden in the shared library (#348); --wrap redirects the private archive's calls to it.
  equilibrium_ipopt_fault_checks = executable(
    'equilibrium_ipopt_fault_checks',
    'tests/native/equilibrium_ipopt_fault_checks.cpp',
    override_options: ['optimization=1', 'b_lto=false'],
    cpp_args: native_warnings,
    dependencies: private_check_deps + [ipopt_headers_dep],
    include_directories: native_inc,
    link_args: ['-Wl,--wrap=IpoptApplicationFactory',
      '-Wl,--wrap=_ZNK7epcsaft11equilibrium14CompiledSystem11evaluate_atERKNS0_16PhasePointValuesIdEESt8optionalImE',
      '-Wl,--wrap=_ZNK5Ipopt4TNLP16get_curr_iterateEPKNS_9IpoptDataEPNS_25IpoptCalculatedQuantitiesEbiPdS6_S6_iS6_S6_'],
    link_with: epcsaft_private,
    install: false,
    build_by_default: false,
  )
  foreach case : ['saturation-row-defect', 'mdea-bubble-source-iterate', 'mdea-bubble-speciated-iterate', 'mdea-bubble-seeded-iterate',
                  'discovery-option-defect']
    test('equilibrium/Automatic_fast/' + case, equilibrium_ipopt_fault_checks, args: [case])
  endforeach
endif

# A Python-free caller of the native interface; it includes no test support header.
surface_example = executable(
  'surface_example',
  'tests/native/surface_example.cpp',
  dependencies: [eigen_dep, cppad_headers_dep],
  kwargs: check_kwargs,
)
test('surface_example', surface_example)

boundary_checks = executable(
  'boundary_checks',
  'tests/native/boundary_checks.cpp',
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
test('boundary', boundary_checks, timeout: 600)

boundary_event_checks = executable(
  'boundary_event_checks',
  'tests/native/boundary_event_checks.cpp',
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
test('equilibrium/Automatic_fast/boundary-event', boundary_event_checks)

regression_checks = executable(
  'regression_checks',
  files('tests/native/regression_checks.cpp',
        'tests/native/regression_f1_j1_checks.cpp',
        'tests/native/regression_j2_inventory_checks.cpp',
        'tests/native/regression_reaction_checks.cpp',
        'tests/native/regression_bootstrap_checks.cpp',
        'tests/native/regression_loss_prior_checks.cpp',
        'tests/native/regression_measurement_checks.cpp',
        'tests/native/regression_stability_checks.cpp',
        'tests/native/regression_capped_addition_checks.cpp'),
  dependencies: private_check_deps + [ipopt_headers_dep],
  kwargs: private_check_kwargs,
)
# R1 falsifiers and the #86 density actions in the fast gate; the fitter's cases by explicit selector.
test('regression', regression_checks, args: ['R1'])
test('regression/Automatic_fast/loss-prior', regression_checks, args: ['loss-prior'])
test('regression/Automatic_fast/stability-requirement', regression_checks, args: ['stability-requirement'])
test('regression/Automatic_fast/nested-support-tangent-plane-action', regression_checks, args: ['nested-support-tangent-plane-action'])
foreach name : ['electrolyte-prediction-origin', 'compiled-result-origin', 'addition-endpoint-admission', 'addition-endpoint-cache', 'supplied-trial-model',
                'equilibrium-refresh-model', 'equilibrium-result-model', 'equilibrium-estimate-admission', 'equilibrium-optimizer-point']
  test('regression/Automatic_fast/' + name, regression_checks, args: [name])
endforeach
foreach name : ['held-species-observations', 'addition-endpoint-model', 'addition-endpoint-layout',
                'addition-endpoint-retry', 'electrolyte-row-signed-zero']
  test('regression/Release/' + name, regression_checks, args: [name], timeout: 600)
endforeach
foreach name : ['mdea-stability-acceptance', 'merkley-saturation-loading']
  test('regression/Application/' + name, regression_checks, args: [name], timeout: 600)
endforeach
test('regression_fit', regression_checks, args: ['R2'], timeout: 600)
test('regression/Explicit/reactive-cp', regression_checks, args: ['reactive-cp'], timeout: 600)

regression_association_site_checks = executable(
  'regression_association_site_checks',
  'tests/native/regression_association_site_checks.cpp',
  dependencies: [eigen_dep, cppad_headers_dep] + quadmath_dep,
  kwargs: check_kwargs,
)
test('regression/Explicit/association-site-fraction', regression_association_site_checks, timeout: 600)

# Inject deterministic deadlines during real observations and sample generation.
regression_clock_args = linux ? ['-Wl,--wrap=_ZNSt6chrono3_V212steady_clock3nowEv'] : []
regression_pareto_checks = executable(
  'regression_pareto_checks',
  'tests/native/regression_pareto_checks.cpp',
  dependencies: private_check_deps,
  link_args: regression_clock_args,
  kwargs: private_check_kwargs,
)
test('regression/Automatic_fast/pareto', regression_pareto_checks)

regression_profile_checks = executable(
  'regression_profile_checks',
  'tests/native/regression_profile_checks.cpp',
  dependencies: private_check_deps,
  link_args: regression_clock_args,
  kwargs: private_check_kwargs,
)
test('regression/Automatic_fast/profile', regression_profile_checks)

regression_design_checks = executable(
  'regression_design_checks',
  'tests/native/regression_design_checks.cpp',
  dependencies: [eigen_dep, cppad_headers_dep] + quadmath_dep,
  kwargs: check_kwargs,
)
test('regression/Automatic_fast/design', regression_design_checks)

regression_observation_kinds_checks = executable(
  'regression_observation_kinds_checks',
  'tests/native/regression_observation_kinds_checks.cpp',
  dependencies: [eigen_dep, cppad_headers_dep] + quadmath_dep,
  kwargs: check_kwargs,
)
test('regression/Automatic_fast/observation-kinds', regression_observation_kinds_checks)

regression_global_checks = executable(
  'regression_global_checks',
  'tests/native/regression_global_checks.cpp',
  dependencies: private_check_deps,
  link_args: regression_clock_args,
  kwargs: private_check_kwargs,
)
test('regression/Automatic_fast/global-fit', regression_global_checks)

# Native tests that exercise hidden implementation symbols.
foreach native_check : ['association_refinement', 'stability_trial', 'saturation_at_temperature',
                        'reuse', 'minimax', 'regression_reuse']
  executable_test = executable(
    native_check + '_checks',
    'tests/native/' + native_check + '_checks.cpp',
    override_options: ['optimization=1', 'b_lto=false'],
    cpp_args: native_warnings + (windows ? ['-DEPCSAFT_NATIVE_STATIC'] : []),
    dependencies: private_check_deps + (native_check == 'minimax' ? [ipopt_headers_dep] : []),
    include_directories: native_inc,
    link_with: epcsaft_private,
    build_by_default: false,
  )
  if native_check == 'minimax'
    test('regression/Automatic_fast/r2-d7-minimax-analytic', executable_test)
  elif native_check == 'regression_reuse'
    test('regression/Automatic_fast/retained-observation-origins', executable_test)
  elif native_check == 'reuse'
    test('properties/Automatic_fast/retained-state-origins', executable_test)
  elif native_check == 'association_refinement'
    test('properties/association-refinement', executable_test)
  elif native_check == 'stability_trial'
    foreach name : ['recovery-support', 'relaxed-split-point', 'pure-association-publication',
                    'candidate-publication', 'solve-error-curvature', 'mea-below-bubble-hold']
      test('equilibrium/Automatic_fast/' + name, executable_test, args: [name])
    endforeach
  else
    test('equilibrium/Automatic_fast/saturation-at-temperature', executable_test)
  endif
endforeach

foreach asl_check : ['pressure_chart', 'equilibrium']
  name = 'asl_' + asl_check + '_checks'
  asl_checks = executable(
    name,
    'tests/native/' + name + '.cpp',
    override_options: ['optimization=1', 'b_lto=false'],
    cpp_args: native_warnings + (windows ? ['-DEPCSAFT_NATIVE_STATIC'] : []),
    dependencies: private_check_deps,
    include_directories: native_inc,
    link_with: epcsaft_private,
    build_by_default: false,
  )
  test('regression/Explicit/asl-' + asl_check.replace('_', '-'), asl_checks)
endforeach

specification_checks = executable(
  'specification_checks',
  'tests/native/specification_checks.cpp',
  dependencies: private_check_deps,
  kwargs: private_check_kwargs,
)
test('specification', specification_checks)
