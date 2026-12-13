"""Save inputs from the bindings host before rattler removes the staging prefix."""
import os
import shutil
from pathlib import Path

stage = Path(os.environ["WHEEL_STAGE"])
prefix = Path(os.environ["LIBRARY_PREFIX"])
for dll in ("epcsaft_ipopt_31420", "dmumps", "openblas", "libblas", "liblapack", "libomp"):
    shutil.copyfile(prefix / f"bin/{dll}.dll", stage / f"{dll}.dll")
shutil.copy(prefix / "lib/epcsaft_ipopt_31420.lib", stage)
for file in ("compilers.txt", "dll.txt"):
    shutil.copy(prefix / "share/epcsaft-ipopt-probe" / file, stage)

licenses = stage / "notices"
licenses.mkdir()
projects = Path("engine/build/subprojects")
cppad, = projects.glob("CppAD-*")
highs, = projects.glob("HiGHS-*")
for name, path in {
    "NOTICE": "NOTICE", "Ipopt": "ipopt-source/LICENSE", "Ceres": "ceres-source/LICENSE",
    "nanobind": "licenses/nanobind-LICENSE", "robin-map": "licenses/robin-map-LICENSE",
    "Eigen-MPL-2.0": "licenses/Eigen-COPYING.MPL2",
    "HiGHS": highs / "LICENSE.txt", "pdqsort": highs / "extern/pdqsort/license.txt",
    "filereaderlp": highs / "highs/io/filereaderlp/LICENSE",
    "CppAD": cppad / "COPYING", "CppAD-EPL": cppad / "epl-2.0.txt",
    "NIST": "engine/data/superancillary/LICENSE-NIST.md",
    "ASL-funcadd": projects / "packagefiles/asl/funcadd.h",
    "ASL-stdio1": projects / "packagefiles/asl/stdio1.h",
}.items():
    shutil.copyfile(path, licenses / name)
