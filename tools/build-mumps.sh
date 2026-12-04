#!/usr/bin/env bash
set -euo pipefail
name=mumps
version=5.6.2
url="https://mumps-solver.org/MUMPS_$version.tar.gz"
digest=13a2c1aff2bd1aa92fe84b7b35d88f43434019963ca09ef7e8c90821a8f1d59a
source "$(dirname "$0")/native-source-cache.sh"
cp Make.inc/Makefile.inc.generic.SEQ Makefile.inc
make -j"$1" d CC="${CC:-cc}" FC="${FC:-gfortran}" FL="${FC:-gfortran}" \
    OPTF="-O2 -fPIC -fallow-argument-mismatch ${FCFLAGS-}" OPTC="-O2 -fPIC -I. ${CFLAGS-}"
mkdir -p "$prefix/lib" "$prefix/include" "$prefix/share/licenses/$name"
cp lib/{libdmumps,libmumps_common,libmpiseq,libpord}.a "$prefix/lib/"
cp include/*.h libseq/{mpi.h,mpif.h} "$prefix/include/"
cp doc/CeCILL-C_V1-*.txt PORD/README "$prefix/share/licenses/$name/"
sed -n '1,/POSSIBILITY OF SUCH DAMAGE/p' src/ana_orderings.F >"$prefix/share/licenses/$name/AMD"
sed -n '/Copyright (c) 1992-2017/,/POSSIBILITY OF SUCH DAMAGE/p' src/dlr_core.F >"$prefix/share/licenses/$name/LAPACK"
install -m644 LICENSE "$prefix/share/licenses/$name/LICENSE"
