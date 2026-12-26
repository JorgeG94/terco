#!/bin/bash
# Build only what check_efp_gradient uses and link it by hand: small.sh <build dir>
B=$1; T=test/unit/CMakeFiles/check_efp_gradient.dir/__/check_efp_gradient.F90.o
[ -n "$(cd $B; ninja -t query $T 2>/dev/null)" ] || T=$(cd $B; ninja -t targets all | sed -n 's/^\(.*check_efp_gradient\.F90\.o\): .*/\1/p' | head -1)
ninja -C $B $T > small.log 2>&1 || { tail -40 small.log; exit 1; }
echo "objects: $(find $B/CMakeFiles/terco.dir -name '*.o' | wc -l)"
FC=${FC:-gfortran}; shift
B=$(realpath $B); LIBS="test/libterco_test_basis.a _deps/test-drive-build/libtest-drive.a _deps/pic-blas-build/libpic-blas.a _deps/pic-mpi-build/libpic-mpi.a _deps/pic-build/libpic.a _deps/pic-build/libpic_core.a _deps/jsonfortran-build/libjsonfortran.a"
for l in $LIBS; do (cd $B; ninja $l >> $B/libs.log 2>&1 || ninja -t targets all | grep -F "$(basename $l):"); done
cd $B; $FC $T $(find CMakeFiles/terco.dir -name '*.o') $LIBS $LIBS ${BLAS:--llapack -lblas} -o efpgrad 2> link.log || { grep -i undefined link.log | sort | uniq -c | sort -rn | head -20; exit 1; }
echo linked
