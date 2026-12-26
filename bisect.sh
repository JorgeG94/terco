#!/bin/bash
# Recompile one file at a time with other options, relink, run the two failing tests.
B=$PWD/build
E1=src/solvation/efp
run() {
  ninja -C $B check_efp_gradient check_esp_damping > ninja.log 2>&1 || { echo "RELINK FAILED"; tail -5 ninja.log; }
  echo "##### $1"
  (cd test; timeout 300 ../build/test/check_efp_gradient 2>&1 | grep -E 'from differences|FAILED|Message|blocks for one|pairs differ' | sed 's/^/  G /'
   timeout 300 ../build/test/check_esp_damping 2>&1 | grep -E 'FAILED|Message' | sed 's/^/  D /')
}
object() { (cd $B; ninja -t targets all | sed -n 's/^\(.*\/'"$1"'\.o\): .*/\1/p' | head -1); }
compile() { # file, sed script
  local o c; o=$(object $1); c=$(cd $B; ninja -t commands -s "$o" | tail -1)
  c=$(echo "$c" | sed -E "$2")
  [ -n "$SHOW" ] && echo "  $c" | cut -c1-900
  (cd $B; bash -c "$c") || echo "COMPILE FAILED $1"
}
LOW='s/ -fast / /g; s/ -O3 / -O1 /g'
run "as built"
FILES="trc_efp_system.F90 trc_efp_multipole.F90 trc_efp_multipole_grad.F90 trc_efp_integrals.F90 trc_efp_slopes.F90 trc_efp_pair.F90 trc_efp_pair_grad.F90 trc_efp_energy.F90 trc_efp_gradient.F90 check_efp_gradient.F90"
SHOW=1 compile trc_efp_slopes.F90 "$LOW"; compile trc_efp_slopes.F90 's/^//'
for f in $FILES trc_esp_damping.F90; do compile $f "$LOW"; done
run "all of them at -O1"
for f in $FILES trc_esp_damping.F90; do compile $f 's/^//'; done
for f in $FILES trc_esp_damping.F90 check_esp_damping.F90; do
  compile $f "$LOW"; run "$f at -O1"; compile $f 's/^//'
done
for f in trc_efp_slopes.F90 trc_efp_pair_grad.F90 trc_efp_gradient.F90 trc_esp_damping.F90 check_esp_damping.F90; do
  compile $f 's/ -fast / /g; s/ -O3 / -O2 /g'; run "$f at -O2"
  compile $f 's/ -O3 / -O2 /g'; run "$f at -fast -O2"
  compile $f 's/ -fast / /g'; run "$f at -O3"
  compile $f 's/^//'
done
run "as built again"
