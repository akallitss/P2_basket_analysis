#!/usr/bin/env bash
# run_local.sh -- build and run ion_transit with the local Garfield++ (stage 54); outputs in results/.
#   ./run_local.sh            # all configurations below, in parallel
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source /local/home/ak271430/Software/root/bin/thisroot.sh
source /local/home/ak271430/Software/garfieldpp/install/share/Garfield/setupGarfield.sh
B="${BUILD_DIR:-$HERE/build}"
cmake -S "$HERE" -B "$B" -DCMAKE_BUILD_TYPE=Release >/dev/null && cmake --build "$B" -j8 >/dev/null
M="$HERE/mobility"; R="$HERE/results"; mkdir -p "$R"
N="${NAVAL:-20}"
run() { "$B/ion_transit" "$R/$1" "$M/$2" "$3" 150 "$N" 0.40 "${4:-5}" > "$R/$1.log" 2>&1 & }
run central_430 blanc_central.txt 430
run fast_430 blanc_fast.txt 430
run slow_430 blanc_slow.txt 430
run arplus_430 IonMobility_Ar+_Ar.txt 430
run t2k_430 t2k_measured.txt 430
run central_340 blanc_central.txt 340 2
run central_380 blanc_central.txt 380 3
run arplus_340 IonMobility_Ar+_Ar.txt 340 2
wait
grep -h "transit" "$R"/*.log
