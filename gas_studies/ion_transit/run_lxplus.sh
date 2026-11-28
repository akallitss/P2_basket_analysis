#!/usr/bin/env bash
# run_lxplus.sh -- stage 54: build ion_transit on lxplus (Garfield++ LCG_109) and run the configurations below
# detached; fetch copies the outputs into results/.
#   ./run_lxplus.sh launch | status | fetch
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HOST="${HOST:-lxplus}"
SSH="ssh -o BatchMode=yes $HOST"; SCP="scp -o BatchMode=yes"
LCG_VIEW="${LCG_VIEW:-/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt}"
RB=stage54_ion
NAVAL="${NAVAL:-20}"
cmd="${1:-status}"
case "$cmd" in
launch)
  $SSH "mkdir -p ~/$RB/src ~/$RB/mobility ~/$RB/out"
  $SCP "$HERE/ion_transit.cpp" "$HERE/CMakeLists.txt" "$HOST:~/$RB/src/"
  $SCP "$HERE"/mobility/*.txt "$HOST:~/$RB/mobility/"
  $SSH "LCG_VIEW=$LCG_VIEW RB=$RB NAVAL=$NAVAL bash -s" <<'REMOTE'
set -eo pipefail
source "$LCG_VIEW/setup.sh"
cd ~/$RB/src && cmake -DCMAKE_BUILD_TYPE=Release -S . -B build >/dev/null && cmake --build build -j4 >/dev/null
echo "built on $(hostname)"
M=~/$RB/mobility; O=~/$RB/out
# name mobility V stride
cat > ~/$RB/todo.txt <<LIST
central_430 blanc_central.txt 430 5
central_420 blanc_central.txt 420 5
central_400 blanc_central.txt 400 4
central_380 blanc_central.txt 380 3
central_365 blanc_central.txt 365 2
central_340 blanc_central.txt 340 1
fast_430 blanc_fast.txt 430 5
slow_430 blanc_slow.txt 430 5
arplus_430 IonMobility_Ar+_Ar.txt 430 5
arplus_340 IonMobility_Ar+_Ar.txt 340 1
t2k_430 t2k_measured.txt 430 5
LIST
setsid nohup bash -c "
  cat ~/$RB/todo.txt | xargs -P 11 -L 1 bash -c '
    ~/$RB/src/build/ion_transit $O/\$0 $M/\$1 \$2 150 $NAVAL 0.40 \$3 > $O/\$0.log 2>&1 && touch $O/\$0.DONE || touch $O/\$0.FAIL'
" > $O/launch.log 2>&1 < /dev/null &
disown || true
echo launched
REMOTE
  ;;
status)
  $SSH "cd ~/$RB/out; ls *.DONE *.FAIL 2>/dev/null | wc -l; for f in *.log; do echo \$f \$(grep -c '^aval' \$f); done" ;;
fetch)
  mkdir -p "$HERE/results"
  $SCP "$HOST:~/$RB/out/*" "$HERE/results/" ;;
esac
