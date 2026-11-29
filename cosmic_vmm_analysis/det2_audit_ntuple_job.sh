#!/bin/bash
# HTCondor job: det2_audit_ntuple.py on ONE weekend run (argument: run number). Output $W/analysis/det2_audit/ntuple/run$r.npz
W=${W:-/eos/experiment/ntof/data/x17/p2_sps_july/vmm_cosmic_run_oct26/analysis_lxplus/weekend_20261119}
r=$1
cd $W || exit 1
source pipeline/env.sh
export PYTHONPATH=$W/pipeline/cva:$W/analysis/muon_funnel:$PYTHONPATH
OUT=analysis/det2_audit/ntuple
if [ -s $OUT/run$r.npz ] && [ -z "$FORCE" ]; then echo "run $r exists"; exit 0; fi
J=$(python3 -c "
import json, os; d=json.load(open('pseudo/chunks.json'))
f = [f'tags/eff_run{k}.json' for k, v in sorted(d.items()) if v['run'] == $r]
print(' '.join(f) if f and all(os.path.exists(x) for x in f) else '')")
if [ -z "$J" ]; then echo "run $r: no chunks"; exit 0; fi
echo "start $(date '+%F %T') on $(hostname): run $r, $(echo $J | wc -w) chunks"
python3 analysis/det2_audit/det2_audit_ntuple.py $J --paddles analysis/muon_funnel/paddles_fit_20261104.json \
    --pointing analysis/muon_funnel_pointing/pointing.json --paddle-cut 3 --out /tmp/ak_nt_run$r.npz || exit 2
cp /tmp/ak_nt_run$r.npz $OUT/run$r.npz && rm -f /tmp/ak_nt_run$r.npz
echo "end $(date '+%F %T')"
