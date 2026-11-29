#!/bin/bash
# HTCondor job: det2_audit_shifted_hits.py on ONE weekend run (argument: run number)
W=/eos/experiment/ntof/data/x17/p2_sps_july/vmm_cosmic_run_oct26/analysis_lxplus/weekend_20261119
r=$1
cd $W || exit 1
source pipeline/env.sh
export PYTHONPATH=$W/pipeline/cva:$W/analysis/muon_funnel:$PYTHONPATH
OUT=analysis/det2_audit/scint
if [ -s $OUT/run$r.json ] && [ -z "$FORCE" ]; then echo "run $r exists"; exit 0; fi
J=$(python3 -c "
import json, os; d=json.load(open('pseudo/chunks.json'))
f = [f'tags/eff_run{k}.json' for k, v in sorted(d.items()) if v['run'] == $r]
print(' '.join(f) if f and all(os.path.exists(x) for x in f) else '')")
if [ -z "$J" ]; then echo "run $r: no chunks / ntuple"; exit 0; fi
echo "start $(date '+%F %T') on $(hostname): run $r"
python3 analysis/det2_audit/det2_audit_scint_pairs.py $J --out /tmp/ak_sp_run$r.json || exit 2
cp /tmp/ak_sp_run$r.json $OUT/run$r.json && rm -f /tmp/ak_sp_run$r.json
echo "end $(date '+%F %T')"
