#!/bin/bash
# HTCondor job: det2_audit_shifted_hits.py on ONE weekend run (argument: run number)
W=/eos/experiment/ntof/data/x17/p2_sps_july/vmm_cosmic_run_oct26/analysis_lxplus/weekend_20261119
r=$1
cd $W || exit 1
source pipeline/env.sh
export PYTHONPATH=$W/pipeline/cva:$W/analysis/muon_funnel:$PYTHONPATH
OUT=analysis/det2_audit/shift
if [ -s $OUT/run$r.npz ] && [ -z "$FORCE" ]; then echo "run $r exists"; exit 0; fi
J=$(python3 -c "
import json, os; d=json.load(open('pseudo/chunks.json'))
f = [f'tags/eff_run{k}.json' for k, v in sorted(d.items()) if v['run'] == $r]
print(' '.join(f) if f and all(os.path.exists(x) for x in f) else '')")
if [ -z "$J" ] || [ ! -s analysis/det2_audit/ntuple/run$r.npz ]; then echo "run $r: no chunks / ntuple"; exit 0; fi
echo "start $(date '+%F %T') on $(hostname): run $r"
python3 analysis/det2_audit/det2_audit_shifted_hits.py analysis/det2_audit/ntuple/run$r.npz $J --out /tmp/ak_sh_run$r.npz || exit 2
cp /tmp/ak_sh_run$r.npz $OUT/run$r.npz && rm -f /tmp/ak_sh_run$r.npz
echo "end $(date '+%F %T')"
