#!/bin/bash
# HTCondor job (lxplus): per-muon ntuple of ONE sub-run of the 3-5 Nov 2026 global threshold scan "wk2" (runs 181-230)
# for the det2 missed-muon audit of 29 Nov 2026.  Argument: run number.
#
#   1. the capture files of runs/run_N/cfg_*/raw_daq_data (sorted) are cut in chunks of NF (3) consecutive files
#      (= 3 min, the time granularity of the weekend 19-22 Nov chunks; the last chunk may have 1-2 files);
#   2. efficiency_tp.py of the weekend pipeline copy (22.5 ns SRS tick) on every chunk, with the options of the
#      weekend dumps (--conn-shift=-1, the two P2_IN orders, --dead-vmm 0,1, --scint-ch 0:40, all cuts at their
#      defaults = the 'params' of weekend tags/eff_run26801.json), but WITHOUT --dump-tags / --dump-diag (not needed:
#      det2_audit_ntuple.py only reads params + latency_ns + offset_mm) -> tags/eff_run<N><kk>.json,
#      title "run_<N><kk> <cfg label>" (kk = 2-digit chunk index, as the weekend pseudo-runs);
#   3. det2_audit_ntuple.py (unchanged, md5 checked against the weekend copy) on all chunk jsons of the run with the
#      weekend pointing / paddle files and --paddle-cut 3 -> ntuple/run<N>.npz.
# No HV-monitor spark veto (as the weekend funnel); the ntuple has the wall-clock time of every muon (column 'wall').
# Outputs under $A = .../analysis_lxplus/wk2_det2_audit (tags/, ntuple/, logs/). Nothing else is written on EOS.
VB=/eos/experiment/ntof/data/x17/p2_sps_july/vmm_cosmic_run_oct26     # (not BASE: the LCG setup overwrites $BASE)
W=$VB/analysis_lxplus/weekend_20261119
A=$VB/analysis_lxplus/wk2_det2_audit
NF=${NF:-3}
r=$1
[ -n "$r" ] || { echo "usage: $0 RUN"; exit 2; }
source $W/pipeline/env.sh
export PYTHONPATH=$W/pipeline/cva:$W/analysis/muon_funnel:$PYTHONPATH
if [ -s $A/ntuple/run$r.npz ] && [ -z "$FORCE" ]; then echo "run $r exists"; exit 0; fi
ncfg=$(ls -d $VB/runs/run_$r/cfg_* 2>/dev/null | wc -l)
[ "$ncfg" = 1 ] || { echo "run $r: $ncfg cfg directories, expected 1"; exit 3; }
cfg=$(ls -d $VB/runs/run_$r/cfg_*)
lab=$(basename "$cfg" | sed 's/cfg_gain4.5_peaktime200_opt_cosmic_//')
mapfile -t F < <(ls "$cfg"/raw_daq_data/*.pcapng | sort)
n=${#F[@]}
[ "$n" -gt 0 ] || { echo "run $r: no capture files"; exit 3; }
nch=$(( (n + NF - 1) / NF ))
[ "$nch" -lt 100 ] || { echo "run $r: $nch chunks >= 100"; exit 3; }
T=$(mktemp -d "${_CONDOR_SCRATCH_DIR:-/tmp}/ak_wk2_${r}_XXXXXX")
echo "start $(date '+%F %T') on $(hostname): run $r, $lab, $n files, $nch chunks of $NF; scratch $T"
J=()
for ((k = 1; k <= nch; k++)); do
    id=$(printf '%d%02d' "$r" "$k")
    files=$(printf '%s\n' "${F[@]:$(( (k - 1) * NF )):$NF}" | paste -sd,)
    if python3 $W/pipeline/cva/efficiency_tp.py "$files" "$T/eff_run$id.json" --conn-shift=-1 --dead-vmm 0,1 \
        --scint-ch 0:40 --order "P2_IN:3=bot:rev|top:lin" --order "P2_IN:5=bot:rev|top:lin" \
        --title "run_$id $lab" > "$T/eff_run$id.log" 2>&1; then
        J+=("$T/eff_run$id.json")
    else
        echo "chunk $id: efficiency_tp.py FAILED: $(tail -1 "$T/eff_run$id.log")"
    fi
done
echo "efficiency_tp done $(date '+%T'): ${#J[@]} of $nch chunks"
[ "${#J[@]}" -gt 0 ] || exit 4
python3 $A/code/det2_audit_ntuple.py "${J[@]}" --paddles $W/analysis/muon_funnel/paddles_fit_20261104.json \
    --pointing $W/analysis/muon_funnel_pointing/pointing.json --paddle-cut 3 --out "$T/run$r.npz" > "$T/nt.log" 2>&1
rc=$?
tail -2 "$T/nt.log"
# small files to EOS in two tar balls (per-chunk json + log), then the ntuple
(cd "$T" && tar czf tags_run$r.tgz eff_run*.json eff_run*.log nt.log)
cp "$T/tags_run$r.tgz" $A/tags/tags_run$r.tgz
[ $rc = 0 ] || { echo "run $r: det2_audit_ntuple.py FAILED (rc $rc)"; tail -5 "$T/nt.log"; exit 5; }
cp "$T/run$r.npz" $A/ntuple/run$r.npz || exit 6
[ "${#J[@]}" = "$nch" ] || echo "run $r: WARNING $(( nch - ${#J[@]} )) chunk(s) missing in the ntuple"
rm -rf "$T"
echo "end $(date '+%F %T')"
