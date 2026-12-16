#!/bin/bash
# Rebuild the 16 Dec 2026 VMM calibration deck (pptx + pdf). Usage: build_deck_vmm_calib.sh [--figs]
#   --figs  also regenerate all the figures (figs2 loads the det2_long_repos waveform table, a few minutes)
# Overwrites the pptx: changes made by hand in PowerPoint are lost, port them into deck_vmm_calib_summary.py first.
set -e
N=$(cd "$(dirname "$0")" && pwd)
W=${W:-/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings}
F=$W/.build_P2_VMM_Calibration_Summary/figs
OUT=${OUT:-P2_VMM_Stand_Calibration_and_Limits_2026-12-16.pptx}
if [ "$1" = "--figs" ]; then
  for s in figs figs2 figs3 figs4; do "$N/../../.venv/bin/python" "$N/deck_vmm_calib_summary_$s.py" "$F"; done
fi
cd "$W"
~/miniconda3/bin/python "$N/deck_vmm_calib_summary.py" .build_P2_Detector_Performance/build.py \
    P2_Detector_Performance_Gain_2026-11-20.pptx "$F" "$OUT"
soffice --headless --convert-to pdf "$OUT" >/dev/null 2>&1
ls -la "${OUT%.pptx}".*
