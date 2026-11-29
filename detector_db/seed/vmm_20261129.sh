#!/bin/bash
# vmm_20261129.sh -- the VMM cosmic stand folded into the database (one-time; provenance). Run from detector_db/.
# Shares = muon_funnel.py classes of the scintillator-tagged muons predicted on the chamber (found / silent / far /
# near-but-late), REF electronics (gain 4.5, trimmed thresholds K-18), as in the CERN note "Where do the missed muons go?".
# Future periods: `p2db.py ingest-vmm --funnel <muon_funnel_summary.py OUT.json> --map ... --period ... --from ...`.
set -e
P="../.venv/bin/python p2db.py"
AUD=data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/breakdown
REF="REF (g4.5 trimmed_Km18)"

# weekend 19-23 Nov, runs 268-388: det3 IN, det2 MID, det1 OUT (classes of the audit's per-muon tables)
$P add-vmm wknd_20261119_P2_IN  --det det3 --position P2_IN  --config "$REF" --from 2026-11-19 --to 2026-11-23 \
   --runs "268-388 (REF configuration runs)" --readout "VMM 2-7" --hv 420/720 --n 11752 \
   --found 0.8497 --silent 0.0959 --far 0.0496 --late 0.0048 --source "$AUD/results.json classes.P2_IN"
$P add-vmm wknd_20261119_P2_MID --det det2 --position P2_MID --config "$REF" --from 2026-11-19 --to 2026-11-23 \
   --runs "268-388 (REF configuration runs)" --readout "VMM 8-13" --hv 430/730 --n 14390 \
   --found 0.8019 --silent 0.1317 --far 0.0589 --late 0.0076 \
   --blind "VMM 10 ch 29, 43, 59, 60, 62 and VMM 11 ch 48: bad on the read-out side (same with det5)" \
   --blind "VMM 9 ch 19-63 blind before the sl 1 bit of 13 Nov" \
   --notes "silent 13.8 % (all configurations) = 4.1 chamber + 7.2 threshold tail + 1.1 pads + small (audit 29 Nov)" \
   --source "$AUD/results.json classes.P2_MID; cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md"
$P add-vmm wknd_20261119_P2_OUT --det det1 --position P2_OUT --config "$REF" --from 2026-11-19 --to 2026-11-23 \
   --runs "268-388 (REF configuration runs)" --readout "VMM 14-19" --hv 430/730 --n 10154 \
   --found 0.8781 --silent 0.0841 --far 0.0338 --late 0.0040 --source "$AUD/results.json classes.P2_OUT"

# night 23 -> 24 Nov, runs 391-406, det5 at MID (default read-out)
$P add-vmm night_20261123_P2_MID --det det5 --position P2_MID --config "$REF" --from 2026-11-23 --to 2026-11-24 \
   --runs "391-406" --readout "VMM 8-13" --hv 430/730 --n 9162 \
   --found 0.7653 --silent 0.1726 --far 0.0503 --late 0.0118 \
   --blind "Kapton on the c4 adaptation card: VMM 11 ch 27 and 23" --blind "VMM 9 ch 0 and 35, VMM 11 ch 52" \
   --notes "funnel with current cuts: 17.3 +- 0.4 % silent" \
   --source "$AUD/results_det5.json (det5 g4.5 trimmed_Km18); cosmic_vmm_analysis/HANDOFF_swap_20261127.md sec. 2a"
$P add-vmm night_20261123_P2_OUT --det det1 --position P2_OUT --config "$REF" --from 2026-11-23 --to 2026-11-24 \
   --runs "391-406" --readout "VMM 14-19" --hv 430/730 --silent 0.080 \
   --notes "8.0 +- 0.3 % silent; found share not tabulated" --source "cosmic_vmm_analysis/HANDOFF_swap_20261127.md sec. 2a"

# night 24 -> 25 Nov after the MID <-> OUT read-out swap, runs 407 and 410-424
$P add-vmm swap_20261124_P2_MID --det det5 --position P2_MID --config "$REF" --from 2026-11-24 --to 2026-11-25 \
   --runs "407, 410-424" --readout "VMM 14-19 (after the swap)" --hv 430/730 --silent 0.170 \
   --blind "Kapton redone on card H8: VMM 17 ch 31 (c4 top strip 97) cut" \
   --notes "17.0 +- 0.4 % silent: unchanged by the swap, so not the read-out; only MID is on the iseg NHR supply" \
   --source "cosmic_vmm_analysis/HANDOFF_swap_20261127.md sec. 0, 2a"
$P add-vmm swap_20261124_P2_OUT --det det1 --position P2_OUT --config "$REF" --from 2026-11-24 --to 2026-11-25 \
   --runs "407, 410-424" --readout "VMM 8-13 (after the swap)" --hv 430/730 --silent 0.080 \
   --notes "8.0 +- 0.3 % silent, unchanged" --source "cosmic_vmm_analysis/HANDOFF_swap_20261127.md sec. 2a"

# the seed's stand events that these records replace
$P remove-event det1 --match "Stand REF runs: 87.8" --reason "replaced by VMM record wknd_20261119_P2_OUT"
$P remove-event det3 --match "Stand REF runs: 85.2" --reason "replaced by VMM record wknd_20261119_P2_IN"
$P remove-event det5 --match "Stand: 17.0-17.3" --reason "replaced by VMM records night_20261123 / swap_20261124"
