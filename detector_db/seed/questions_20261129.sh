#!/bin/bash
# questions_20261129.sh -- the open questions of the 29 Nov seed moved into questions.json, and Alexandra's answers of
# 29 Nov applied (one-time; provenance). Run from detector_db/.
set -e
P="../.venv/bin/python p2db.py"
BY="Alexandra (29 Nov 2026)"

# ---- questions -------------------------------------------------------------------------------------------------
$P question add det1 --about bulk.date --event "Bulked at Saclay (Alex+Arnaud)" --question "det1 bulk date: 10 or 11 Jun?" \
   --says "10 Jun=bulk-lab R&D slides, slide 10" --says "11 Jun=run_config description 'Bulked at 11-6-26'"
$P question add det1 --event "Mesh-HV contact redone" --question "det1 mesh-HV contact repair: which day between 10 and 19 Jul, by whom?" \
   --says "not recorded; 'repaired det1' first logged 19 Jul=commit 802e5e8"
$P question add det3 --about bulk.date --event "Bulked at Saclay (Alex+Enzo), ~12 N/cm, evacuation line" --question "det3 bulk date: 2 Jul or 25 Jun?" \
   --says "2 Jul=bulk-lab R&D slides, Fe55 run_config" --says "25 Jun=run_config description 'Bulked at 25-6-26'"
$P question add det4 --about bulk.date --event "Bulked at Saclay (Alex+Enzo), 12 N/cm" --question "det4 bulk date: 8 or 9 Jul?" \
   --says "9 Jul=bulk-lab R&D slides (8 Jul = the failed 5th board)" --says "8 Jul=7-15 / 7-16 run_configs, p2_qa_config"
$P question add det2 --event "Fe55 mesh scan on the banco bench" --question "18 Jul Fe55 run: which chambers were on FEU 3 and FEU 4?" \
   --says "FEU 3 det2 (P2_OUT), FEU 4 det3 (P2_MID)=run_config of the run" --says "contradicted by the logbook=sps_beam_analysis/chamber_history.py:13" \
   --says "det2 on FEU 3 supported by the gain-map correlation r = 0.81=AUDIT_det2_deformation sec. 9"
$P question add det3 --event "Fe55 mesh scan on the banco bench (FEU 4)" --question "18 Jul Fe55 run: was det3 the chamber on FEU 4?" \
   --says "yes=run_config of the run" --says "disputed=sps_beam_analysis/chamber_history.py:13"
$P question add det3 --event "Chamber dies over ~4 h" --question "det3's death on 16 Jul: gas / water front or drift-electrode HV contact? Was the contact found open?" \
   --says "gas / water front=lifetime autopsy, 19 Jul" --says "drift-electrode contact=feedback deck slide 13, roadmap"
$P question add det4 --question "SPS 26 Jul: the Kapton at P2_IN, on det4 or det2? Which run (mesh_drift_scan_up_1) is which chamber?" \
   --says "unconfirmed=sps_beam_analysis/chamber_history.py:39-48"
$P question add shared --question "Where were det1, det2, det3 between the SPS test (~2 Aug) and the VMM stand (22 Oct), and det5 between 10 Sep and 23 Nov?" \
   --says "not recorded=history compilation 29 Nov"
$P question add det1 --event "Cable-length study" --question "Which chamber was used for the 29 Sep - 7 Oct cable-length study?" \
   --says "det1 probable, not named in the files=cable_length/cable_length_study.py"
$P question add det5 --about bulk.date --event "Bulked at CERN" --question "det5: bulk date, bulk sheet, mask Gerber version, frame height (drift gap measured 6.0-6.75 mm)" \
   --says "July, day not recorded=CERN chamber feedback deck slide 2"
$P question add shared --question "Microscope check of the 3 mm small-pillar pitch on a Saclay board (every bulk sheet says Mask_M2_V2, 4 mm)" \
   --says "3.0 mm measured from the data=AUDIT_det2_pillar_lattice"
$P question add shared --event "All three stand chambers lose gain" --question "30 Oct gain loss of the three stand chambers: gas or HV?" \
   --says "not checked=cosmic_vmm_analysis/note/part2b.py:483-490"
$P question add shared --question "Soldering, window-gluing and HV-in-air records for det1, det3, det4, det5" --says "only det2's are in the slides=bulk-lab R&D slides"
$P question add shared --question "Add the 2025 prototypes (SPS TbSPS25 'P2 Large', 'P2 Small 1 & 3', DREAM 'P2_SPS25') as chambers?" \
   --says "vmm_mapping.py:23-73; sps_beam_analysis/sps_config.py:576-596"
$P question add shared --event "SPS beam test ends" --question "End of the SPS beam test: 2 Aug (logbook) or 31 Jul (roadmap)?" \
   --says "2 Aug=logbook stops Sun 2 Aug" --says "23-31 Jul=CONFERENCE_ROADMAP.md"

# ---- answers of 29 Nov ------------------------------------------------------------------------------------------
$P question resolve Q1 --by "$BY" --answer "11 Jun" --set bulk.date=2026-06-11 --set bulk.date_conflict=null \
   --event-date "Bulked at Saclay (Alex+Arnaud)=2026-06-11"
$P question resolve Q3 --by "$BY" --answer "25 Jun (the run_config description was right)" --set bulk.date=2026-06-25 \
   --set bulk.date_conflict=null --event-date "Bulked at Saclay (Alex+Enzo), ~12 N/cm, evacuation line=2026-06-25"
$P question add det3 --question "If det3 was bulked on 25 Jun, which board are the slides' 1 Jul (bulk postponed, mesh came off) and 2 Jul (bulk, ~12 N/cm, evacuation line, half the UV lamps) rows? Are the det3 bulk details (people, tension, curing) from that row right?" \
   --says "det3's bulk details were taken from the 2 Jul row=seed 29 Nov" --event "Bulk postponed one day"
$P question resolve Q5 --tentative --by "$BY" --answer "det1, det2 and det3 have Fe55 data (not certain): consistent with the run_config labels (FEU 3 det2, FEU 4 det3); det1 has its own Fe55 run (9 Sep)"
$P question resolve Q6 --tentative --by "$BY" --answer "det1, det2 and det3 have Fe55 data (not certain): consistent with det3 on FEU 4"
$P question resolve Q9 --tentative --by "$BY" --answer "det4: stored in a box at the cosmic bench since July, after the SPS test. det1-3 and det5: still open"
$P set det4 status.location "Saclay cosmic bench room, stored in a box"
$P set det4 status.state "stored since July (after the SPS beam test), not powered"
$P set det4 status.source "$BY"
$P add-event det4 --date 2026-07 --approx --type status_change --title "Stored in a box at the cosmic bench after the SPS test" \
   --location "Saclay cosmic bench room" --source "$BY"
