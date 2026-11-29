#!/usr/bin/env python3
"""seed_20261129.py -- one-time seed of the P2 detector database with det1-det5 (29 Nov 2026).

Compiled from the run registry (cosmic_bench_analysis/p2_qa_config.py), the handoffs and audits, the SPS logbook
(sps_beam_analysis/logbook/), sps_beam_analysis/chamber_history.py, the bulk-lab R&D slides and feedback decks
(cern-site notes/unlisted/2026-09-1[45]-*), the VMM stand docs (cosmic_vmm_analysis/, DAQ_Control_VMM_Beam/docs/),
and the det1-det4 lifetime autopsy (reports/det_lifetime_autopsy_2026-07/). Every event carries its source.
Where sources disagree the event says so in `conflict` (open questions in detector_db/README.md).

After this seed the JSON files are the source of truth: change them with p2db.py, not by re-running this.
Run:  python3 seed_20261129.py  (refuses to overwrite existing detector files unless --force)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DB = os.path.dirname(HERE)
SEED = 'seed 2026-11-29'

# shorthands for sources
QA = 'cosmic_bench_analysis/p2_qa_config.py'
RND = 'cern-site notes/unlisted/2026-09-15-p2-bulk-lab-rnd.html'
FBS = 'cern-site notes/unlisted/2026-09-14-p2-saclay-chambers-feedback.html'
FBC = 'cern-site notes/unlisted/2026-09-14-p2-cern-chamber-feedback.html'
LOG = 'sps_beam_analysis/logbook/P2_EIC Beam Test July 2026 Log Book.md'
CH = 'sps_beam_analysis/chamber_history.py'
AUT = 'reports/det_lifetime_autopsy_2026-07/det_lifetime_autopsy.tex'
STAND = 'DAQ_Control_VMM_Beam/docs/HANDOFF_COSMIC_THRESHOLD_SCAN.md'
CORR = 'cosmic_vmm_analysis/run_metadata_corrections.json'
SWAP = 'cosmic_vmm_analysis/HANDOFF_swap_20261127.md'
N19 = 'cern-site notes/unlisted/2026-11-19-where-do-the-missed-muons-go-the-vmm-cosmic-stand-step-by-step.html'
H2E = 'cosmic_bench_analysis/HANDOFF_det2_efficiency_20261127.md'
DEF = 'cosmic_bench_analysis/AUDIT_det2_deformation_20261127.md'
PIL = 'cosmic_bench_analysis/AUDIT_det2_pillar_lattice_20261127.md'
VAUD = 'cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md'
RC = 'Cosmic_Bench_DAQ_Control/run_config.py'
EFF = 'data/Cosmic_Bench/Analysis/DET{}_EFFICIENCY.md'
SITE = 'https://alexandra-kallitsopoulou.web.cern.ch/notes/'
GH = 'https://github.com/akallitss/P2_basket_analysis/blob/main/'


def ev(date, typ, title, details='', source='', runs=(), numbers=None, links=(), approx=False, conflict=None,
       location=None):
    e = dict(date=date, type=typ, title=title)
    if approx:
        e['date_approx'] = True
    if details:
        e['details'] = details
    if location:
        e['location'] = location
    if runs:
        e['runs'] = list(runs)
    if numbers:
        e['numbers'] = numbers
    if links:
        e['links'] = [dict(label=l, href=h) for l, h in links]
    if conflict:
        e['conflict'] = conflict
    e['source'] = source
    e['added'] = SEED
    return e


SHARED = [
    ev('2026-04-22', 'inspection', 'Boards and mask pattern checked under the microscope', source=f'{RND} slide 4'),
    ev('2026-05-04', 'other', 'Bulk-lab start-up: 9 dummy bulks, 8 failed (stainless-steel frames); steel frames from 25 Jun',
       details='Dummy bulks 4 May - 18 Jun.', source=f'{RND} slides 7-9'),
    ev('2026-07-20', 'other', 'Chambers mounted and cabled for the SPS; left for CERN on 21 Jul', source=f'{RND} slide 13'),
    ev('2026-07-22', 'beam_test', 'SPS H4 beam test starts (DREAM, Ar/CO2/iC4H10 93/5/2), connectors 4-7 read',
       source=f'{LOG}:13-25, 177-179', location='CERN SPS H4'),
    ev('2026-07-29', 'beam_test', 'SPS: P2 stations moved to VMM read-out (VMM runs 1-67, to 2 Aug)', source=f'{LOG}:487-'),
    ev('2026-08-01', 'beam_test', 'SPS: gas changed to Ar/CF4/iC4H10 88/10/2 (evening)', source=f'{LOG} (Sat "01/03" = 01/08)'),
    ev('2026-08-02', 'beam_test', 'SPS beam test ends (logbook stops)', approx=True,
       conflict='CONFERENCE_ROADMAP.md says 23-31 Jul', source=LOG),
    ev('2026-09-04', 'note_published', 'MPGD2026 talk', source='CONFERENCE_ROADMAP.md:3'),
    ev('2026-09-14', 'note_published', 'Feedback decks: Saclay chambers (det1-4) and the CERN chamber (det5)',
       links=[('Saclay chambers', SITE + 'unlisted/2026-09-14-p2-saclay-chambers-feedback.html'),
              ('CERN chamber', SITE + 'unlisted/2026-09-14-p2-cern-chamber-feedback.html')], source=f'{FBS}; {FBC}'),
    ev('2026-09-15', 'note_published', 'Bulk-lab R&D slides', links=[('slides', SITE + 'unlisted/2026-09-15-p2-bulk-lab-rnd.html')],
       source=RND),
    ev('2026-10-22', 'cosmic_vmm', 'VMM cosmic stand starts: det3 P2_IN, det2 P2_MID, det1 P2_OUT (flat, SPS spacing)',
       details='410/710 V; Samtec 2 m cables; no external trigger.', source=f'{STAND}:30-36', location='Saclay VMM stand'),
    ev('2026-10-26', 'status_change', 'VMM stand: run 112 on, read-out moved to c3-c5, HV 430/730 (P2_IN 420/720)',
       source=CORR),
    ev('2026-10-30', 'defect_found', 'All three stand chambers lose gain until no signal (from ~22:50 Fri 30 Oct); runs 133-169 void',
       details='Gas or HV suspected; cause not checked.', source='cosmic_vmm_analysis/note/part2b.py:483-490'),
    ev('2026-11-24', 'status_change', 'VMM stand: MID<->OUT read-out swap, new DAQ PC (runs 410-424)', source=f'{SWAP} sec. 0-1'),
]

DETS = {}

# ----------------------------------------------------------------------------------------------- det1
DETS['det1'] = dict(
    id='det1', name='P2_1', aliases=dict(sps='P2_MID', vmm_stand='P2_OUT', dream_bench='P2_1'),
    bulk=dict(site='Saclay', date='2026-06-10', date_conflict='RND says 10/06, run_config says Bulked at 11-6-26',
              people='Alex+Arnaud', tension_N_per_cm='~12', mask='Saclay V1 (bulk sheet says Mask_M2_V2)',
              notes='Frame gluing not aligned with the board (frame footprint on the mesh). Sparks at 650 V in air.'),
    geometry=dict(pillar_lattice='3.0 mm measured (det1_long5, 8 sigma)', drift_gap='3.5-4.7 mm, flat (stage 49)',
                  amplification_gap='150 um design; rms <~14 um (all-gap limit)'),
    status=dict(as_of='2026-11-29', location='VMM cosmic stand, P2_OUT (read by VMM 8-13 since 24 Nov)',
                state='HV and LV off since 25 Nov 07:42', source=f'{SWAP} sec. 0'),
    known_issues=['mesh-HV contact (repaired July)', 'Kapton on connector 3 top (26 Jul) and one side of connector 5 (1 Aug)',
                  'connector 2 reads nothing with the July far-slot cabling (bench FEU 6 conn 1/2 work with det2 in Nov: chamber or that cable)'],
    events=[
        ev('2026-06-10', 'bulked', 'Bulked at Saclay (Alex+Arnaud), ~12 N/cm', source=f'{RND} slide 10; {RC}',
           conflict='10 Jun (RND) vs 11 Jun (run_config description)'),
        ev('2026-06-25', 'other', 'First pedestal test on the DREAM bench', source='Cosmic_Bench_DAQ_Control 0b47497'),
        ev('2026-06-28', 'cosmic_dream', 'First overnight run at P1 with mx17_3, 420/600 V', runs=['mx17_det3_p2_det1_overnight_6-27-26'],
           source='run_config.json of that run'),
        ev('2026-06-30', 'cosmic_dream', '24 h long run 420/600, P1, connector 10 off: 54 % (intermittent)', runs=['det1_long'],
           numbers=dict(eff=0.540, mesh_V=420, drift_V=600), source=f'{QA}:394; {EFF.format(1)} sec. 2.1'),
        ev('2026-07-01', 'defect_found', 'Mesh-HV contact failing (arcing, intermittent from 1 Jul)', source=f'{AUT}:46, 410-439'),
        ev('2026-07-02', 'cosmic_dream', 'Mesh HV scan 345-420 V, drift = mesh + 180 V', runs=['det1_hvscan'], source=f'{QA}:966'),
        ev('2026-07-03', 'cosmic_dream', '14 h run 440/600: 3.5 %', runs=['det1_long2'], numbers=dict(eff=0.035),
           source=f'{QA}:404'),
        ev('2026-07-07', 'cosmic_dream', '10 h run 440/600: 11.5-16 %', runs=['det1_long3'], source=f'{QA}:414'),
        ev('2026-07-08', 'hv_training', 'HV training with det2 (mesh 500 / drift 550 V)', source='Cosmic_Bench_DAQ_Control c017c8c'),
        ev('2026-07-09', 'cosmic_dream', 'Run with det2, det1 at P1 430/600 10 h + mesh scan: not responding (3.6 %)',
           runs=['det1_long4', 'det1_hvscan2'], numbers=dict(eff=0.036), source=f'{QA}:425, 452; {EFF.format(1)}:61'),
        ev('2026-07-12', 'note_published', 'Bench report and intermittency note', source='commits 24c1642, e53a743'),
        ev('2026-07-15', 'repair', 'Mesh-HV contact redone', approx=True,
           details='Exact date not recorded; between 10 and 19 Jul ("repaired det1" first logged 19 Jul).',
           source=f'{FBS} slide 13; commit 802e5e8'),
        ev('2026-07-19', 'cosmic_dream', 'Back on the DREAM bench at the far slot (z 702), connectors 2-9: initial 94.7 %, mesh + drift scans, 24 h long run 415/615: 93.4 % / 96.8 % any pad',
           runs=['det1_initial1', 'det1_meshscan1', 'det1_driftscan2', 'det1_long5'],
           numbers=dict(eff=0.934, eff_any=0.968, mesh_V=415, drift_V=615), source=f'{QA}:568-621, 855-874; {EFF.format(1)}'),
        ev('2026-07-22', 'beam_test', 'SPS H4: station P2_MID for the whole test', location='CERN SPS H4', source=f'{CH}:30; {LOG}:458'),
        ev('2026-07-25', 'defect_found', 'SPS: MID mesh hard short (10 uA, sag to ~195 V), trip', source=f'{LOG}:309-312'),
        ev('2026-07-26', 'repair', 'SPS: connector 3 top caused overcurrent, covered with Kapton; back to 450 V by Sunday night',
           source=f'{LOG}:316, 329, 339, 359'),
        ev('2026-07-28', 'beam_test', 'SPS result: 96 % at 450/700, 97 % at drift >= 800 V; time resolution 16-17 ns',
           approx=True, numbers=dict(eff=0.96), source=f'{FBS} slides 4, 12'),
        ev('2026-08-01', 'repair', 'SPS: connector 5 back connector tripped the chamber, one side masked with Kapton',
           source=f'{LOG} (Sat 01/08)'),
        ev('2026-09-09', 'xray_fe55', 'Fe55 on the Saclay VMM bench, hybrids on connectors 2-8, 420/750 V',
           source='fe55_analysis/setups/fe55_det1_2026.yaml'),
        ev('2026-09-29', 'xray_fe55', 'Cable-length study (Hitachi vs Samtec), Fe55, 400-420/750 V', approx=True,
           conflict='chamber not named in the files; det1 probable', source='cable_length/cable_length_study.py:1-30',
           links=[('note', SITE + 'unlisted/2026-10-07-cable-length-and-edge-channels-pulser-bench-vs-fe55.html')]),
        ev('2026-10-22', 'cosmic_vmm', 'VMM stand P2_OUT (VMM 14-19), 410/710 V', location='Saclay VMM stand', source=f'{STAND}:30-36'),
        ev('2026-11-17', 'defect_found', 'Stand: OUT mesh discharge (sag to 404 V, 4.8 uA), off 03:06-03:51, more sags 05:11, 05:55',
           source='DAQ_Control_VMM_Beam/docs/HANDOFF_FAST_RATESCAN.md:367-413'),
        ev('2026-11-19', 'cosmic_vmm', 'Stand REF runs: 87.8 % found / 8.4 % silent', numbers=dict(found=0.878, silent=0.084),
           source=f'{N19} sec. 10c'),
        ev('2026-11-24', 'status_change', 'Read by VMM 8-13 after the MID<->OUT read-out swap', source=f'{SWAP} sec. 0-1'),
    ])

# ----------------------------------------------------------------------------------------------- det2
DETS['det2'] = dict(
    id='det2', name='P2_2', aliases=dict(sps='P2_IN', vmm_stand='P2_MID (until run 388)', dream_bench='P2_2'),
    bulk=dict(site='Saclay', date='2026-06-25', people='Alex+Enzo', tension_N_per_cm='12-13',
              mask='Saclay V1 (bulk sheet says Mask_M2_V2)',
              notes='First board with the evacuation line; misaligned wall; 850 V in air. Mylar window 30 Jun, connectors soldered 2 Jul.'),
    geometry=dict(pillar_lattice='3.0 mm measured (~10 sigma), mask film offset (-2.1, +1.2) mm',
                  drift_gap='3.3 mm centre / 4.0 mm most / 6-7 mm ridge on the left; 4.4 mm nominal zone (wet gas)',
                  amplification_gap='150 um; rms ~6 um (5-8)'),
    status=dict(as_of='2026-11-29', location='DREAM cosmic bench, P1 (z 232, fitted 246)',
                state='All HV off since 26 Nov; mesh ~10 MOhm resistive short; inspect before any HV',
                source=f'{H2E} sec. 1'),
    known_issues=['mesh resistive short (~10 MOhm) since the 26 Nov trip; 440 V mesh cap',
                  'leaky drift frame (SPS, 28 Jul)',
                  'chamber shorts: c2 bot pads 140-143, c3 top 332/334 (seen in July and November through different FEU channels)',
                  'c8 shorts (pads 942-944, 988-990, 991/992, 1003-1005): open, c8 not read in July',
                  'Most of the 26 Nov read-out defects are BENCH channels (std_bench_channels 29 Nov): FEU 6 conn 7 even row, '
                  'FEU 7 conn 8 flip, 11 of the 13 dead-but-noisy pads, weak FEU 6 452/456 and FEU 7 261, shorts 209/211 and 236/238'],
    events=[
        ev('2026-06-25', 'bulked', 'Bulked at Saclay (Alex+Enzo), 12-13 N/cm, first board with evacuation line, misaligned wall',
           source=f'{RND} slide 10; {RC}'),
        ev('2026-06-30', 'other', 'Mylar window glued', source=RND),
        ev('2026-07-02', 'other', 'Connectors soldered', source=RND),
        ev('2026-07-08', 'hv_training', 'HV training with det1', source='Cosmic_Bench_DAQ_Control c017c8c'),
        ev('2026-07-09', 'cosmic_dream', 'First bench run, far slot (z 712), 10 h 430/600 + mesh scan: 90.3 % / 93.1 % any pad, still rising with mesh V',
           runs=['det2_long1', 'det2_hvscan1'], numbers=dict(eff=0.903, eff_any=0.931, mesh_V=430, drift_V=600),
           source=f'{QA}:433, 460; {EFF.format(2)}'),
        ev('2026-07-18', 'xray_fe55', 'Fe55 mesh scan on the banco bench (FEU 3, connectors 4-7), 420->365 V', runs=['det2_fe55scan1'],
           conflict='run_config says det2 = P2_OUT; chamber_history.py:13 says contradicted by the logbook; gain-map correlation r = 0.81 supports det2',
           source=f'{QA}:947'),
        ev('2026-07-22', 'defect_found', 'SPS P2_IN gives no signal (efficiency 0.03-0.05): drift HV contact', source=f'{CH}:22-25; {LOG}:181-235'),
        ev('2026-07-24', 'status_change', 'Removed from the beam, replaced by det4', source=f'{LOG}:242'),
        ev('2026-07-26', 'repair', 'HV contact repaired at CERN; back at P2_IN ~23:00', source=f'{LOG}:366; {CH}:28-29'),
        ev('2026-07-27', 'beam_test', 'SPS: 87-89 % at 450/750, 91 % at 450/900 (still rising); removed ~15:00',
           numbers=dict(eff=0.88), location='CERN SPS H4', source=f'{CH}:73-74; {LOG}:368-388; {FBS} slides 4-6'),
        ev('2026-07-28', 'defect_found', 'Leaky drift frame', source=f'{LOG}:459'),
        ev('2026-10-22', 'cosmic_vmm', 'VMM stand P2_MID (VMM 8-13), 410/710 then 430/730 from 26 Oct; runs 1-388',
           location='Saclay VMM stand', source=f'{STAND}:35; {CORR}'),
        ev('2026-11-19', 'cosmic_vmm', 'Stand: 13.1-13.8 % silent = 4.1 chamber + 7.2 threshold tail + 1.1 pads + small',
           numbers=dict(silent=0.138), source=f'{N19} sec. 10c; {VAUD}',
           links=[('audit', GH + VAUD), ('CERN page', SITE + 'unlisted/2026-11-29-det2-with-vmm-and-with-dream-where-the-missed-muons-go.html')]),
        ev('2026-11-23', 'status_change', 'Off the stand (det5 replaces it), onto the DREAM bench P1; test run 440/740',
           location='Saclay DREAM cosmic bench', source=f'{CORR}; {QA}:719; Cosmic_Bench_DAQ_Control d5ecfcd'),
        ev('2026-11-24', 'cosmic_dream', 'Alignment run 97.3 %, mesh scan 420->340 (64->97 %), drift scan 430->955 (96-97.8 %); 440 V is a hard cap (5-6 uA)',
           runs=['det2_initial2', 'det2_meshscan2', 'det2_driftscan2'], numbers=dict(mesh_V=430, drift_V=730),
           source=f'{QA}:719-771; {H2E} sec. 3'),
        ev('2026-11-25', 'cosmic_dream', 'Repositioned long run 430/730: 95.9 % live area (95.88 % after accidentals), 322 of 1280 pads outside the denominator',
           runs=['det2_long_repos'], numbers=dict(eff=0.959, eff_corr=0.9588, mesh_V=430, drift_V=730),
           source=f'cosmic_bench_analysis/HANDOFF_det2_20261127_evening.md sec. 1'),
        ev('2026-11-26', 'defect_found', 'Mesh trip at 01:07:36 (10 uA, sag to 110 V): ~10 MOhm resistive short; HV off 11:20',
           source=f'{QA}:805; {H2E}:18'),
        ev('2026-11-26', 'defect_found', 'Read-out defects found by hand: c9 top reversed, FEU 6 even 384-446 dead row, 13 dead-but-noisy pads, 8 shorted groups, 3 weak pads',
           details='29 Nov: std_census finds all of them automatically; std_bench_channels attributes most to the bench (see bench page).',
           source=f'{H2E} sec. 2'),
        ev('2026-11-26', 'note_published', 'CERN note: chasing det2\'s lost muons',
           links=[('note', SITE + '2026-11-26-chasing-det2s-lost-muons-a-cosmic-bench-efficiency-investigation.html')], source='cern-site'),
        ev('2026-11-27', 'analysis', 'Audit: no-hit loss = small-pillar shadow on a 3.0 mm lattice (not the 4 mm Gerber)',
           links=[('audit', GH + PIL)], source=PIL),
        ev('2026-11-27', 'analysis', 'Audit: drift gap 3.3-7 mm, 0.6 % water, amplification-gap rms ~6 um',
           links=[('audit', GH + DEF), ('CERN note', SITE + '2026-11-27-how-det2-is-bent-reading-a-detectors-shape-from-its-pulses.html')],
           source=DEF),
        ev('2026-11-29', 'analysis', 'Audit: det2 with VMM and with DREAM (silent muons accounted for)', links=[('audit', GH + VAUD)],
           source=VAUD),
    ])

# ----------------------------------------------------------------------------------------------- det3
DETS['det3'] = dict(
    id='det3', name='P2_3', aliases=dict(sps='P2_OUT', vmm_stand='P2_IN', dream_bench='P2_3'),
    bulk=dict(site='Saclay', date='2026-07-02', date_conflict='run_config description says 25-6-26 (probably a copy error)',
              people='Alex+Enzo', tension_N_per_cm='12 (~11)', mask='Saclay V1 (bulk sheet says Mask_M2_V2)',
              notes='Evacuation line; wall cured 2 x 10 min (half the UV lamps); 2 days at ~850 V in air with sparks. Finished 15 Jul.'),
    geometry=dict(pillar_lattice='not measured', drift_gap='not measured'),
    status=dict(as_of='2026-11-29', location='VMM cosmic stand, P2_IN', state='HV off', source=SWAP),
    known_issues=['drift HV contact (replaced for the beam)', 'noisy pad 510 (DREAM bench)',
                  'occasional mesh discharges at high drift field (SPS)'],
    events=[
        ev('2026-07-01', 'other', 'Bulk postponed one day (mesh came off the new frame)', source=RND),
        ev('2026-07-02', 'bulked', 'Bulked at Saclay (Alex+Enzo), ~12 N/cm, evacuation line', source=f'{RND} slide 10',
           conflict='run_config says 25-6-26'),
        ev('2026-07-15', 'other', 'Finished (window, connectors)', source=RND),
        ev('2026-07-16', 'cosmic_dream', 'Drift scan with det4, far slot: zero field 9.9 %, plateau 93 %; noisy pad 510',
           runs=['det3_driftscan1'], source=f'{QA}:521, 910; {EFF.format(3)}'),
        ev('2026-07-16', 'cosmic_dream', 'Initial run 420/820 (90.6 -> 81.0 % in 2 h), mesh scan 420->345',
           runs=['det3_initial1', 'det3_meshscan1'], source=f'{QA}:521-535'),
        ev('2026-07-16', 'defect_found', 'Chamber dies over ~4 h', conflict='gas / water front (autopsy 19 Jul) vs drift-electrode HV contact (feedback deck, roadmap)',
           source=f'{AUT}:44, 340-352; {FBS} slide 13'),
        ev('2026-07-17', 'cosmic_dream', '10 h final run 420/820: dead (3.5 %)', runs=['det3_final1'], numbers=dict(eff=0.035),
           source=f'{QA}:550'),
        ev('2026-07-18', 'xray_fe55', 'Fe55 mesh scan on the banco bench (FEU 4), 510->455 V', runs=['det3_fe55scan1'],
           conflict='chamber identity disputed (see det2 entry)', source=f'{QA}:955'),
        ev('2026-07-22', 'beam_test', 'SPS: P2_OUT for the whole test with a new drift HV contact: 95 % at 450/700, 97 % at drift >= 800; 18 ns',
           location='CERN SPS H4', numbers=dict(eff=0.95), source=f'{CH}:30; {FBS}'),
        ev('2026-07-27', 'defect_found', 'Occasional mesh discharges at high drift field (up to 0.47 uA)', source=f'{LOG}:443'),
        ev('2026-10-22', 'cosmic_vmm', 'VMM stand P2_IN (VMM 2-7), 410/710 then 420/720; c3/c5 top read linear', location='Saclay VMM stand',
           source=f'{STAND}:34; {CORR}; cosmic_vmm_analysis/README.md'),
        ev('2026-11-19', 'cosmic_vmm', 'Stand REF runs: 85.2 % found / 9.4 % silent', numbers=dict(found=0.852, silent=0.094),
           source=f'{N19} sec. 10c'),
    ])

# ----------------------------------------------------------------------------------------------- det4
DETS['det4'] = dict(
    id='det4', name='P2_4', aliases=dict(sps='P2_IN (24-26 Jul)', dream_bench='P2_4'),
    bulk=dict(site='Saclay', date='2026-07-09', date_conflict='7-15/7-16 run_configs and p2_qa_config say 8-7-26; RND says 8 Jul was the failed 5th board',
              people='Alex+Enzo', tension_N_per_cm='12', mask='Saclay V1 (bulk sheet says Mask_M2_V2)',
              notes='Paper accidentally glued on the back during frame gluing.'),
    geometry=dict(pillar_lattice='not measured', drift_gap='not measured'),
    status=dict(as_of='2026-11-29', location='unknown (not recorded after 26 Jul)', state='unknown', source='-'),
    known_issues=['leaky drift frame (SPS)', 'connector 4 caused overcurrent at SPS'],
    events=[
        ev('2026-07-09', 'bulked', 'Bulked at Saclay (Alex+Enzo), 12 N/cm', source=f'{RND}; run_config 7-20',
           conflict='8 or 9 Jul'),
        ev('2026-07-15', 'cosmic_dream', 'P1 long run 480/700: mesh current rises from 2.2 h, trip at 5.72 h; stale pedestals',
           runs=['det4_long1'], source=f'{QA}:476-498'),
        ev('2026-07-16', 'cosmic_dream', 'Drift scan (mesh 450) and initial run 430/830 at P1: no muon response (open drift-foil contact suspected)',
           runs=['det4_driftscan1', 'det4_initial1'], source=f'{QA}:597, 921; {EFF.format(4)} sec. 4'),
        ev('2026-07-20', 'cosmic_dream', 'Far slot, connectors 3-6, 8, 9, 10.4 h at 410/610: charging-up 74.7 -> 92.3 %',
           runs=['det4_long2'], numbers=dict(mesh_V=410, drift_V=610), source=f'{QA}:899; {EFF.format(4)}'),
        ev('2026-07-24', 'beam_test', 'SPS P2_IN; connector 4 overcurrent, disconnected (3 of 4 connectors read)', location='CERN SPS H4',
           source=f'{LOG}:242-243'),
        ev('2026-07-25', 'beam_test', 'SPS highstat_eff_1 at 450/700: 96 %', numbers=dict(eff=0.96), source=f'{CH}; {FBS}'),
        ev('2026-07-26', 'status_change', 'Out of the beam; leaky drift frame', source=f'{LOG}:366, 459'),
    ])

# ----------------------------------------------------------------------------------------------- det5
DETS['det5'] = dict(
    id='det5', name='P2_5', aliases=dict(sps='P2_IN (from 28 Jul)', vmm_stand='P2_MID (from run 389)', other='the CERN chamber'),
    bulk=dict(site='CERN', date='2026-07', date_approx=True, people='CERN workshop, ref 3717-A', mask='CERN P2_Mask2.gbr (0.5 mm on 2 mm, 4.87 %)',
              notes='CEA board and mesh. Exact date not recorded.'),
    geometry=dict(pillar_lattice='no periodic shadow above 3.3 sigma (stage 41 finds only triangular lattices)',
                  drift_gap='6.0-6.75 mm (stage 58; no gas hypothesis fits 4 mm)', amplification_gap='150 um design'),
    status=dict(as_of='2026-11-29', location='VMM cosmic stand, P2_MID', state='HV off', source=SWAP),
    known_issues=['drift gap 6.0-6.75 mm, not 4 mm', '~35 sparks/h on the DREAM bench at 420/820 (Sep)',
                  'Kapton on the c4 adaptation card (stand); blind VMM 11 ch 27/23, VMM 9 ch 0/35, VMM 11 ch 52',
                  'c8 top "flip" on the DREAM bench is the bench (FEU 7 conn 8), not det5'],
    events=[
        ev('2026-07-01', 'bulked', 'Bulked at CERN (ref 3717-A) on a CEA board and mesh', approx=True,
           conflict='day not recorded', source=f'{FBC} slide 2; {RC}'),
        ev('2026-07-27', 'status_change', 'SPS: in at P2_IN in the evening access; HV cable broke', source=f'{LOG}:388, 450'),
        ev('2026-07-28', 'repair', 'SPS: HV cable fixed (first HV ~10:00), drift frame modified for the old HV connection',
           source=f'{LOG}:456-459'),
        ev('2026-07-30', 'beam_test', 'SPS P2_IN (DREAM then VMM): 94 % at 450/750 (still rising); 27 ns at 440/890', approx=True,
           location='CERN SPS H4', numbers=dict(eff=0.94), source=f'{FBC} slides 4, 9'),
        ev('2026-09-08', 'cosmic_dream', 'DREAM bench P1 (z 246), connectors 1-8: alignment 420/670, mesh scan 420->350, drift scan 420->820',
           runs=['det5_initial1', 'det5_meshscan1', 'det5_driftscan1'], source=f'{QA}:613-694'),
        ev('2026-09-09', 'cosmic_dream', '12.3 h long run 420/820: 89 %, ~35 sparks/h', runs=['det5_long1'],
           numbers=dict(eff=0.89, mesh_V=420, drift_V=820), source=f'{QA}:651; {FBC} slides 6-7'),
        ev('2026-11-23', 'status_change', 'VMM stand P2_MID at 430/730; Kapton on the c4 adaptation card', location='Saclay VMM stand',
           source=f'{CORR}; {N19} sec. 10a-b'),
        ev('2026-11-24', 'status_change', 'Read-out swap (VMM 14-19); Kapton redone on card H8', source=SWAP),
        ev('2026-11-23', 'cosmic_vmm', 'Stand: 17.0-17.3 % silent', numbers=dict(silent=0.172), source=f'{N19} sec. 10c'),
        ev('2026-11-28', 'analysis', 'Drift gap 6.0-6.75 mm (stage 58); ~1.5 % water in September', source=f'{DEF} sec. 20'),
    ])

BENCH = dict(
    id='dream_bench', name='DREAM cosmic bench (Saclay)',
    description='M3 telescope (4 planes) + 2 slots (P1 z~232, far slot z~702) read by DREAM FEUs; P2 chambers read by '
                'two FEUs = 8 of their 10 connectors per run.',
    events=[
        ev('2026-07-19', 'other', 'FEU 6 DREAM conn 7 even pins and FEU 7 conn 8 order healthy (det1_long5, det4_long2)',
           source='std_bench_channels.py 2026-11-29'),
        ev('2026-09-08', 'defect_found', 'FEU 6 DREAM conn 7: every even channel 384-446 dead (det5 c4 bot; det2 c5 bot in Nov)',
           details='Broke between 19 Jul and 8 Sep. Was booked as a det2 connector-5 pin row on 26 Nov.',
           source='std_bench_channels.py 2026-11-29'),
        ev('2026-09-08', 'defect_found', 'FEU 7 DREAM conn 8 read in linear order (det5 "c8 top", det2 "c9 top")',
           details='Declared order OK in all four July runs; flipped on every run since 8 Sep: a ribbon / adapter, not a chamber.',
           source='std_bench_channels.py 2026-11-29'),
    ])


def main():
    force = '--force' in sys.argv
    os.makedirs(os.path.join(DB, 'detectors'), exist_ok=True)
    for k, d in DETS.items():
        p = os.path.join(DB, 'detectors', f'{k}.json')
        if os.path.exists(p) and not force:
            print('exists, skipped:', p)
            continue
        d['events'] = sorted(d['events'], key=lambda e: e['date'])
        with open(p, 'w') as f:
            json.dump(d, f, indent=1, ensure_ascii=False)
            f.write('\n')
        print('wrote', p, len(d['events']), 'events')
    for name, obj in (('shared_events.json', dict(events=sorted(SHARED, key=lambda e: e['date']))),
                      ('bench/dream_bench.json', BENCH)):
        p = os.path.join(DB, name)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        if os.path.exists(p) and not force:
            print('exists, skipped:', p)
            continue
        with open(p, 'w') as f:
            json.dump(obj, f, indent=1, ensure_ascii=False)
            f.write('\n')
        print('wrote', p)


if __name__ == '__main__':
    main()
