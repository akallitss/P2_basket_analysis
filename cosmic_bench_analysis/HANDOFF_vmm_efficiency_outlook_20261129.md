# Handoff — VMM efficiency outlook for P2 (stage 60), 29 Nov 2026

Read `STUDY_vmm_efficiency_outlook_20261129.md` (same folder) first: question, answer, every number, the model and its
checks. This file is where things are, how to re-run, what is decided and what is open. Rules: repo `CLAUDE.md` section 11.

## 0. The question and the answer in five lines

Alexandra (29 Nov): what efficiency should we expect from a P2 chamber read by the VMM, and what avenues raise it (drift gap
vs time resolution, small-pillar diameter / pitch vs mesh attachment, mesh voltage and planarity, VMM settings, anything else)?

- det2 on the VMM stand today: **86.2 %** (13.8 % silent = chamber 4.1 + VMM threshold on the chamber's low tail 6.2 + pads 1.1
  + dead time / window 0.7 + **1.6 not attributed**; measured pedestals, threshold at 0.140 of the median signal).
- **Possible steps only** (user: mesh cannot go above 430 V; thresholds are at the noise baseline): fix six bad VMM channels +
  wider window -> 87.5 % (P2 electrons 88.7); new board with 0.5 mm pillars on the 4.11 mm hex pattern -> 92.7-93.8 %
  (P2 93.1-93.9); drift gap 6 mm -> 94.3-94.6 % (P2 94.5-94.7), time spread 22 -> 30 ns. Ceiling ~95 %.
- The VMM is not the main limit: on the new board +10 V or 25 % lower thresholds would add only 0.1-0.3 point each.

## 1. State

| what | where | state |
|---|---|---|
| write-up | `cosmic_bench_analysis/STUDY_vmm_efficiency_outlook_20261129.md` | final (all numbers at threshold 0.140) |
| study script | `cosmic_bench_analysis/60_vmm_design_study.py` | on main; `--fast` (8 min), full (22 min), `--roadmap-only` (5 min) |
| charge model | `cosmic_bench_analysis/p2_charge_mc.py` | on main; hex or square lattice |
| page generator | `cosmic_vmm_analysis/note/vmm_outlook_page.py RESULTS_DIR OUT_HTML` | on main; reuses the helpers of `det2_vmm_audit_page.py` |
| outputs | `~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_design_20261129/` | `results.json`, `summary.txt`, `summary_roadmap.txt`, `params_part.json`, `params_tail.json` |
| CERN page (PUBLIC) | `cern-site/notes/2026-11-29-p2-with-the-vmm-what-efficiency-to-expect-and-what-would-raise-it.html` | deployed and pushed |
| stage catalogue | `cosmic_bench_analysis/STAGES.md` (stage 60 row) | |

The fit parameters are NOT re-fitted by the script: `params_*.json` come from a Nelder-Mead fit run by hand on 29 Nov (the
fit code is in `p2_charge_mc.py` + the cell table `cell_table()` of stage 60; recipe in section 3). Nothing was changed on the
stand, the bench or the DAQ; no runs were taken.

## 2. Inputs the study depends on (re-run stage 60 if any of them changes)

- `vmm_stand_audit_20261129/breakdown/mid_muons.pkl` + `results.json` (per-muon stand thresholds zT, the audit's data
  prediction). Re-built by `cosmic_vmm_analysis/det2_audit_breakdown.py`; **another session re-ran it at 16:44 on 29 Nov with
  the measured pedestals** (`pedestal/pedestal_direct.csv`). Stage 60 reads `STAND_PRED` from that `results.json` but the
  VMM-side terms (`VMM_TERMS`: pads 1.1, dead 0.12, chain 0.11, window 0.5, unattributed 1.6) and `X_VMM = 0.140` are
  constants at the top of the script: update them by hand if the audit budget changes.
- `vmm_stand_audit_20261129/dream_emu/` (stage 59 tables: `tracks_long.pkl`, `tracks_scan.pkl`, `tracks_align.pkl`).
- det5 bench table `vmm_stand_audit_20261129/det5/dream_det5_c345_clean.pkl` (validation only).
- P2 angles: `p2_kinematics/reference/incidence_events_B85_baseline.csv` (weighted; CLAUDE.md section 10).
- Pillar constraints (user, 29 Nov): pillars >= 0.5 mm drawn (+0.05 mm lamination growth); V3B_final test mask
  `Detector_Drawings/Version_Sept26/Insulation_masks/V3B_final/` (zone_report.csv): c1-2 square 2.0 (CERN), c3-4 hex 3.47,
  c5-6 hex 5.93, c7-8 hex 4.91, c9-10 hex 4.11 mm; **mesh detached on c5-6 and c7-8** -> feasible pitch <= 4.11 mm.
- Operating constraints (user, 29 Nov): mesh at 430 V is the maximum; VMM thresholds are at the noise baseline.

## 3. Re-running

```
PY=~/Documents/PostDocSaclay/P2_basket_analysis/.venv/bin/python
cd ~/Documents/PostDocSaclay/P2_basket_analysis/cosmic_bench_analysis
$PY 60_vmm_design_study.py                 # full: validation, det5, all design scans, roadmap -> results.json, summary.txt
$PY 60_vmm_design_study.py --roadmap-only  # only the roadmap (keeps the rest of results.json)
$PY ../cosmic_vmm_analysis/note/vmm_outlook_page.py ~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_design_20261129 \
    ~/Documents/PostDocSaclay/cern-site/notes/2026-11-29-p2-with-the-vmm-what-efficiency-to-expect-and-what-would-raise-it.html
# cern-site: python3 scripts/build_hub.py; commit only the note + notes/index.html + notes/notes.json (+ unlisted/index.html);
# deploy only those files (other sessions work in cern-site too):
#   rsync -rltzR --chmod=Du=rwx,Dgo=rx,Fu=rw,Fgo=r ./notes/<note>.html ./notes/index.html ./notes/notes.json lxplus:/eos/user/a/akallits/Post_Doc_Saclay/MyWebsite/
```
Re-fitting the model (only if the det2 bench data or the model change): build the cell table of `det2_long_repos`
(`fit_sample` + `cell_table`, thresholds x = 0.026 / 0.06 / 0.11 / 0.2 / 0.3, 5 pillar-distance x 5 angle bins), simulate
with `p2_charge_mc.simulate` (2 replicas per track, fixed seed), chi2 = binomial on the losses + medians (sigma 0.03), minimise
with Nelder-Mead over r_off, s_p, theta, s_smear, f0, soft_a, soft_lam, nc and f_x (f_tail or f_part); ~15 min per variant.
The 29 Nov fit scripts were in the job scratch (`fit2.py`), not committed; the description above is enough to redo it.

## 4. Decisions taken in this session (do not re-open without new information)

- Design pillar pattern = **0.5 mm on the 4.11 mm hexagonal lattice** (sparsest that held on V3B_final). Denser patterns lose
  0.3-0.5 (3.47 mm) to 1.6-3.3 points (CERN 2 mm square); the detached sparser ones would only have added 0.2-0.5.
- Mesh voltage and VMM threshold are **not** levers (user). They are shown on the page only as hatched "for reference" rows.
- P2 numbers use the weighted kinematics sample (median 13 deg), radial at a random orientation to the lattice (orientation
  changes the loss by < 0.05 point).
- Two model variants (`part`, `tail`) and two pillar-scaling rules (`const` dead ring width, `prop` dead radius ~ diameter)
  are carried everywhere; quote ranges, not one variant.
- The page is **public** (user's choice); internal audit pages are linked as login-only.

## 5. Open points, in order (what, why, how)

1. **Drift field on the stand** — the only operating-point knob left (bench: 830 V on the drift electrode = 0.9-1.8 points
   at a VMM-like threshold, stage-60 `part_a.scans`). One REF run at 430/830 V on the stand with a chamber at P2_MID/OUT;
   compare the silent share with the REF runs at 430/730 (funnel classes, `det2_audit_ntuple.py` tables).
2. **The 1.6 points not attributed at P2_MID** (det5 there: +2.6) — a common position / iseg HV / chip / day excess. Swap a
   chamber between P2_MID and P2_OUT or move P2_MID to another HV channel (VMM audit handoff has the stand bookkeeping).
3. **Pillar-scaling rule** — decides the spread of every pillar number (0.5-1 point at 4.4 mm). Microscope on a det1-det4 board
   (real diameter on the 3 mm lattice; the model assumes the drawn 0.8 mm + 0.05), or the V3B_final board bulked on a chamber on
   the cosmic bench: stage 41 per zone gives the dead radius per pattern; Fe55 maps per zone give the mesh flatness at 3.47 / 4.11.
4. **Does 4.11 mm hold over a full board?** Only one V3B zone was tested; the whole design rests on it.
5. **The 2 % "no signal at all" bench floor** — caps the ceiling. Check those bench tracks (M3 quality, time, position, second
   particles) in `tracks_long.pkl` (`a_any < 28`, `d_sp > 1.25`); if it is the reference, the ceiling rises by 1-2 points.
6. **Day-to-day state** (det2: 2 points between 24 and 25 Nov at identical voltages): hygrometer / long flush test.
7. **Gap choice** — 6 mm costs 8 ns of time spread (22 -> 30 ns at 13 deg). The time-resolution requirement of P2 was not
   given (user: show curves); a requirement would fix the gap between 5 and 6 mm.
8. Not included anywhere: the +15 % ionisation of the 119 MeV signal electrons (+0.2-0.6 on the new board), background
   electrons (broad angles), the big-pillar layout of a new board (kept at det2's 0.5 point).

## 6. Traps met

- The audit breakdown can change under you (another session re-ran it with new pedestals mid-session): the det2 calibration
  offset moved from +0.9-1.4 to a different value and every design moved with it. Check the mtime of
  `breakdown/mid_muons.pkl` against `vmm_design_20261129/results.json` before quoting numbers.
- The model's far-from-pillar spectrum is a little narrower than the data between 20 and 50 % of the median; the calibration
  offset absorbs it. Do not quote absolute model losses without the offset.
- det5 is the CERN **square** 2 mm grid, not hexagonal.
- `pkill -f <script>` from a Bash call also kills the calling shell (pattern matches its own command line): use `pgrep` + kill PID.
- cern-site has concurrent sessions: never `git add -A` there and never run the full `scripts/deploy.sh` without checking
  `git status` (it rsyncs uncommitted work of other sessions).
