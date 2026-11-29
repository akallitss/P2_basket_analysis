# Handoff — det2 VMM-against-DREAM audit (night 28 → 29 Nov 2026)

Read `AUDIT_det2_vmm_missed_muons_20261129.md` first (same folder): question, answer, numbers, limits. This file is
only where things are and how to continue. Rules distilled from it: repo `CLAUDE.md` section 8.

## 0. State

| what | where | state |
|---|---|---|
| audit | `cosmic_vmm_analysis/AUDIT_det2_vmm_missed_muons_20261129.md` | written 29 Nov |
| code | `cosmic_vmm_analysis/det2_audit_*.py`, `note/det2_vmm_audit_page.py`, `note/det2_audit_section.py`, `cosmic_bench_analysis/59_vmm_threshold_emulation.py` | on `main` |
| local products | `~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/` | `breakdown/summary.txt` is the entry point |
| EOS products | `…/vmm_cosmic_run_oct26/analysis_lxplus/weekend_20261119/analysis/det2_audit/` (ntuple, calib, shift, scint), `…/wk2_det2_audit/`, `…/night_20261123/analysis/det2_audit/` | |
| lxplus submit dirs | `~/det2_audit/` (ntuple, shift, scint, det5), `~/wk2_det2_audit/`, `~/det2_audit_calib/` | logs in `logs/` |
| CERN page | `cern-site/notes/unlisted/2026-11-29-det2-with-vmm-and-with-dream-where-the-missed-muons-go.html` (from `note/det2_vmm_audit_page.py`) | unlisted (SSO), deployed 29 Nov (cern-site ae524ee) |
| CERN note | section 11 + correction callouts in `notes/unlisted/2026-11-19-where-do-the-missed-muons-go-…html` | `det2audit:*` markers, re-running the inserter reproduces the file; deployed 29 Nov (a0fc33c) |

The wrong-time search (`shift/`) is complete (58 of 58 runs: 186 hits for 165 expected, < 0.05 points); the breakdown and
figures were re-made with it and nothing in the budget moved.

Nothing was changed on the stand, the bench or the DAQ PCs; no HV, no runs. det2 is on the DREAM bench, det5 at P2_MID.

## 1. Re-running

```
# per-muon tables of new runs (lxplus, one job per run; edit runs.txt)
cd ~/det2_audit && condor_submit det2_ntuple.sub            # det2_audit_ntuple_job.sh, weekend area
# local: sync and rebuild everything
D=~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129
rsync -a lxplus:<W>/analysis/det2_audit/ntuple/ $D/ntuple/
PY=~/Documents/PostDocSaclay/P2_basket_analysis/.venv/bin/python
$PY cosmic_bench_analysis/59_vmm_threshold_emulation.py      # DREAM tables (45 s), copies to $D/dream_emu
$PY cosmic_vmm_analysis/det2_audit_breakdown.py              # $D/breakdown/summary.txt, results.json
$PY cosmic_vmm_analysis/det2_audit_det5_control.py           # summary_det5.txt, results_det5.json
$PY cosmic_vmm_analysis/det2_audit_figures.py                # fig_*.png
$PY cosmic_vmm_analysis/note/det2_vmm_audit_page.py $D/breakdown <cern-site>/notes/unlisted/2026-11-29-det2-with-vmm-…html
$PY cosmic_vmm_analysis/note/det2_audit_section.py $D/breakdown --note <cern-site>/notes/unlisted/2026-11-19-where-…html
# then in cern-site: make hub; git commit; scripts/deploy.sh; git push
```
The calibration (`det2_audit_calib_*.py`) and the threshold-scan tables (`det2_audit_wk2_*.py`) run on lxplus; their
`summary.txt` (in `$D/calib`, `$D/wk2`) say how. `det2_audit_breakdown.py` takes `calib/x_channels.csv`,
`calib/thr_cfg.csv`, `calib/chunks.json`, `wk2/class_table_K.csv`, `hv/`, `shift/`, `scint/`, `det5/` as they are.

## 2. Open points, in order

1. **pdo pedestal of VMM 8-13** (and of any chip whose threshold is to be quoted in units of the signal): 10-minute
   pulser run with neighbour read-out, test pulse on every third channel (as `trim_work/out/pulsercheck` of 16 Nov
   for chips 2-3). No HV. It moves the "not attributed" term by 1 point per 3 ADC and is the dominant systematic.
2. **Reference state of det2**: the next DREAM run at 430 / 730 V tells whether 24 Nov (loss at the VMM threshold
   8.8 %) or 25 Nov (11.3 %) is the usual state; a hygrometer reading with it.
3. **VMM 10 ch 29, 43, 59, 60, 62 and 11:48**: hybrid H5 / its adaptation card (followed the electronics to det5).
4. **P2_IN chip 6 (and 5, 7): silent share depends on the phase in the 92 µs frame** (7.8-12.8 % over the frame):
   look at the hit rate of those chips against the frame phase and at the read-out order.
5. det1 / det3 are not compared quantitatively (their DREAM runs are from July at other voltages); stage 59 runs on
   any run key with a stage-43 table (`det1_long5` done).
6. The 20 Nov deck and section 9 of the stand note still carry the old numbers; the note has correction callouts
   (sections 6, 8) and the new section 11.

## 3. Traps met tonight

- Fitting scale + pedestal + missing fraction to raw VMM and DREAM spectra gave "12 % of the muons missing at all pulse
  heights". It was the different illumination of a non-uniform gain map and the pedestal. Pad-normalised units only.
- The per-chunk "live" test (≥ 1 hit) keeps dead-but-noisy channels in the denominator: they show as pads with
  40-60 % silent, which is how the six bad channels were found.
- `condor_q` without the user name sometimes prints no "Total for akallits" line although jobs are running; check
  outputs, not the queue. 16 of 58 jobs died once on an EOS "No such file" for an existing script: resubmit.
- The stage-34 `sd` raster has one-pixel holes along pad gaps (4.8 % of good tracks left out, no number moves by more
  than 0.05 point); stage 59 adds `sd_pad`.
