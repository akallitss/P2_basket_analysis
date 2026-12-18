# Handoff — weekly deck "The VMM Cosmic Stand: Calibration and Efficiency Limits" (16 Dec 2026)

Session of 14-16 Dec. Teaching deck: how the VMM thresholds are calibrated (REF recipe), where the threshold sits on a
muon, and what limits the efficiency. 44 slides. Nothing was changed on the stand, the chips or the DAQ boxes.

> **18 Dec: slide 2 is now "Where We Stand"** (plain text, no boxes, one column: calibration, efficiency of det2, electronics knobs,
> bottom line). **"The 0.14 in Numbers" moved from the backup to slide 5**, right after the muon pulse: 34 main slides, every main slide
> after 4 is one number higher than in the 17 Dec list below. Slide 5 uses the wall, the pedestal and 1.2 ADC/mV before part 3 explains
> them. The CERN site page still shows the 17 Dec version (re-export needed). The low-gain noise scan is still not in the deck.
>
> **17 Dec revision: 48 slides, 33 main + backup. Sections 1-5 below describe the 16 Dec version and use its slide numbers.**
> Current order:
> - 11 why the whole chip is lifted first (11 mV needed + 14 mV spare = 25 mV = 31 sdt counts); 12 the recipe, same rules and own numbers
>   per chip; 13 the three-channel example; 14 read again; 15 all chips; 16 one sdt moves all 64 (the hand-drawn 12 mV noise zone is gone).
> - 17-22 noise scan; 22 = what 20 mV means (5.3 sigma above the baseline, the scan is only a measurement, the level stays at 20 mV).
> - 23 step 4 on VMM 8 (ch 26: 376 -> 25 hits/s with 2 trim steps); 24 all chips before / after raising, and the masking rule (trim 0 and still
>   above 50 hits/s, which never happened, or bursting: 5 channels); 25 check at the working voltage (7.6 kHz at 200 V, 9.8 kHz at 420-430 V).
> - 27-30 one number, 21 ADC above zero: ch 40 (70 - 49); how the 49 is measured (test pulser + neighbour read-out); all of det2 (64 - 44, and
>   17 mV x 1.2 measured); the muon spectrum (148 ADC), 0.14.
> - 32 where det2's missing muons go; 33 how far can we go. Everything else is in the backup (35-48).
>
> Corrections: chips sit 12-21 mV above the baseline (not 15-21), VMM 6 28; avalanche gain 1.7x between the lowest and highest group (not 1.3x).
> The v3/v1 result is in the backup slides 42 and 44. Still to add: the preliminary low-gain noise scan (backup 43 and 44). Not tested: the
> click animations in PowerPoint.

## 1. Start here: the deck is NOT up to date on two results

Both came in on 15 Dec from the DAQ session, after the slides were written. Source: DAQ project memory
`status-calibration-check-20261201.md`; box `vmm-DAQ-daplxa`, `/local/p2/data/analysis_v3test_20261214/analysis/`.
I copied the numbers from that record and did not re-check them.

**v3 against v1** (runs 466-494, 14 V1 + 15 V3 runs, 14 Dec 11:46 - 15 Dec 11:47):

| | P2_IN | P2_MID | P2_OUT |
|---|---|---|---|
| silent V1 / V3 [%] (+-0.4-0.6) | 10.4 / 10.4 | 16.9 / 16.5 | 44.1 / 45.1 |
| found V1 / V3 [%] | 81.8 / 83.2 | 72.8 / 76.2 | 49.8 / 50.4 |
| data per run | | ~12 GB / 0.45 GB | |

Reading: the new calibration does not change the silent share; it removes the noise (25x less data).

**Low-gain noise scans** (15 Dec, HV off, cables plugged), PRELIMINARY two-point sigma: gain 1 ~0.7 mV (~0.7 fC),
gain 0.5 ~0.44 mV (~0.9 fC), gain 4.5 ~3.0 mV (~0.67 fC). The noise follows the gain, so it enters at the input, and gain 1
gives no lower threshold in fC. 785 (gain 1) and 1034 (gain 0.5) of 1140 channels never reached 1 kHz, cause not tested.

Slides to edit in `note/deck_vmm_calib_summary.py`:

| slide | now | should say |
|---|---|---|
| 23 Step 5 | "result to be added" (red) | silent unchanged, 25x less data |
| 36 Every Knob | Re-calibration: "running" | "no gain" in silent muons, far less noise |
| 38 Have We Reached the Limit? | noise origin open | gain 1 gives no lower threshold (preliminary); unplugged test still open |
| 39 Open Points | 1: unplugged + lowest gain; 2: v3/v1 result | 1: only the unplugged cable is left; 2: done. Add the two problems of section 2 |

## 2. Open points

1. **P2_OUT (det1) lost ~45 % of the muons in this test, 8.5 % on 19-22 Nov**, with both files. Chips 16 and 18 are worst
   (~60 %), 14 is ~10 %. Hardware: seating of H7-H9, gas, HV cables. Not explained.
2. **P2_MID (det2) silent rose from ~12 % to ~20 % during the 24 h**, both files, P2_IN flat. Not explained.
3. **Chamber on each chip.** On 14 Dec the user said, from the pedestals, that the electronics are plugged to a different
   detector. The run metadata say IN det3 (VMM 2-7), MID det2 (8-13); OUT det1 (14-19) is from earlier notes. Not settled.
   It affects the labels of slides 19 and 22 (`figs2.py`), and may matter for points 1 and 2. Ask the user.
4. **v3_hvm as the default file**: proposed, not done. The GUI was still on v1_hvm on 15 Dec. User's decision.
5. Noise scan with the detector cable unplugged, at gain 4.5 (needs someone in the lab): chip + cable, or chamber / pickup?
6. The 1.6 points of det2's loss not attributed; a DREAM run of det2 in the same week as a stand run.
7. Animations were only checked in the PDF, never in PowerPoint.

State of the stand, 15 Dec: the test ended normally at 11:50, then the low-gain scans; HV and LV left off.

## 3. Files

| what | where |
|---|---|
| deck | `/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings/P2_VMM_Stand_Calibration_and_Limits_2026-12-16.pptx` + `.pdf` |
| rebuild | `note/build_deck_vmm_calib.sh` (`--figs` to redo the figures). **Overwrites the pptx**, hand edits included |
| slides | `note/deck_vmm_calib_summary.py` (python-pptx: `~/miniconda3/bin/python`) |
| figures | `note/deck_vmm_calib_summary_figs{,2,3,4}.py` (repo `.venv`); output and `*_numbers.json` in `WeeklyMeetings/.build_P2_VMM_Calibration_Summary/figs/` |
| calibration inputs | `~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/vmm_calibration_20261113_maps/`: `old_box/` (13 Nov maps, v1), `new_box/` (14 Dec scan, v3); read-only copies of `~/trim_work/out/` on the DAQ boxes |
| November level scan | `.../Analysis/det2/vmm_stand_audit_20261129/wk2/configs_wk2.json` |

figs: noise cartoon, S/N, gain, drift, gate. figs2: DREAM pulse, maps, spread of all chips, VMM 14 scan, sigma per chip.
figs3: mV/ADC rulers, sigma of one channel, three-channel equalise, 64 sigmas. figs4: sdt and trim to mV, 20 mV level,
histograms, one sdt for 64 channels, straight-line sigma, spectrum wall.

## 4. The story of the deck (keep it when editing)

1. **How a channel fires** (4-6): comparator; threshold [mV] = 20 + 0.79 x sdt - 1.15 x trim (VMM 8, measured).
2. **REF calibration** (8-25): map -> level -> equalise -> read again and correct -> noise scan -> raise the loud ones -> check.
3. **Threshold on a muon** (27-29): wall in the spectrum -> mV against ADC -> 21.1 / 148 ADC = 0.14.
4. **Limits** (31-39). Backup 41-44.

Facts behind the questions that came up:
- **sdt is the chip threshold number, not a standard deviation.** The width of the 64 distances is called "spread".
- **20 mV**: November scan of VMM 8, channels above 50 hits/s at sdt 229 / 225 / 221 / 217 / 215 / 213 = 0 / 2 / 3 / 9 / 12 / 18.
  The next step needed more than 20 masks, so it stopped at 213 = 189 mV; median baseline 169 mV. Other chips 12-21 mV, VMM 6 28;
  on 7 chips (2, 4, 5, 6, 7, 9, 14) the scan ended at K = -18 before the 20-mask limit (VMM 6: 2 masks).
  The files are called "Km18", but VMM 8 was held at its K = -16 value.
- **Second pass**: the real trim step is 0.84-1.31 mV by channel, 1.15 is assumed. Spread 3.8 -> 2.1 -> 1.0 mV (VMM 8).
- **Sigma**: R = f0 exp(-d^2 / 2 sigma^2); VMM 8 ch 14: 3.8 mV; chip medians 2.4-4.1 mV. It assumes noise centred on the monitor
  baseline, which fails on some channels (very small sigma).
- **Lower threshold was tried**: each channel at its own 50 hits/s, ~3 mV lower on det2: silent 13.8 -> 12.6 % (+-0.8). Do not
  write "the threshold cannot go lower".
- REF is equal distance plus raised loud channels. "Every channel at 50 hits/s" is the target50 variant (backup 41).

Approximations to know: slide 27 spectra are read back from the audit figure (~1 ADC; the full spectra are not on this machine);
the 6 mV shift of slide 14 is computed (its hand-drawn 12 mV
"noise zone" was removed on 17 Dec: with each channel's own noise curve, 6 mV lower gives 35 noisy channels before and 31 after
equalising, not 19 and 0); slide 28 slope 1.2 ADC/mV is from configuration medians, 1.11 channel by channel.

## 5. How the user wants these slides

- One idea per slide, plain words, real data, all 64 channels when possible; a cartoon only if it is labelled.
- Say where every number comes from and how it was decided. Each slide leads to the next; slides on one topic stay together.
- No redundant slides. Formulas written out and worked on a real channel.
- Read-only on the DAQ boxes unless asked. The user interrupted a listing of EOS through lxplus: ask before using it.
