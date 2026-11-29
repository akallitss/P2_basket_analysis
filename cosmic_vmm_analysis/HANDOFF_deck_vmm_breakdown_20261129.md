# Handoff — weekly deck "VMM Cosmic Stand: Where the Missing Muons Go" (2 Dec 2026 meeting), built 29 Nov

Pedagogical, test-by-test presentation of the det2 VMM-vs-DREAM audit for the weekly meeting of Wed 2 Dec 2026,
oriented on the VMM stand. Numbers come from `AUDIT_det2_vmm_missed_muons_20261129.md` (pedestals measured 29 Nov,
x = 0.140) and stage 60 (`cosmic_bench_analysis/STUDY_vmm_efficiency_outlook_20261129.md`). No new analysis numbers
were produced beyond simple re-plots; nothing was changed on the stand, the bench or the DAQ.

## Where things are

| what | where |
|---|---|
| deck (final, user-approved) | `/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings/P2_VMM_Stand_Missed_Muons_2026-12-02.pptx` (+ `.pdf`, LibreOffice export) |
| figures + `deck_numbers.json` | same folder, `.build_P2_VMM_Stand_Breakdown/figs/` |
| figure script | `cosmic_vmm_analysis/note/deck_vmm_breakdown_figs.py OUTDIR` (repo `.venv` python; reads the audit products in `~/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_stand_audit_20261129/`, the stage-41 lattice and stage-49 pads of `det2_long_repos`, imports `det2_audit_breakdown.Dream`) |
| deck script | `cosmic_vmm_analysis/note/deck_vmm_breakdown.py BUILD_PY TEMPLATE_PPTX FIGDIR OUT_PPTX` (python-pptx 1.0.x; not in the repo `.venv`: `python -m venv X && X/bin/pip install python-pptx`) |
| template / helpers | `WeeklyMeetings/P2_Detector_Performance_Gain_2026-11-20.pptx` (title, section divider and "Back Up" divider kept, all else dropped); drawing helpers taken verbatim from `WeeklyMeetings/.build_P2_Detector_Performance/build.py` |
| companion deck (other session) | `WeeklyMeetings/P2_det2_Efficiency_Understood_2026-12-02.pptx`: the DREAM-bench side of det2 (pillars, gap, drift field). Overlaps this deck on pillars / gap / angle: merge or trim before the meeting if both are shown |

Rebuild:
```
W=/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings
BD=$W/.build_P2_VMM_Stand_Breakdown
.venv/bin/python cosmic_vmm_analysis/note/deck_vmm_breakdown_figs.py $BD/figs            # ~1 min
<pptx-venv>/bin/python cosmic_vmm_analysis/note/deck_vmm_breakdown.py $W/.build_P2_Detector_Performance/build.py \
    $W/P2_Detector_Performance_Gain_2026-11-20.pptx $BD/figs $W/P2_VMM_Stand_Missed_Muons_2026-12-02.pptx
```

## Content (23 main + 4 backup)

1. Title. 2. Where we left it on 20 Nov (86.2 / 95.9 / 13.8 %). 3. The idea: one chamber, two read-outs.
4. Test 1 spectrum with the two thresholds. 5. Test 2 threshold measured 29 Nov: loss-vs-threshold curve (one
chamber-wide threshold: 9.3 % at 0.14; per-channel model gives 10.3, said in the notes).
6. Every setting we tried on the same curve (per-channel prediction curve; global scan K >= 0 single points, K -4 ... -12
pooled 13.3 % with 21-71 of 384 pads masked; REF star 12.3 % with 4 masked; gain 3/6 and gain 9 weekend points).
7. Test 3 pillar cell maps (3 mm lattice, DREAM vs VMM threshold). 8. Test 4 gap / gain maps + bars.
9. Test 5 threshold scan vs prediction. 10. Test 6 pad maps (6 VMM channels red, 6 chamber pads white).
11. Test 7 angle. 12-17. Test 8 electronics chain, one slide per test with step indicator 1-6 (dead time, read-out with
scintillator singles + logic sketch, time window, wrong time stamp, HV spikes, read-out frame phase).
18. Test 8 all together (cards, 0.7 point). 19. Test 9 det5. 20. Breakdown waterfall 100 -> 86.2.
21. Table: each term and how we know it. 22. The 1.6 points left over. 23. Outlook (stage 60 ladder). 24. Summary.
Backups: survival curves stand vs DREAM, pedestal measurement, silent share per configuration, side findings.

## Style decisions the user asked for (keep them in later versions)

- Simple, one-variable plots; surface maps only for spatial effects; one message per slide, with a "question / how we
  test it / result" structure for test slides.
- No filled coloured boxes on the intro slides (2, 3): plain numbers, outlined boxes, plain bold conclusion line.
  The pink takeaway bar is kept on the test slides.
- Electronics chain: one slide per test, then the card recap.
- Global-scan points below the noise onset: pooled, with the masked-pad cost written on the plot.

## Caveats to keep in mind when presenting

- The global-scan thresholds on slide 6 are REF thresholds shifted by (K + 12) x 0.8 mV (no trims existed then):
  indicative x positions. Silent shares there are on clean pads (no masked/dead/blind pad within the probe radius).
- Slide 5 (chamber-wide threshold) and slide 6 / breakdown (each channel's own threshold) differ by ~1 point at 0.14.
- Day-to-day state of det2 (2-2.5 points between 24 and 25 Nov on the bench) is larger than the 1.6 unattributed.

## Open / possible next steps

- If the audit is re-run (new DREAM run of det2, HV-channel swap, chip-10 repair), re-run the figure script and the deck
  script: every number on the slides is read from `breakdown/results.json`, `results_det5.json`, the stage-59 tables and
  `deck_numbers.json`, except the stage-60 ladder (hard-coded in `f12_roadmap`) and the masked-pad counts of slide 6
  (`LIVE_MID`, from `vmm_stand_audit_20261129/wk2/summary.txt` result 5).
- Possibly merge with the companion DREAM deck for the meeting.
