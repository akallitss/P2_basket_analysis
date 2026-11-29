# HANDOFF — pedagogical det2 efficiency deck for the P2 weekly meeting (29 Nov 2026)

Start here if the deck "det2 Efficiency: Where the Muons Go, How to Get Them Back" needs changes.

## What exists

| What | Where |
|---|---|
| Deck (37 slides: 30 main, 7 backup) | `/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings/P2_det2_Efficiency_Understood_2026-12-02.pptx` (+ `.pdf`) |
| Working build folder | same folder, `.build_det2_efficiency_pedagogical/` (`make_figs.py`, `build_deck.py`, `figs/`) |
| Version-controlled copies of the two scripts | `cosmic_bench_analysis/note/deck_det2_efficiency_figs.py` (= `make_figs.py`), `note/deck_det2_efficiency.py` (= `build_deck.py`) |
| Template | `P2_Detector_Performance_Gain_2026-11-20.pptx` (IRFU template; title slide, section divider and Back Up divider are reused) |
| Drawing helpers | imported at run time from `.build_P2_Detector_Performance/build.py` (same look as the 18/20 Nov decks) |

The title slide says **Wednesday, 2 December 2026** (a guess for the next weekly meeting). It is one `settext(...)` line in `build_deck.py`.

A second deck for the same date was made in a parallel session: `P2_VMM_Stand_Missed_Muons_2026-12-02.pptx`
(scripts `cosmic_vmm_analysis/note/deck_vmm_breakdown*.py`). It goes deeper into the VMM stand. Slides 22-23 of this
deck (the 13.8 % stand budget, "who the VMM loses") cover the same ground in a simpler way. Decide whether to present
both, or to point this deck's VMM part at the other one.

## Rebuild

python-pptx is not in the project `.venv`. The temporary venv of this session is gone with the job. Make one:

```
python3 -m venv ~/venvs/deck && ~/venvs/deck/bin/pip install python-pptx matplotlib numpy pillow
W=/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/1.General_Info/presentations/WeeklyMeetings
cd $W/.build_det2_efficiency_pedagogical
~/venvs/deck/bin/python make_figs.py figs
~/venvs/deck/bin/python build_deck.py $W/.build_P2_Detector_Performance/build.py \
    $W/P2_Detector_Performance_Gain_2026-11-20.pptx figs $W/P2_det2_Efficiency_Understood_2026-12-02.pptx
soffice --headless --convert-to pdf --outdir $W $W/P2_det2_Efficiency_Understood_2026-12-02.pptx
```

`figs/` also holds copied stage figures (`folded_nohit.png`, `periodicity.png`, `spectra.png`, `deformation_maps.png`,
cropped `microtpc_left.png`, `consistency_left.png`); `make_figs.py` does not regenerate those (copy commands in the
session: `cp` from the stage-41/59/49 folders, the two crops are PIL crops of `48_deform_microtpc_dt0.85/microtpc.png`
(left 33.5 %) and `49_deform_decomposition/consistency.png` (left 24.5 %)). If you edit the repo copies, copy them back
to the build folder (or the other way round) — the build folder is the one that was run.

## Structure (main)

1. Title, "The story in one slide" (96 % DREAM, 86 % VMM, ~93-95 % reachable).
2. Part 1 How we measure: cosmic bench drawing; Micromegas cross-section.
3. Part 2 Where the muons go: 4 % budget; pillar shadow drawing; 3 mm vs 4 mm lattice; folded no-hit maps; shadow vs
   drift field; drift-gap and gain maps; **drift-gap measurement: idea + one slide per method (1 pulse shape,
   2 arrival-time spread, 3 two pads / micro-TPC, 4 peak time vs drift voltage, 5 amplitude vs drift voltage), each with a
   "Why it works" box, + "Putting it together"**; gap effects (signal, losses, timing); gain thirds.
4. Part 3 DREAM to VMM: threshold on the spectrum; 13.8 % stand budget; who the VMM loses.
5. Part 4 Improve: levers table; roadmap 86 → ~94 %; what we are still missing (6 cards); summary.
6. Backup: how the numbers were made; shadow profile; lost vs threshold by group; deformation maps; five-measurement
   table; roadmap numbers.

Speaker notes carry the stage numbers, cuts and exact values for every slide.

## Sources of the numbers

DREAM: `det2_long_repos` (25 Nov, 430/730 V) stages 06, 41, 42, 47-49, 52, 59; VMM stand: VMM audit 29 Nov section 11
(measured pedestals: 4.1 chamber + 6.2 threshold + 1.1 pads + 0.7 + 1.6 not attributed); outlook: stage 60
(`STUDY_vmm_efficiency_outlook_20261129.md`); drift-gap methods: `AUDIT_det2_deformation_20261127.md` sections 2-3, 8,
12 and stage 44 (24 Nov scan, `region_stats.csv`, `zero_drift_t0.csv`). Drift gaps are shown x 1.11 (wet-gas scale).

## Caveats to keep in mind when presenting

- Method 1 left panel (sum of one-electron pulses) is a drawing, not data; the measured numbers are in the notes.
- Methods 4/5 group the stage-44 reg24 regions as thin = 12/13/16, normal = 11/17/20/22/23, ridge = 2/4; the method-5
  stretch factors 0.85 / 1.45 are the audit's fit values, not refitted for the plot.
- Threshold slide: "lost only by the VMM ~6 %" is the bench spectrum (9.3 - 3.8 = 5.5 %); the stand budget says 6.2
  at the stand angles.
- Pillar diameter on the board is still unmeasured (microscope pending); all pillar numbers are on the measured 3 mm
  lattice.

## Possible next steps

- Two backup slides with the equations behind methods 1-2 (M = box(T_d) ⊗ SER, cross-convolution, s68 = k·T_d);
  offered, not made.
- Merge or cross-reference with the VMM stand deck.
- Fix the date on the title slide if the meeting is not on 2 Dec.
