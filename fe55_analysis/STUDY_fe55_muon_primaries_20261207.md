# Fe55 and muon primaries on the VMM (det1), 7 Dec 2026

Script: `fe55_muon_primaries.py`. Products: `<ANALYSIS_ROOT>/det1/fe55_vmm_primaries_20261207/` (`summary.txt`,
`fe55_muon_primaries.png`, `primaries_scan.csv`, `pads_muon_vs_fe55.csv`, `thresholds_electrons.csv`).

**Question:** can the existing Fe55 data say whether the number of primary electrons explains the DREAM–VMM
efficiency gap, and whether more primaries would help?

## Data actually usable

| | chamber | use |
|---|---|---|
| VMM Fe55, 9 Sep, 750/420 V, 3 mV/fC, per-pad map (`gainmap_150423`) | det1 | **pad-by-pad calibration** (known cabling) |
| VMM Fe55, 7 Oct cable study, 410/750 V, 1 + 3 mV/fC, Samtec 2.0 m | det1 | linearity, pedestal, chamber-median cross-check (its 5-hybrid cabling is not recorded: per-channel peaks do not match the 9 Sep map, r = 0.1) |
| DREAM Fe55, 18 Jul, mesh scan | det2 | maps and ratios only (see below) |
| VMM stand muons, runs 268-388, 430/730 V | det1 at P2_OUT | 39k tested muons |

No VMM Fe55 exists for det2-det5.

## Results (det1, VMM, in primary-electron equivalents; Fe55 = 225 e)

1. **The calibration works pad by pad.** On 191 common pads the muon median follows the Fe55 photopeak
   (r = 0.65, shuffled 0.07). Muon/Fe55 is 0.101 (IQR 0.092-0.112) with the muon at 430 V and Fe55 at 420 V.
2. **A muon gives ~17 e on its largest pad** (median of recorded muons; 15-18 e for the gain-slope range, 11-15 e
   from the 7 Oct chamber medians). With silent muons counted as zero, the median is 15 e.
   The charge model (`p2_charge_mc`, 3.0 clusters/mm, 4 mm, det1 pillars) predicts 18.8 e, so it agrees within the
   calibration uncertainty (measured/model 0.9, at worst 0.6).
   Uncorrected: det1's gain change between 9 Sep and Nov, and chip and cable differences (~10 % each).
3. **Thresholds in electrons:**

   | threshold | electrons |
   |---|---|
   | VMM REF (det1 channels) | 3.6 (16-84 %: 2.6-5.3) |
   | other stand configurations | 2.9-4.9 |
   | DREAM (2.5 % of the median muon) | ~0.4 |
   | Fe55 photopeak, for comparison | 225 = 62 × the VMM threshold |

   Fe55 cannot measure the muon efficiency: it is always above the threshold, and a self-triggered run has no
   reference count.
4. **The primaries are as expected.** The DREAM–VMM difference is the threshold in electrons (0.4 e against 3.6 e)
   acting on a signal of only ~17 e, made small by few clusters and by pillar shadows. Muons do not carry fewer
   primaries than expected.
5. **Levers.** Model loss at the measured det1 thresholds in electrons, electron scale 1.0 | 0.8. Each value is the
   VMM loss, with the VMM − DREAM difference in brackets.

   | case | VMM loss % (VMM − DREAM) |
   |---|---|
   | baseline | 7.9 (5.8) \| 9.9 (7.8) |
   | primaries × 1.1 (gas) | 6.9 (5.1) \| 8.6 (6.8) |
   | primaries × 1.25 | 6.1 (4.4) \| 7.4 (5.7) |
   | primaries × 1.5 | 4.9 (3.5) \| 5.8 (4.5) |
   | primaries × 2 | 3.5 (2.6) \| 4.1 (3.2) |
   | drift gap 5 mm | 4.9 (3.9) \| 6.2 (5.2) |
   | drift gap 6 mm | 2.8 (2.5) \| 3.7 (3.4) |
   | gain × 1.5 | 5.7 (3.8) \| 6.8 (5.0) |
   | new board 0.5 mm on 4.11 mm | 2.7 (2.3) \| 3.9 (3.6) |
   | no small pillars (bound) | 0.8 \| 1.6 |

   - More primaries from the **gas** is a weak lever: +10 % gives about 1 point.
   - More primaries from the **gap** does better. It also spreads the charge over the pillars: +1 mm gives
     40 % fewer losses, as stage 52 found.
   - The **pillars** carry most of the VMM–DREAM difference.
   - These numbers are det1 at the stand's angles; stage 60 stays the reference for design numbers.

## The July DREAM Fe55 cannot give an absolute primary count

On det2, DREAM muon/Fe55 comes out at 0.45-0.73, 5-8 times the VMM value and the physics expectation.

The two runs differ in their set-up:

| | Fe55 runs | muon runs |
|---|---|---|
| configuration | self-trigger `P2SelfTrigger.cfg` | `CosmicTb_P2.cfg` |
| board | FEU 3 | FEU 6/7 |
| DREAM register 1 | 0x0904 | 0x081F |
| pulse rise | 183 ns | 159 ns |

Both are on the 200 fC range. A point charge should rise faster, not slower.

The maps and ratios of stages 46 and 57 are not affected. The 1.30 contrast left open in stage 57 may share this
cause.

Test for this: compare SPS-beam DREAM MIPs read by FEU 3 (det2 at P2_IN) with the July Fe55 on the same FEU. The
same configuration family would point at the Fe55 configuration.

## Next with new data (optional)

- **One Fe55 run on a stand chamber** at REF gain and thresholds, with the source on the top chamber, plus a muon
  run on the same day. This removes the September-to-November and chip uncertainties, and gives the threshold in
  electrons per channel for det2 or det5 as well.
- **Record the cabling of any Fe55 run**, as a dated setup entry in `setups/fe55_det1_2026.yaml`.

## Efficiency against primaries and against gain (`fe55_primaries_efficiency.py`, figure `fe55_primaries_efficiency.png`)

"Efficiency" here is 1 − (share of muons below threshold): the threshold part only. Model on det1 geometry and
stand angles, at the measured det1 thresholds in electrons. In panel B the model is scaled ×0.90 (measured/model
median), so that ×1 sits on today's data.

| | VMM | DREAM |
|---|---|---|
| today (17 e, VMM threshold 3.6 e) | 91 (measured on the stand, REF: 90.5 ± 0.3) | 98 |
| primaries × 1.1 / × 1.5 / × 2 | 93 / 95 / 96.7 | 98.2 / 98.8 / 99.2 |
| gain × 1.5 / × 2 / → DREAM threshold | 94.0 / 95.2 / ~97.7 | — |
| drift gap 5 / 6 mm | 95.3 / 97.2 | 99.2 / 99.7 |
| new board, today's primaries / × 1.5 | 97.4 / 98.9 | 99.7 / 99.9 |

- **The measured stand configurations follow the model curve in B.** Gains 3/4.5/6 and threshold sets R2/R10/R50/REF
  span 3.4–4.9 e: 90.5 → 86 %. The model is 0.5–2 points above the data, the steeper side at the higher thresholds.
- **Primaries help more than the same factor in gain.** × 1.5 primaries gives 95.1 %; × 1.5 gain gives 94.0 %.
  More clusters also mean fewer tracks with only one or two clusters, and fewer that are fully shadowed.
- **Gain alone saturates at ~98 %** even at DREAM's threshold. The remaining ~2 % are pillar zero-signal tracks.
  Mesh voltage is not available as a lever (430 V maximum).
- **The drift gap beats the equivalent primary count**, because the footprint over the pillars also widens.
- **On the new board the VMM threshold costs ~3 points instead of ~7**, and × 1.5 primaries brings the VMM within
  1 point of DREAM.

## Explanatory deck: the levers as simple observables (7 Dec)

Deck `WeeklyMeetings/P2_Primaries_Gain_VMM_Threshold_2026-12-09.pptx` (+ PDF), 17 slides + 3 backup.
Figures: `deck/make_figs_primaries.py <figdir>`. Builder: `deck/build_deck_primaries.py` (IRFU template, det2 deck helpers).
Build folder: `WeeklyMeetings/.build_primaries_gain/` (`figs/numbers.txt` holds every number quoted).

- **Where the muons are lost.** At the VMM threshold, 7.5 of the 8.9 % lost muons cross within 0.65 mm of a pillar
  centre, 1.0 % on the rim (0.65-1.25 mm) and 0.4 % between pillars (few clusters). DREAM loses 2.2 %, all over a pillar.
- **"Steep, then slow".** More primaries remove the rim and between-pillar losses first (1.4 → 0.1 % by ×1.5). The
  over-pillar losses fall slowly (7.5 → 5.1 → 3.9 % for ×1 / ×1.5 / ×2): twice a tiny signal is still tiny, and twice
  zero is zero.
- **Gap beats primaries.** Among tracks within 0.3 mm of a pillar centre, the share keeping < 5 % of their charge is
  55 % at 4 mm, 52 % at 4 mm with ×1.5 primaries, and 19 % at 6 mm. The lateral spread is gap × tan θ + diffusion,
  ~0.9 → 1.2 mm against a 1.3 mm dead disc.
- **Gas +10 %.** It only moves the muons within 10 % below their threshold: +1.2 points.
- **Gain.** It acts on the same classes as primaries but is weaker at the same factor (×1.5: 93.9 against 94.8 %). The
  floor at DREAM's threshold is 2.2 % of zero-charge pillar tracks. The stand settings give about 2 points per electron
  of threshold.
- **Fix.** One det1 channel had a negative threshold (edge below the pedestal, a bad calibration entry). It is now
  dropped in both scripts. REF median 3.65 e; model today 91.1-91.3 %.

### Deck revision (8 Dec)

- **Added an electron chain** (model, medians, 16–84 %):
  - 12 clusters (9–16) give 24 primary electrons (15–41). The mean is 31: PDG argon gives ~38 in 4 mm, and the mean is
    set by the cluster tail.
  - 23 e reach the largest pad and give 22.6 as pulse height (3 % ballistic loss). After the pillars 19.0; after the
    avalanche fluctuations 18.8 (8–36).
  - Measured 16.9 (8–38, recorded muons only).
  - Counting the silent muons: 1 muon in 6 gives < 5 e, and the median of all muons is 15 e.
- **Added a worked threshold example** (VMM 14 ch 1, REF, gain 4.5):
  - Edge 64.9 − pedestal 47.4 = 17.5 ADC; × 3/4.5 = 11.7 ADC.
  - Fe55 (529 − 40) × 1.07 × 1.36 = 713 ADC = 225 e, so 3.17 ADC per electron.
  - Threshold 3.7 e.
- **DREAM:** no number in electrons any more. The 2.5 %-of-median line is labelled "near-zero threshold
  (illustration)". What is needed:
  - A: the DREAM threshold in ADC per channel (pedestal noise; available).
  - B: DREAM ADC per electron, from an Fe55 run in the MUON configuration (missing).
  - C: or a bridge through the same pads read by both electronics.

## Measured gain test: det1 pads with more gas gain lose fewer muons (8 Dec)

Script: `deck/make_figs_gain_pads.py`; table `gain_quartiles.csv` in the deck figure folder.
Data: stand REF settings, 9336 muons on 194 pads; pad gain from the Fe55 map, relative to the median pad.

Silent share by gain group:

| pad gain (relative to median) | 0.74 | 0.93 | 1.06 | 1.29 |
|---|---|---|---|---|
| silent, measured | 13.5 % | 10.5 % | 7.1 % | 6.8 % |
| silent, model (Fe55 electron scale, no fit) | 12.6 % | 8.8 % | 7.8 % | 6.5 % |

Checks:
- Sorted by the electronic threshold in ADC instead, the same muons show no trend (9.5 / 10.2 / 8.7 / 9.7 %).
- Inside each of VMM 14-19, the higher-gain half of the pads loses fewer muons: 4.5 ± 1.0 points on average.

This varies the gas gain, not the primaries: Fe55 is always 225 e.
Open:
- DREAM control: the same pads on the bench should show no gain dependence.
- The map is from September and the muons from November.

### DREAM control (8 Dec)

Data: det1_long5 (19-20 Jul, 415/615 V), the stage-59 per-track table. Same 192 stand pads, same Fe55 gain groups; two pads
that read nothing on the July bench are excluded.

| Loss by gain group, lowest → highest | Lowest − highest |
|---|---|
| DREAM as recorded: 2.9 / 3.8 / 2.2 / 1.8 % | ~1 point |
| Same DREAM muons with a common VMM-level threshold (0.22 × median found = 109 ADC): 8.8 / 9.3 / 6.3 / 5.1 % | 3.7 points |
| VMM stand | 6.7 points |

- The lowest − highest difference grows steadily with the threshold: 0.2 points at 0.02 × median, 1.7 at 0.10, 3.4 at
  0.20, 6.1 at 0.30.
- The trend is threshold-driven, not bad pads.
- The size of the effect is about half the VMM one. A likely cause is the gain pattern changing between July, September
  and November.
- Script: `deck/make_figs_gain_pads.py`, section 5.

### "Gain" definitions and DREAM pulse signatures (8 Dec)

Script: `deck/make_figs_waveforms.py`. Two effects that both raise the amplitude leave opposite signatures on the average
DREAM pulse:

| Effect | Data | Amplitude | Peak time | FWHM |
|---|---|---|---|---|
| Amplification gap (det1, highest vs lowest Fe55-gain quarter of the pads) | det1_long5 | ×1.42 | −9 ns | −5 ns |
| Drift gap (det2, 6.4 vs 3.4 mm gap class) | det2_long_repos | ×1.58 | +47 ns | +10 ns |

- A thinner amplification gap means faster ions, so a shorter pulse. A thicker drift gap means more primaries arriving
  over a longer time, so a later and wider pulse.
- With the stage-57 slope of −0.033 to −0.040 per µm on the nominal 150 µm gap, the det1 gain groups differ by ~15 µm of
  amplification gap.
- In the deck, "gain" now means only the avalanche gain. "Primaries" means the drift-gap or gas effect, and "electronics
  gain" means mV/fC.
