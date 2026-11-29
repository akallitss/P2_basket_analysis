# VMM3a dead time and rate capability at P2 rates (~20 kHz per pad), 29 Nov 2026

Question: the stand audit mentions "previous hit of the channel < 10 µs / of the chip < 1 µs". Does the VMM have a
10 µs channel dead time or a 1 µs chip dead time, and is it fit for P2 at ~20 kHz per pad?

**Short answer: no to both; the channel is fine at 20 kHz (~1 % loss, 0.6-2 %). The bottleneck at P2 rates is the SRS
FEC Ethernet link (20.8 Mhits/s per FEC), not the VMM.**

## 1. The 10 µs and 1 µs of the audit are look-back windows, not dead times

`det2_audit_breakdown.py` (line ~561), `deadtime_sparks_plots.py`, `AUDIT_det2_vmm_missed_muons_20261129.md` sec. 6,
`WRAPUP_20261119.md`: a muon is flagged if the chip had a hit < 1 µs before, or its own channel < 10 µs before. The windows
were chosen wide on purpose (upper bound). Result at cosmic rates: 0.5 % of the muons flagged, 36 % of them silent,
0.12 points of loss. At a few Hz per channel too few muons have a preceding hit to measure the dead time itself; nothing of
this transfers to 20 kHz.

## 2. What the documentation says

VMM3a User Guide (G. Iakovidis, v1.0, 7 Nov 2022), sec. 7.2-7.3
<https://clonwiki0.jlab.org/wiki/clondocs/Docs/VMM3a_User_Guide_GGGGG.pdf>
- Continuous mode: 10-bit ADC converts the peak in ~200 ns from the peak (200 ns base + 60 ns steps set by `sc10b`);
  8-bit TDC 100 ns base + steps (`sc8b`). "The channel is reset once both the 8-bit and 10-bit conversions are complete
  (or earlier if the sfrst is high)."
- "The maximum hit rate per channel is 4 MHz driven by the 250 ns digitisation dead-time."
- One derandomising FIFO per channel; read out by token passing among channels with data.

Pfeiffer et al., Rate-capability of the VMM3a front-end in the RD51 SRS, NIM A 1031 (2022) 166548, arXiv:2109.10287
<https://ar5iv.labs.arxiv.org/html/2109.10287>
- Single channel measured up to 3.6 Mhits/s (4 Mhits/s theoretical, 1/250 ns).
- Footnote 3: in the non-ATLAS continuous mode used by SRS the 4-hit-deep channel FIFO does not work, so "a VMM channel
  can only register a new hit after the previous hit has been read out" (sec. 3.2). Busy time = conversion + wait for
  the token + transfer of that hit.
- Table 2 limits: channel 3.6 Mhits/s; VMM -> hybrid FPGA 8.8 Mhits/s (one hit per 112.5 ns, ESS firmware); per hybrid
  (HDMI) 17.7 Mhits/s; per FEC over Gigabit Ethernet **20.8 Mhits/s**.
- **No chip-wide dead time.** Channels digitise independently; the only coupling is the shared serial read-out
  (round-robin token, 112.5 ns per hit, ~28 ns per empty token). Worst case: 64 simultaneous hits, the last one waits
  7.2 µs (sec. 2.3.1). The Bonn firmware has a configurable acquisition window per BCID cycle (Eq. 2); no such gap is
  described for the ESS firmware, and on our stand the silent fraction is flat against the 92.16 µs BCID frame phase on
  P2_MID and P2_OUT (audit sec. 8; P2_IN chip 6 is the exception, a read-out-phase anomaly of that chip).

## 3. Our settings (stand base config `DAQ_Control_VMM_Beam/docs/config_example/p2b-config-cern-base_10hyb.yaml`)

`st = 0` (200 ns peaking), `sc10b = 3`, `sc8b = 3`, `sfrst = 0`, `s6b = 0`, `sng = 0` (neighbour logic off).
Effective busy time per hit, threshold crossing -> peak (< 200 ns) + conversion (~250-320 ns) + read-out (~0.1 µs) +
return of the micromegas pulse (ion tail) below threshold: **tau ~ 0.5 µs, range 0.3-1 µs** (estimate, not measured).
If neighbour logic were switched on, each hit would also occupy both neighbours: about x3 the rate seen per channel.

## 4. Losses at P2 rates (non-paralysable, loss = R tau / (1 + R tau))

| tau per hit | loss at 20 kHz per pad |
|---|---|
| 0.25 µs (datasheet floor) | 0.5 % |
| 0.5 µs (our likely value) | 1.0 % |
| 1 µs (incl. pulse pile-up) | 2.0 % |
| 10 µs (misread audit window) | 17 % |

R is the TOTAL rate on the pad (signal + background): any hit blinds the pad for tau before the next signal electron.

Load per stage if every pad sees 20 kHz (1280 pads = 20 VMMs = 10 hybrids per chamber):

| stage | load | limit | occupancy |
|---|---|---|---|
| channel | 20 kHz | 3.6 Mhits/s | 0.6 % |
| VMM (64 ch) | 1.28 Mhits/s | 8.8 Mhits/s | 15 % (mean token wait ~10 ns, M/D/1) |
| hybrid (2 VMM) | 2.56 Mhits/s | 17.7 Mhits/s | 14 % |
| FEC (8 hybrids) | 20.5 Mhits/s | 20.8 Mhits/s (GbE) | **~100 %, saturated** |
| chamber (10 hybrids) | 25.6 Mhits/s | | needs >= 2 FECs (<= ~6 hybrids per FEC for 75 % margin) |

## 5. Open / to check

- Is "20 kHz per pad" the total rate incl. background, and is it flat or the peak of a radial profile? The FEC conclusion
  scales directly with it.
- Which back-end P2 will use (SRS FEC/GbE or another). The VMM and hybrid stages are fine either way.
- Measure tau directly on the stand: raise the per-channel rate to 10-50 kHz with an X-ray gun or Sr-90 source and count
  the lost asynchronous test pulses (same method as the scintillator-logic pulses, `det2_audit_scint_pairs.py`).
- Sparks / large showers fill a chip at once (64 hits -> last one 7.2 µs late); relevant only for bursts.
