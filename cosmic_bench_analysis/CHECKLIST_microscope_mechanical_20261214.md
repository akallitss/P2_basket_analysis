# Checklist: microscope and mechanical measurements (14 Dec 2026)

What the bench data claim about the hardware, and what a physical measurement must check. Each item gives the data
claim, the measurement, and what each outcome means. Coordinates are in the pad-map (Gerber) frame of the read-out
board, in mm. "Pad N" is the channel_id of the map (`p2_qa_config.MAP_CSV_PATH`).

Record every result in the detector database (`p2db.py add-event <det> --type measurement --source "<who, date>"`)
and resolve the linked question (`p2db.py question resolve Qn`).

---

## A. Microscope (insulation pillars, mesh)

### A1. Small-pillar pitch on the Saclay boards (det1-det4). Priority 1. Q12
- **Data:** a triangular lattice of **3.00 mm** pitch (row spacing 2.60 mm, rows at 28/88/148 deg in the pad frame), at
  10 sigma on det2 and 8 sigma on det1. The Gerber `Insulation_masks/V1/P2_BASKET-Mask_M2_V1.gbr` and every bulk sheet
  ("Mask_M2_V2") say **4.00 mm**. Stage 41; AUDIT_det2_pillar_lattice_20261127.md.
- **Measure:**
  - The nearest-neighbour distance over 10+ pillars in at least 3 places on the board (centre, two corners). A
    calibrated reticle or the stage micrometer is enough.
  - The angle of the rows against a pad edge.
  - Any spare board, offcut or leftover film of the same print will do; det2 is on the VMM stand, so det1 or det4
    may be easier to reach.
- **Outcome:**
  - **3.0 mm:** the analysis is right and the drawing is not what was printed. Find the file that was sent to the
    film printer.
  - **4.0 mm:** the det2/det1 lattice is something else (mesh pattern? print artefact?) and the pillar shadow
    attribution must be redone.

### A2. Small-pillar diameter. Priority 1
- **Data:** drawn 0.80 mm (Saclay V1). The shadow gives an effective dead radius of 0.18-0.70 mm depending on the field
  and gain (CLAUDE.md section 3). That is an electrical radius, not the physical one.
- **Measure:**
  - The top diameter and the base diameter of 10 pillars (the base spreads on lamination; the design rule assumes
    +0.05 mm).
  - If the pillar edge shows a fillet or skirt, note its width.
- **Outcome:** this fixes r_drawn in loss = pi (r_drawn + delta)^2 / cell, used by stage 60 for the new-board design.

### A3. Mask film offset relative to the pads. Priority 2
- **Data:** the big pillars sit at **(-2.07 +- 0.35, +1.20 +- 0.35) mm** from their Gerber position (det2, stage 41
  disc fit on 4 pillars). The small-lattice origin agrees on det1 and det2 to 0.4 mm.
- **Measure:** the position of one big pillar (6.15 mm drawn) relative to the edges of the pad under it. The four big
  pillars inside the live area are on **pads 327, 631, 635 and 954**.
- **Outcome:** a 2 mm shift confirms that the film was misplaced in the press. A 0 mm shift means the data
  registration is wrong; then check `p2_align` before any pillar-position result.

### A4. Big-pillar radius. Priority 3
- **Data:** the effective dead radius from the tracks is 3.45-4.67 mm (mean 4.17 mm) against 3.08 mm drawn, with edge
  widths of 0.25-1.2 mm.
- **Measure:** the big-pillar diameter at the top and the base.
- **Outcome:** separates the physical size from the charge-loss margin around the pillar.

### A5. det4 pillars. Priority 1
- **Data:**
  - det4 loses almost nothing at the pillars: 0.54 % vertical no-hit against det2's 5 %.
  - Update 14 Dec (stage 63 fitlattice): det4 DOES have the 3.005 mm lattice, rotated +0.25-0.35 deg from det2's
    (S 37.9 Dec, 47.2 Jul; the blind stage-41 search missed it). So same film pitch as det1/det2.
  - But its pillars barely capture: dead radius 0.08 mm at 200-400 V/cm against det2's 0.51 mm (stage 42 on det4's own
    lattice); both chambers capture at very low gain (0.6-0.7 mm at mesh 340 V).
  - det4 keeps 97 % efficiency at ~50 V/cm, where det2 is at 68 %.
- **Measure:** A1 and A2 on det4 itself: pitch, diameter, height. Note any difference from det2 in shape, edge or
  surface (residue, roughness).
- **Outcome:** the pitch is now known (3 mm). Smaller pillars or a different surface would explain det4's behaviour at
  low field. The same pillars as det2 would point to the gap or the gas instead (det4 is the thickest gap and the driest gas, 0.35 %
  water).

### A6. det5 (CERN bulk) pillars. Priority 3
- **Data:** the Gerber `Bulk_CERN/P2_Mask2.gbr` gives 0.50 mm pillars on a 2.00 mm square grid (inches, flashed
  apertures). No periodic shadow is seen (stage 41 finds triangular lattices only).
- **Measure:** pitch, grid type (square or hexagonal) and diameter.
- **Outcome:** this is the out-of-sample check of the stage-60 design scorer.

### A7. Mesh. Priority 3
- **Measure:** the mesh type (wire diameter, pitch) and any visible damage or debris.
  - det2: at the spot of the 26 Nov trip (mesh ~10 MOhm leak since then; Q19).
  - det4 and det2: near connectors 2 and 7 of det4 (unplugged on the bench because of high current).
- **Outcome:** the leak and the high-current connectors need a cause before any repair or HV training.

---

## B. Mechanical (drift gap, frame, flatness)

The design drift gap of every P2 chamber is **4.0 mm**. The bench values are drift-scan fits with the wet-gas Magboltz
family. They are **bench measurements**, used only to convert V to V/cm, until this section is done (detector_db Q11,
Q18; `p2_qa_config.MEASURED_DRIFT_GAP_MM`).

| chamber | bench gap (drift-scan fit) | structure seen in the timing / amplitude maps |
|---|---|---|
| det1 | 4.2 mm | no gap structure; the timing map follows a gain gradient |
| det2 | 4.4 mm nominal zone (4.1-4.7) | ridge 6-7 mm along the left side, thin centre 3.7 (3.3-3.9) mm |
| det4 | 5.6 mm (5.0-6.5) | thin zone at pad (325, 237), 0.85 of the median |
| det5 | 6.4 mm (6.0-6.75) | dome bow 1.1-2.0 mm (17-31 %), thin corner at pad (438-449, 161-173) |

### B1. Drift-frame height and drift-foil position, every chamber. Priority 1. Q11, Q18
- **Data:** the frame drawing used in the Geant/Garfield simulation (`P2_Frame_V2.0`, `P2_Geant_Garfield
  docs/P2_GEOMETRY.md` section 5) is 8.0 mm tall, with the drift foil on a ledge at 4.0 mm. So the board-to-foil gap
  should be 4.0 mm, and no gap can exceed ~7.9 mm.
- **Measure, with a caliper or a height gauge:**
  - the frame height;
  - the ledge height;
  - the foil-to-board distance at the frame edge, on each side;
  - the thickness of any glue, spacer or adapter between the frame and the board.
- **Priority by chamber:**
  - **det5 (most important):** standard 4 mm drift frame (user, 14 Dec; the SPS logbook line of 28 Jul is about the
    HV connection only), yet the drift time says 6.0-6.75 mm. Measure the foil/window height in the middle against the
    frame edge, gas on and off: a foil inflated by the overpressure is the main candidate.
  - **det4:** next.
  - **det1 and det2:** as the reference.
- **Outcome:**
  - **4.0 mm everywhere:** the drift-scan gaps are a gas or velocity effect, not mechanics. The config goes back to
    4 mm, and the water fits need a new look.
  - **A foil that sits higher than its ledge (inflation) on det4/det5:** the bench value is confirmed, and the gas
    overpressure must be controlled and logged.
- **Also log from now on:** gas flow and overpressure (flowmeter, bubbler height) for every bench run.

### B2. det2 ridge and thin centre (both faces). Priority 1 when det2 comes off the stand
- **Data:** a ridge ~400 mm long along the left side of the fan.
  - The gap peaks at 7.6 mm, best estimate (6.9 mm on the dry scale), 60 mm inside the pad-array edge.
  - The M3 heights say both faces move: the window up by ~1.4 mm and the board/mesh down by ~1.7 mm.
  - The thin centre at pad (378, 279) is 3.9 mm (0.4 +- 0.2 mm thinner than the nominal zone).
  - The full point table, with pad coordinates and the expected window/back-face displacement per point, is in
    AUDIT_det2_deformation_20261127.md section 15.
- **Measure:**
  - Use a straight edge or a dial gauge on both faces (window and back of the board), along the ridge axis and
    across it at the peak, chamber horizontal.
  - Measure with the gas flowing as in the run, then with the flow off. A pressure bulge changes with the flow; a
    board or frame deformation does not.
- **Outcome:**
  - If the back face is flat to 0.3 mm along the ridge, the ridge is a window bulge and the M3 height result is
    wrong.
  - If the window is flat, the ridge is a board/mesh sag.

### B3. det4 and det5 flatness. Priority 2
- **Data:**
  - **det5:** the bow is a dome of 0.7-1.2 mm, and stage 45 says the board side moves.
  - **det4:** stage 45 tentatively says the window side moves (not yet a result).
- **Measure:** as in B2, flatness of both faces on a grid of ~9 points, with the gas on and off. Start with det4,
  which is still on the bench in gas.
- **Outcome:**
  - The flatness checks the gap maps.
  - Gas on against gas off separates a pressure bulge from a fixed deformation. det4 had a somewhat higher flow than
    the other chambers.

### B4. det4 drift frame leak. Priority 2
- **Data:** the SPS logbook reports a leaky drift frame (Jul 26).
- **Measure:** a leak test of the frame and window seal (pressure decay, or a sniffer if available).
- **Outcome:** a leak lets in air and water. But det4 measures the least water of all chambers (0.35 %), so a leak
  that is still open would be a surprise; it is worth knowing for the gas analysis.

### B5. Amplification gap. Priority 3, needs a dedicated tool
- **Data:** the gain maps allow an amplification-gap rms of about 6 um (5-8) on det2 and 4-5.5 um on det4 (stage 54).
  This is at most half of the gain variation.
- **Measure:** only if a mesh-height tool (optical profilometer or confocal) is available, over a few cm^2 at a
  high-gain and a low-gain spot.
- **Outcome:** tests whether the gain map is mechanical.

---

## C. Electrical checks on the boards (ohmmeter, microscope on the connectors)

These are the defects attributed to the chamber, not the bench, by `std_bench_channels.py` (a defect that follows
the pad through different electronics channels). Bench-side defects are not listed.

| chamber | defect | channels (FEU:ch) | pads |
|---|---|---|---|
| det1 | shorted pair | 4:203/205 = 7:75/77 | 754, 756 |
| det1 | shorted pair | 4:448/450 = 7:320/322 | 1021, 1023 |
| det2 | shorted pair | 6:241/243 = 6:497/499 | 332, 334 |
| det2 | shorted group of 4 | 6:48-51 = 6:304-307 | 140-143 |
| det2 | open (one run only) | 7:271-273, 7:338-340, 7:351-352, 7:353-355 | 942-944, 1003-1005, 991-992, 988-990 |
| det5 | open (one chamber only) | 6:151/153, 6:167/169, 6:176/178, 6:193/195, 6:240/242, 7:280/282 | 166/168, 150/152, 141/143, 252/254, 205/207, 805/807 |

- **Measure:** the resistance between the listed pads at the board connector, and a microscope look at the
  connector solder for bridges (det2 connectors 2/3/8 were found by hand on 26 Nov) and at the open pin row of det2
  connector 5.
- **Outcome:**
  - A short confirmed at the connector is a solder bridge that can be repaired.
  - A short between pads with no bridge is inside the board.
  - "Open" groups become chamber or bench.

---

## Order of work

1. **det4, now** (on the bench, in gas): B3 gas on/off, then A5 when it is opened, then B1 and B4.
2. **Any Saclay board, spare or offcut:** A1, A2, A3.
3. **det5, when opened:** B1 first, then A6 and C.
4. **det2, when it comes off the VMM stand:** B2, then C and A7 (mesh leak).

---

## D. det5 edge strip (added 14 Dec, stage 64)

- **Data:** on the bottom and right sides of the fan, tracks within ~3 mm of the outer edge of the pads give no signal
  at all (5 % with any hit), 29 % at 3-4.5 mm, 86 % at 4.5-6 mm, 95 % beyond. Flat over the whole drift and mesh scans.
  Left side and det4 (same bench plane) normal. Outer-row efficiency 81 % against 95-98 % on det1/det2/det4.
  The 4.6 mm marks of the CERN mask sit 18-21 mm from the pads on these two sides, 43-138 mm on the left.
- **Measure (microscope / ruler):** on the bottom and right edges, what covers the outer ~4 mm of the pads: mesh
  edge, mesh frame, coverlay or mask border, glue. Distance from the mesh edge to the outer pad edge on all three sides.
- **Outcome:** a mesh or mask border shifted by ~4 mm toward those sides explains the strip; a correctly placed mesh
  points to a field effect at the frame (then compare with the drift frame position).
