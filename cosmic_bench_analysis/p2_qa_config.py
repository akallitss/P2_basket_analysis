#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p2_qa_config.py

Central configuration + run registry for the P2 (BASKET) cosmic-bench QA.
Structured after nTof_x17/mx_june_cosmic_qa/qa_config.py, but adapted for the
P2 detector, which is a *metallic, non-resistive* Micromegas read out on
**pads** (not resistive strips). There is therefore no strip/micro-TPC analysis
here; the spatial unit is the pad, positioned from the Gerber-derived mapping
(Detector_Mapping/P2_BASKET/P2_BASKET_mapping.csv).

Run registry
------------
Runs are registered in RUNS, keyed by a short name. Scripts pick a run with
`cfg = config_from_argv()` (first CLI arg = run key, default DEFAULT_RUN) or
`get_config('<key>')`.

Output layout
-------------
Every QA product is written under an Analysis/ tree that lives next to the data
(kept separate from the code), organised **by detector number** so each detector
under test gets its own folder:

    <Cosmic_Bench>/Analysis/<detN>/<run>/<sub_run>/<stage>/...

The detector number (detN) is taken from the run name (e.g. 'p2_det1_...' -> 'det1').
"""

import json
import os
import re
import sys

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
_HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(_HERE)  # .../P2_basket_analysis

# Where the fetched bench data lives (pull_run mirrors the DAQ layout here).
# Input run data (combined_hits_root / m3_tracking_root / hv_monitor.csv ...)
# lives on the LaCie external drive; the internal disk was chronically full.
DATA_ROOT = ('/media/ak271430/LaCie/Extras/Physics/Post-Doc-Saclay/'
             'data/Cosmic_Bench')
# Analysis products (plots, csv, pdf) stay on the internal disk as before.
ANALYSIS_ROOT = ('/local/home/ak271430/Documents/PostDocSaclay/'
                 'data/Cosmic_Bench/Analysis')

# Gerber-derived pad mapping (channel_id -> pad geometry).
MAP_CSV_PATH = os.path.join(
    REPO_ROOT, 'Detector_Mapping', 'P2_BASKET', 'P2_BASKET_mapping.csv')

# Insulation-mask Gerber (same KiCad board frame as the pad map): the exact
# positions of the mesh-support pillars — 12,477 small 0.8 mm ones on a 4 mm
# grid plus 5 big 6.15 mm ones. Overlaid on hitmaps/efficiency maps so
# pillar-shadow dead spots can be told apart from real gain defects.
# det1-det4 were bulked at Saclay with mask V1 (confirmed 2026-09-14), NOT V2:
# same pattern, but V1 carries ~800 more pillars towards the fan edges, so the
# dead area inside the pads is 3.78 % (V2 would give 3.55 %). Products made
# before this date overlaid V2; no efficiency changes (pillars are overlay only).
# Detector_Drawings sits next to the MAIN checkout. Inside a git worktree
# (.../P2_basket_analysis/.claude/worktrees/<name>) dirname(REPO_ROOT) is the
# worktrees dir, the Gerber was silently not found and the pillar overlay was
# skipped -- so resolve the main checkout first.
_MAIN_ROOT = REPO_ROOT.split(os.sep + '.claude' + os.sep + 'worktrees' + os.sep)[0]
MASK_GBR_PATH = os.path.join(
    os.path.dirname(_MAIN_ROOT), 'Detector_Drawings', 'Version_Apr26',
    'Insulation_masks', 'V1', 'P2_BASKET-Mask_M2_V1.gbr')

# CERN-bulked chambers (det5) use a DIFFERENT pillar pattern, and the Gerber is
# a different dialect: UcamX, INCHES, pillars FLASHED (D03) rather than stroked
# as arcs. p2_mapping.load_pillars handles both, but the file must be selected
# per run_key -- pointing the Saclay mask at a CERN chamber silently models the
# wrong dead area (0.8 mm on a 4 mm grid = 3.78 %, vs CERN's 0.5 mm on a 2 mm
# grid = 4.87 %). The 5 big 6.15 mm pillars are identical in both, to 0.00 mm,
# which is also what proves the two masks share the pad-map frame.
MASK_GBR_CERN = os.path.join(
    os.path.dirname(MASK_GBR_PATH), '..', '..', 'Bulk_CERN', 'P2_Mask2.gbr')
MASK_GBR_CERN = os.path.normpath(MASK_GBR_CERN)

# Production mask V3B_final (det6 = P2_PROD_20261119, bulked 19 Nov 2026 at Saclay): Saclay KiCad dialect, 0.50 mm
# pillars (17,242) in 5 zones by connector pair, same 5 big pillars and frame as V1. The zone table (lattice, pitch,
# dead area) is zones_V3B_final.json next to it; mask_zone() maps a connector to its zone. det6: mesh detached in
# zones 3 and 4 (connectors 5-8).
MASK_GBR_V3B_FINAL = os.path.join(
    os.path.dirname(_MAIN_ROOT), 'Detector_Drawings', 'Version_Sept26',
    'Insulation_masks', 'V3B_final', 'P2_BASKET-Mask_M2_V3B_final.gbr')
MASK_ZONES_V3B_FINAL = os.path.join(os.path.dirname(MASK_GBR_V3B_FINAL), 'zones_V3B_final.json')


def mask_zone(connector, zones_json=MASK_ZONES_V3B_FINAL):
    """Zone dict (lattice, pitch_mm, diameter_mm, ...) of a V3-type mask for a chamber connector (1-10)."""
    import json
    with open(zones_json) as f:
        for z in json.load(f)['zones']:
            if int(connector) in z['connectors']:
                return z
    return None

DEFAULT_RUN = 'det1_long'

# --------------------------------------------------------------------------- #
# M3 reference-tracking consumer cut (tracking v2)
# --------------------------------------------------------------------------- #
# Recommended recipe for a "good" M3 ray after the tracking-v2 reconstruction:
#     NClusX >= M3_MIN_NCLUS  &&  NClusY >= M3_MIN_NCLUS  &&  Chi2X,Chi2Y < M3_CHI2_CUT
# The v2 reco changed the chi2 scale, so the old thresholds (1.5 / 20) are stale.
# The NClus requirement is essential: a 2-point-per-coordinate fit is exact, so it
# carries a denormal-tiny (not exactly zero) chi2 and slips through a naive chi2
# cut -- NClus>=3 forces a genuine 3-4 layer fit. These match the M3RefTracking
# defaults; we pass them explicitly so the recipe does not silently ride on the
# reader's defaults.
M3_CHI2_CUT = 5.0
M3_MIN_NCLUS = 3

# Filename tag for products made with a non-default chi2 cut (cut-sensitivity
# checks). Empty for the default M3_CHI2_CUT so the standard products keep
# their names; '_chi2' otherwise so variant products never overwrite them.
CHI2_SUFFIX = '_chi2'


def chi2_tag(chi2_cut) -> str:
    return '' if float(chi2_cut) == M3_CHI2_CUT else CHI2_SUFFIX


def setup_paths() -> None:
    """Put the repo root and cosmic_bench_analysis/ on sys.path for imports."""
    for p in (REPO_ROOT, _HERE):
        if p not in sys.path:
            sys.path.insert(0, p)


def det_tag_from_run(run_name: str) -> str:
    """'p2_det1_long_run_6-30-26' -> 'det1'.  Falls back to 'detX'."""
    m = re.search(r'det(\d+)', run_name)
    return f'det{m.group(1)}' if m else 'detX'


# --------------------------------------------------------------------------- #
# Drift gap per chamber (used for every V -> V/cm conversion)
# --------------------------------------------------------------------------- #
# The design gap of every P2 chamber is 4.0 mm (drawing). The drift scans fitted with the wet-gas Magboltz family
# (stages 49/50/58) give a different nominal-zone gap on each chamber: these are BENCH MEASUREMENTS, used here only
# to convert V into V/cm (fields with 4 mm were 40 % (det4) and 60 % (det5) too high). None is confirmed
# mechanically yet (CHECKLIST_microscope_mechanical_20261214.md). det3: no measurement -> design value.
DESIGN_DRIFT_GAP_MM = 4.0
MEASURED_DRIFT_GAP_MM = {
    'det1': (4.2, 'bench measurement: drift-scan fit, stage 50, det1_driftscan2, 0.8 % water; design 4.0'),
    'det2': (4.4, 'bench measurement: drift-scan fit, stage 50, nominal zone 4.4 (4.1-4.7), 0.6 % water; design 4.0'),
    'det4': (5.6, 'bench measurement: drift-scan fit, stages 49/50, 5.6 (5.0-6.5), 0.35 % water; design 4.0, Q18'),
    'det5': (6.4, 'bench measurement: drift-scan fit, stage 58, 6.0-6.75, ~1.5 % water; design 4.0, Q11'),
}


# --------------------------------------------------------------------------- #
# Config object
# --------------------------------------------------------------------------- #
class _Config:
    def __init__(self, key, run, sub_run, det_name='P2_1',
                 det_type='P2', ref_det_type='m3', data_root=DATA_ROOT,
                 map_csv=MAP_CSV_PATH, mask_gbr=MASK_GBR_PATH,
                 dead_connectors=(), dead_channels=(), shorted_channels=(),
                 cluster_link_mm=20.0, dead_guard_mm=0.0,
                 spark_channel='1:0', spark_imon_thr=2.0,
                 spark_guard_before=2.0, spark_guard_after=10.0,
                 burst_npads=20, det_tag=None, match_r=20.0, plane_z=None,
                 strategy_overrides=None,
                 t_max_h=None, min_amp=0.0, out_tag=None, noisy_pads=(),
                 hot_pad_ratio=5.0, t_min_h=None, active_r=8.4,
                 drift_gap_mm=None, fit_trim_mm=None, edge_guard_mm=None):
        self.KEY = key
        self.DATA_ROOT = data_root
        self.RUN = run
        self.SUB_RUN = sub_run
        self.DET_NAME = det_name
        self.DET_TYPE = det_type            # detector-under-test det_type in run_config
        self.REF_DET_TYPE = ref_det_type    # reference tracker det_type (m3 telescope)
        self.MAP_CSV_PATH = map_csv
        # Insulation-mask Gerber with the mesh-support pillar positions (pad
        # frame). None/missing file -> pillar overlays are simply skipped.
        self.MASK_GBR_PATH = mask_gbr
        # Explicit det_tag override for runs whose name contains several
        # detector tags (e.g. 'p2_det1_det2_...'), where the regex would
        # always pick the first one.
        self.DET_TAG = det_tag or det_tag_from_run(run)
        # Physical connectors (1..10) that are disconnected/dead on this
        # detector. They are dropped from the pad map so they do not show up as
        # spurious dead regions or bias the efficiency (a track pointing at a
        # dead connector is not a real 'miss').
        self.DEAD_CONNECTORS = tuple(dead_connectors)
        # Individual dead electronics channels [(feu, channel), ...] -- e.g. a
        # dead pin row on one Dream connector. Dropped from the pad map like a
        # dead connector (geometry, not a cut), so tracks at a dead pad are
        # neither hits nor misses.
        # SHORTED electronics channels [(feu, channel), ...]: groups of adjacent
        # pins carrying the SAME waveform (amp ratio 1.00 +- 0.04, co-fire
        # >90%), e.g. a solder bridge. A hit on such a group cannot be placed
        # on one pad, so its pads are dropped like dead ones (their cells leave
        # the denominator, their copies leave the centroids). Kept as its own
        # list for bookkeeping; folded into DEAD_CHANNELS for the pipeline.
        # Accepts either flat [(feu, ch), ...] or GROUPS [((feu, ch), ...), ...];
        # the measured groups are kept in SHORTED_GROUPS for the illustrations.
        _sg = [tuple(g) if isinstance(g[0], (tuple, list)) else (tuple(g),)
               for g in shorted_channels]
        self.SHORTED_GROUPS = tuple(tuple((int(f), int(c)) for f, c in g) for g in _sg)
        self.SHORTED_CHANNELS = tuple(x for g in self.SHORTED_GROUPS for x in g)
        self.DEAD_CHANNELS = (tuple((int(f), int(c)) for f, c in dead_channels)
                              + self.SHORTED_CHANNELS)
        # P2 position estimator. Fired pads closer than this [mm] are linked
        # into clusters and only the max-summed-amplitude cluster is
        # centroided. Introduced 2026-11-26: on det2 neighbouring ELECTRONICS
        # channels co-fire ~35% of the time at amplitude ratio ~1 although
        # their pads sit 70-300 mm apart (readout crosstalk); a global
        # charge-weighted centroid averages the real hit with that far pad.
        # 20 mm links diagonal neighbours (pitch 11.8 -> diagonal 16.7).
        # det2_long_repos: 89.3% (global) -> ~91% (clustered). 0 = old global.
        self.CLUSTER_LINK_MM = float(cluster_link_mm)
        # Guard band [mm] around every dropped pad TILE (dead / shorted /
        # unplugged) removed from the active area, on top of its Voronoi cell.
        # The reference points with ~3 mm/axis at the P2 plane, so a ray that
        # appears just inside a live cell may have crossed the dead pad. det2
        # 11-26 (stage 30): miss rate 29% at a dead edge, back to the interior
        # level by ~6 mm -> det2 keys use 6. 0 = Voronoi cell only.
        self.DEAD_GUARD_MM = float(dead_guard_mm)
        # Trimmed pad->M3 alignment fit [mm] (p2_align.fit_transform trim_mm).
        # None = historical plain least squares. That fit is biased by the ~5 %
        # of (track, max-cluster) pairs that are NOT the muon (second particle /
        # noise ~100 mm away): det2_long_repos scale 0.978 instead of 1.000
        # (4.4 mm at +-200 mm), apparent pointing ~3 mm instead of 0.7 mm.
        # Stages 34/35 (2026-11-27). Enabled per run key while it is validated.
        self.FIT_TRIM_MM = None if fit_trim_mm is None else float(fit_trim_mm)
        # Outer-edge guard [mm]. None = historical ACTIVE_R-only edge: a ray up
        # to ACTIVE_R (8.4 mm) from an edge pad centre counts, i.e. up to ~2.4 mm
        # OUTSIDE the outermost pad tiles. If set, a ray must also lie inside the
        # pad array (live + dead tiles) and at least this far from its outer
        # boundary -- the same rule DEAD_GUARD_MM applies at dead pads.
        self.EDGE_GUARD_MM = None if edge_guard_mm is None else float(edge_guard_mm)
        # Per-connector-half within-half channel order, for a ribbon cabled
        # differently from the rest of the detector: {(connector_N, half):
        # strategy}, e.g. {(8, 'top'): 'linear'} on an otherwise 'reverse' det.
        # Passed straight to p2_mapping.build_channel_table; None = no override,
        # so every run that does not set it behaves exactly as before.
        # Diagnose with the per-half residual against the M3 impact: a flipped
        # half shows ~100 mm while correctly ordered halves sit at ~5 mm.
        self.STRATEGY_OVERRIDES = dict(strategy_overrides or {})
        # Drift-gap thickness [mm]: mesh -> drift cathode. Sets the drift FIELD
        # (E = (V_drift - V_mesh)/gap) and every mm<->ns conversion built on it,
        # so getting it wrong rescales the whole drift-scan x-axis and the
        # Magboltz comparison. It is NOT in run_config.json (the detector
        # entries carry no geometry), so it lives here.
        # ALL P2 chambers are 4 mm (confirmed 2026-09-10). Everything analysed
        # before that date assumed 3 mm, so every pre-2026-09-10 drift FIELD,
        # v_d and ns<->mm number for det1-det4 is a factor 4/3 out and needs a
        # re-run; the efficiencies themselves are unaffected (the gap only
        # enters the field conversion). NOTE 14_timing_simulation.py still
        # hardcodes a 3 mm slab -- that Garfield sim has NOT been redone.
        # Since 2026-12-14 the default is the chamber's MEASURED gap (MEASURED_DRIFT_GAP_MM, by det_tag);
        # 4.0 mm (design) only for a chamber without a measurement. An explicit drift_gap_mm still wins.
        if drift_gap_mm is None:
            drift_gap_mm, self.DRIFT_GAP_SOURCE = MEASURED_DRIFT_GAP_MM.get(
                self.DET_TAG, (DESIGN_DRIFT_GAP_MM, 'design value, not measured'))
        else:
            self.DRIFT_GAP_SOURCE = 'set explicitly for this run key'
        self.DRIFT_GAP_MM = float(drift_gap_mm)
        self.DRIFT_GAP_CM = self.DRIFT_GAP_MM / 10.0
        # --- HV spark flagging (hv_monitor.csv) ---------------------------- #
        # The mesh HV channel discharges (sparks) as brief imon spikes. Events
        # taken during a spark + its recovery are vetoed from every stage.
        self.SPARK_CHANNEL = spark_channel       # CAEN 'board:chan' of the mesh
        self.SPARK_IMON_THR = spark_imon_thr     # imon >= this [uA] is a spark
        self.SPARK_GUARD_BEFORE = spark_guard_before   # veto pad before [s]
        self.SPARK_GUARD_AFTER = spark_guard_after     # veto pad after [s]
        # P2-internal discharges the mesh-current veto misses show up as burst
        # events where tens of pads fire at once (real muon clusters are 1-3
        # pads, median 1). Events with >= this many pads are vetoed together
        # with the HV sparks. Set to 0/None to disable.
        self.BURST_NPADS = burst_npads
        # Track-hit match radius [mm] used by the efficiency stages (06/11/12).
        # Pick it on the plateau of 12_validation's eff-vs-R knob test.
        self.MATCH_R = float(match_r)
        # Active-area radius [mm] -- the DENOMINATOR cut. A ray counts as an
        # opportunity only if it lands within this of the nearest pad centre;
        # further out it is neither a hit nor a miss.
        #
        # This is set by geometry, not tuned: the P2 pad pitch is 11.8 mm
        # (pads 12.0 x 11.6), so the furthest any point INSIDE the array can be
        # from a pad centre is the half-diagonal, 8.4 mm. Anything beyond that
        # is off-array, where a hit is impossible, and only dilutes the
        # efficiency.
        #
        # The default was 30 mm (a hard-coded argparse default in 06/12, never
        # revisited) until 2026-08-11. On det1_long5 that admitted rays up to
        # ~21 mm past the edge of the pad array and cost 10 points of
        # efficiency: 93.4% at 8.4 mm vs 83.2% at 30 mm. The eff-vs-active_r
        # scan is flat (93.3-93.8%) from 5-9 mm and then falls away steadily,
        # so 8.4 sits on the plateau AND is the geometric anchor.
        #
        # Note the plateau also proves there is no inter-pad inefficiency:
        # going 4 -> 9 mm grows the denominator 2.6x (40.8k -> 106.5k rays,
        # i.e. adds precisely the tracks landing between pad centres) while
        # the efficiency moves 0.2 pt.
        self.ACTIVE_R = float(active_r)
        # Measured detector plane z [mm] (03_m3_alignment z-scan). When set it
        # overrides the run_config det_center z in det_plane_z() — the fitted
        # plane wins over the nominal one if they disagree.
        self.PLANE_Z = plane_z
        # --- per-run data-quality cuts (p2_io applies them at read time) ---- #
        # Analysis time window [h since first trigger]. Events after t_max_h
        # (or before t_min_h) are dropped from BOTH the hits and the M3 rays --
        # a detector that tripped mid-run must not dilute occupancy/efficiency,
        # and t_min_h/t_max_h together carve a mid-run window so one run can be
        # split into before/after a failure. None = open on that side.
        self.T_MAX_H = t_max_h
        self.T_MIN_H = t_min_h
        # Minimum hit amplitude [ADC]. Kills a stale-pedestal noise floor
        # (hits at ~threshold on every pad) before centroids / efficiency /
        # burst counting. 0 = keep everything.
        self.MIN_AMP = float(min_amp)
        # channel_ids of pads with a KNOWN noisy/oscillating channel whose
        # hits pass MIN_AMP (e.g. det3 pad 510 = FEU6 ch321 firing at
        # 120-150 ADC, 55% of the 7-16 initial run's signal band). Excluded
        # from centroids/efficiency; QA stages (02/05) still show them so
        # the pathology stays visible.
        self.NOISY_PADS = tuple(noisy_pads)
        # Automatic hot-pad cut (p2_io.auto_hot_pads): a pad carrying more
        # than hot_pad_ratio x the median occupancy of the fired pads (and
        # >= 30 hits) is constantly firing -- not spark-like, so the HV/burst
        # vetoes never catch it, but it kills hitmap colour scales and biases
        # centroids (e.g. det1 7-19 pad 1089 at 12x median). Flagged per
        # sub_run at load time and dropped like NOISY_PADS. 0 disables.
        self.HOT_PAD_RATIO = float(hot_pad_ratio)

        # Analysis/ tree (ANALYSIS_ROOT, internal disk), keyed by detector ->
        # run -> sub_run. out_tag adds a suffix directory so a windowed variant
        # of the same sub_run (e.g. the pre-discharge hours only) never
        # overwrites the full-run products.
        self.ANALYSIS_ROOT = ANALYSIS_ROOT
        self.OUT_TAG = out_tag       # windowed-variant tag (e.g. stable0-2.2h)
        self.OUT_BASE = os.path.join(ANALYSIS_ROOT, self.DET_TAG, run,
                                     sub_run + (f'_{out_tag}' if out_tag else ''))

    # -- input paths (mirror the DAQ layout under DATA_ROOT) ---------------- #
    @property
    def run_dir(self):
        return os.path.join(self.DATA_ROOT, self.RUN)

    @property
    def sub_run_dir(self):
        return os.path.join(self.run_dir, self.SUB_RUN)

    @property
    def run_config_path(self):
        return os.path.join(self.run_dir, 'run_config.json')

    def subrun_dir(self, sub_run):
        """Path to a specific sub_run under this run (for multi-subrun scans)."""
        return os.path.join(self.run_dir, sub_run)

    @property
    def combined_hits_dir(self):
        return os.path.join(self.sub_run_dir, 'combined_hits_root')

    @property
    def decoded_root_dir(self):
        # Raw per-FEU decoded waveforms (nt tree: eventId/timestamp/ftst +
        # sample/channel/amplitude vectors) — needed by the waveform-timing
        # stage (13). Bulky: fetch only the FEUs/chunks needed from rays.
        return os.path.join(self.sub_run_dir, 'decoded_root')

    @property
    def hits_root_dir(self):
        """Per-FEU hits_root files (pre-combination). These carry the
        'pedestals' TTree (per-channel mean/rms) that the combined files drop."""
        return os.path.join(self.sub_run_dir, 'hits_root')

    @property
    def m3_tracking_dir(self):
        return os.path.join(self.sub_run_dir, 'm3_tracking_root')

    @property
    def hv_monitor_csv(self):
        return os.path.join(self.sub_run_dir, 'hv_monitor.csv')

    def det_plane_z(self, default=232.0):
        """Detector plane z [mm] for M3 projection. Priority: the measured
        PLANE_Z from the 03 z-scan (if registered), else the run_config
        det_center z of DET_NAME, else `default`. This keeps every stage on
        the fitted plane when it disagrees with the nominal mounting height
        (P2_1 at p1_z ~232, P2_2 nominal 702 / fitted 712)."""
        if self.PLANE_Z is not None:
            return float(self.PLANE_Z)
        try:
            with open(self.run_config_path) as f:
                for d in json.load(f)['detectors']:
                    if d.get('name') == self.DET_NAME:
                        return float(d['det_center_coords']['z'])
        except (OSError, KeyError, ValueError, TypeError):
            pass
        return default

    # -- output helper ------------------------------------------------------ #
    def out_dir(self, *parts):
        d = os.path.join(self.OUT_BASE, *parts)
        os.makedirs(d, exist_ok=True)
        return d

    @property
    def dead_suffix(self):
        """Filename tag noting the dropped dead connectors, e.g.
        '_without_connector_10' (empty string if none are dropped). Appended to
        product filenames so it is obvious a plot excludes a dead connector."""
        if not self.DEAD_CONNECTORS:
            return ''
        conns = '_'.join(str(c) for c in sorted(self.DEAD_CONNECTORS))
        word = 'connector' if len(self.DEAD_CONNECTORS) == 1 else 'connectors'
        return f'_without_{word}_{conns}'

    SPARK_SUFFIX = '_spark_vetoed'

    def product_suffix(self, veto_sparks=False):
        """Filename tag for a stage's products: always notes dropped dead
        connectors, and appends the spark-veto tag when the veto is applied.
        Keeps spark-vetoed products from overwriting the un-vetoed ones."""
        return self.dead_suffix + (self.SPARK_SUFFIX if veto_sparks else '')

    def __repr__(self):
        return (f'<P2 cfg {self.KEY}: {self.DET_TAG} {self.RUN}/{self.SUB_RUN} '
                f'-> {self.OUT_BASE}>')


# --------------------------------------------------------------------------- #
# STD-v1 adoption for det1 / det3 / det4 / det5 (2026-12-07)
# --------------------------------------------------------------------------- #
# The det2 definitions (validated on det2_long_repos, 27 Nov, stage 37) applied to
# the other chambers' bench keys: trimmed pad->M3 fit (15 mm), 2 mm guards at dead
# tiles and the outer edge, 20 mm cluster link and 20 mm match radius (the old
# 40 mm at the far plane compensated the plain-fit bias), the plane z of the
# std_census trimmed fit, and the std_census defect lists of 29 Nov (p2db.py
# accept-defects). One list per chamber and cabling, taken from its longest run,
# so the scans and the long run share one denominator. Products before this
# change: <run dir>/_pre_std_20261207/.
_STD_V1 = dict(fit_trim_mm=15.0, dead_guard_mm=2.0, edge_guard_mm=2.0,
               cluster_link_mm=20.0, match_r=20.0)
# det1, far plane, FEU 6/7, 7-19 session (census of det1_long5; census z 710)
_DET1_0719 = dict(plane_z=710.0, dead_channels=((6, 510),),
                  shorted_channels=(((7, 75), (7, 77)), ((7, 320), (7, 322))),
                  noisy_pads=(510, 702, 705, 1024, 1025, 1086, 1089))
# det3, far plane, 7-16 session (census of det3_initial1; census z 710). Pad 510
# = FEU 6 ch 321, also bad on det4 7-20: a bench channel.
_DET3_0716 = dict(plane_z=710.0, noisy_pads=(510,))
# det4, far plane, 7-20 (census of det4_long2; census z 712)
_DET4_0720 = dict(plane_z=712.0, dead_channels=((6, 321), (6, 510), (7, 510)),
                  noisy_pads=(702,))
# det5, P1 plane, FEU 6/7, 9-8/9-9 (census of det5_long1; z 246). The even pin row
# FEU 6 384-446 and most of the others are bench channels (std_bench_channels).
_DET5_0908 = dict(
    dead_channels=((6, 64), (6, 66), (6, 217), (6, 219), (6, 221), (6, 223), (6, 225),
                   (6, 227), (6, 247), (6, 248), (6, 249), (6, 252), (6, 253), (6, 254),
                   (6, 320), (6, 322))
                  + tuple((6, c) for c in range(384, 447, 2)) + ((7, 254), (7, 281)),
    shorted_channels=(((6, 151), (6, 153)), ((6, 167), (6, 169)), ((6, 176), (6, 178)),
                      ((6, 193), (6, 195)), ((6, 209), (6, 211)), ((6, 236), (6, 238)),
                      ((6, 240), (6, 242)), ((7, 280), (7, 282))))


# det4 on the P1 plane, 12-8-26 series (FEU 6/7, det2 cabling minus c2/c7).
# Defects from the std_census of det4_long3 (first 10 h, 12-09): ONE dead-noisy
# pad (FEU 6 ch 153), no shorts, no flipped halves; weak-but-live 6:248/452/456,
# 7:261 kept. The P1 "bench" channels of _bench_dream (FEU 6 217-227, 384-446
# even, ...; dead on det2 AND det5) all respond normally on det4 (45/46 'ok'),
# so they were chamber-side, not bench: do not mask them here. Census plane z
# 244 (det2 fitted 246; 03 z-scan 242-243).
_DET4_1208_RUN = 'p2_det4_alignment_mesh_drift_scan_long_run_430_12-8-26'
_DET4_1208 = dict(
    det_name='P2_4', det_tag='det4', spark_channel='1:0',   # P2_4 mesh = CAEN 1 ch 0
    dead_connectors=(1, 2, 7, 10), plane_z=244.0, min_amp=0.0,
    dead_channels=((6, 153),),
    **_STD_V1)


# --------------------------------------------------------------------------- #
# Registry
# --------------------------------------------------------------------------- #
RUNS = {
    # First P2 detector-1 efficiency run (fetched 2026-07-01).
    'det1_long': _Config(
        'det1_long',
        run='p2_det1_long_run_6-30-26',
        sub_run='efficiency_long_run_p2_det1',
        det_name='P2_1',
        dead_connectors=(10,)),   # connector 10 disconnected on P2 det1

    # Second P2 detector-1 long efficiency run (fetched 2026-07-06), taken at a
    # single working point (mesh 440 V, drift 600 V) -- NOT an HV scan. Same
    # detector as det1_long; connectors 1 and 10 were both disconnected.
    'det1_long2': _Config(
        'det1_long2',
        run='p2_det1_long_run_7-4-26',
        sub_run='mesh_440V_drift_600V',
        det_name='P2_1',
        dead_connectors=(1, 10)),

    # Third P2 detector-1 long efficiency run (fetched 2026-07-08), same single
    # working point as det1_long2 (mesh 440 V, drift 600 V). Connectors 1 and
    # 10 still disconnected.
    'det1_long3': _Config(
        'det1_long3',
        run='p2_det1_long_run_7-7-26',
        sub_run='mesh_440V_drift_600V',
        det_name='P2_1',
        dead_connectors=(1, 10)),

    # Combined P2_1 + P2_2 long run 7-9-26 (10 h at mesh 430 V / drift 600 V,
    # drift gap 170 V), first run with detector 2 installed at p2_z. Data can
    # be fetched mid-run; products grow as the on-the-fly processor catches up.
    # One registry entry per detector, same run/sub_run:
    'det1_long4': _Config(
        'det1_long4',
        run='p2_det1_det2_long_run_mesh_scan_7-9-26',
        sub_run='long_run_mesh_430V_drift_600V',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:0',       # P2_1 mesh = CAEN card 1 ch 0
        dead_connectors=(1, 10)),  # same disconnections as det1_long2/3
    'det2_long1': _Config(
        'det2_long1',
        run='p2_det1_det2_long_run_mesh_scan_7-9-26',
        sub_run='long_run_mesh_430V_drift_600V',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:2',       # P2_2 mesh = CAEN card 1 ch 2
        # Connector 1 is physically disconnected from the detector; connectors
        # 8-10 sit on FEU 8, which is excluded from the run (crashes the DAQ).
        # Live readout = connectors 2-7 (deduced from track-hit correlation,
        # hit-level fit: scale 0.92, median residual 11 mm).
        dead_connectors=(1, 8, 9, 10),
        match_r=40.0,      # eff-vs-R plateau (12_validation knob test)
        plane_z=712.0),    # 03 z-scan fit; nominal p2_z would be 702

    # Mesh-HV scan tacked onto the 7-9-26 combined run: scan_mesh_<NNN>V
    # sub_runs, mesh 430->395 V in 5 V steps with the drift stepped in tandem
    # (drift gap fixed at 170 V). The long_run_mesh_430V sub_run is picked up
    # by find_subruns too and acts as a high-stats 430 V point.
    'det1_hvscan2': _Config(
        'det1_hvscan2',
        run='p2_det1_det2_long_run_mesh_scan_7-9-26',
        sub_run='hv_scan',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:0',
        dead_connectors=(1, 10)),
    'det2_hvscan1': _Config(
        'det2_hvscan1',
        run='p2_det1_det2_long_run_mesh_scan_7-9-26',
        sub_run='hv_scan',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:2',
        dead_connectors=(1, 8, 9, 10),   # see det2_long1
        match_r=40.0,
        plane_z=712.0),

    # det4 (P2_4, bulked 8-7-26 Alex+Enzo, first with the cleanest evac line)
    # at p1_z, FEUs 3+4 (connectors 2-9), mesh 1:0 / drift 1:1. 12 h long run
    # at mesh 480 V / drift 700 V, started 2026-07-15 22:42; the same run also
    # carries drift_scan_det4_* (drift 700->500, 50 V steps) and
    # mesh_scan_det4_* (mesh 480->405, 5 V steps, drift in tandem) sub_runs.
    'det4_long1': _Config(
        'det4_long1',
        run='p2_det4_long_run_drift_mesh_scan_7-15-26',
        sub_run='long_run_det4_480_700',
        det_name='P2_4',
        det_tag='det4',
        spark_channel='1:0',       # P2_4 mesh = CAEN card 1 ch 0
        dead_connectors=(1, 10),   # physically disconnected
        # Mesh 1:0 imon climbed from 2.2 h and CAEN tripped it at 5.72 h
        # (04:25 7-16); everything after is mesh-off noise. The run also has
        # a ~680 hits/event noise floor at ~18 ADC on every pad (stale
        # pedestals: do_pedestal_threshold_run=False), so only hits above
        # 100 ADC carry signal information.
        t_max_h=5.7,
        min_amp=100.0),

    # Stable window ONLY: mesh imon is quiet (~0.02 uA) until 2.2 h, then the
    # detector discharges continuously until the 5.72 h trip. This variant
    # keeps just the healthy hours (products land in <sub_run>_stable0-2.2h/).
    # NOTE: the m3 ray files for chunks 000-001 are empty on the DAQ, so there
    # are NO reference tracks before 2.56 h -> no alignment/efficiency here
    # unless the rays are reprocessed from the raw .fdf on rays_daplxa.
    'det4_long1_stable': _Config(
        'det4_long1_stable',
        run='p2_det4_long_run_drift_mesh_scan_7-15-26',
        sub_run='long_run_det4_480_700',
        det_name='P2_4',
        det_tag='det4',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        t_max_h=2.2,
        min_amp=100.0,
        out_tag='stable0-2.2h'),

    # det3+det4 simultaneous drift scan (7-16-26): one sub_run per point,
    # named drift_scan_det4_<mesh>_<drift>_det3_<mesh>_<drift>, 30 min each.
    # det4 mesh 450 V / drift 450..900; det3 mesh 420 V / drift 420..900.
    # The DAQ again ran with do_pedestal_threshold_run=False, so the ~18 ADC
    # noise floor covers every pad -> min_amp cut required (as det4_long1).
    # sub_run here is only the products directory (stage 16 loops sub_runs).
    # Initial (working-point) run of the 7-16 evening det3-mesh-scan session:
    # det3 at its drift-scan plateau (mesh 420 / drift 820), det4 at mesh 430 /
    # drift 830 (mesh raised vs the flat drift scan at 450... note 430<450 —
    # probing below the discharge threshold seen at 480 V). Same stale-pedestal
    # noise floor (do_pedestal_threshold_run=False) -> min_amp=100.
    'det3_initial1': _Config(
        'det3_initial1',
        run='p2_det3_mesh_scan_det4_initial_7-16-26',
        sub_run='initial_run_det3_420_820_det4_430_830',
        det_name='P2_3',
        det_tag='det3',
        spark_channel='1:2',
        dead_connectors=(1, 8, 9, 10),
        min_amp=0.0,      # reprocessed w/ real pedestals (thr ~28 ADC),
        **_STD_V1, **_DET3_0716),   # FEU6 ch321: 120-150 ADC oscillation, 55% of hits
    # det3 mesh scan of the same 7-16 evening run (mesh 345..420 in 5 V steps,
    # drift in tandem = mesh + 400). sub_run is only the products dir; stage 16
    # --scan mesh loops the mesh_scan_det3_* sub_runs. Same noisy pad 510.
    'det3_meshscan1': _Config(
        'det3_meshscan1',
        run='p2_det3_mesh_scan_det4_initial_7-16-26',
        sub_run='mesh_scan',
        det_name='P2_3',
        det_tag='det3',
        spark_channel='1:2',
        dead_connectors=(1, 8, 9, 10),
        match_r=40.0,
        min_amp=0.0,      # reprocessed w/ real pedestals (thr ~28 ADC)
        noisy_pads=(510,)),

    # 10h run at det3's working point (mesh 420 / drift 820), 7-17 05:56-15:57,
    # right after the descending mesh scan. Reprocessed with the 19H40 pedestal
    # (FEU-regex fix) -> min_amp 0. Same noisy pad 510 masked from centroids.
    'det3_final1': _Config(
        'det3_final1',
        run='p2_det3_mesh_scan_det4_initial_7-16-26',
        sub_run='final_run_det3_420_820',
        det_name='P2_3',
        det_tag='det3',
        spark_channel='1:2',
        dead_connectors=(1, 8, 9, 10),
        match_r=40.0,
        min_amp=0.0,
        noisy_pads=(510,)),

    # det1 (P2_1) repaired and re-installed at p2_z (det3's old slot) for the
    # 7-19-26 run: FEUs 6+7 with connectors 2-9 cabled (1 and 10 unbonded),
    # mesh on CAEN 1:2 / drift 1:3. 2 h initial run at mesh 430 / drift 740
    # (gap 310 V), then a descending mesh scan 430->355 V in 5 V steps with
    # the drift in tandem (drift = mesh + 310), 30 min per point. A fresh
    # pedestal run was taken at 00:21, 2 min before the run -> min_amp 0.
    'det1_initial1': _Config(
        'det1_initial1',
        run='p2_det1_long_run_mesh_scan_7-19-26',
        sub_run='initial_run_det1_430_740',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:2',
        # Connector 2 reads out nothing at the far plane (z~702, FEUs 6/7):
        # 98-100% of its pads have zero hits in every 7-19 det1 run
        # (verified 2026-08-12 on initial_run_det1_430_740). Same cabling as det1_long5.
        dead_connectors=(1, 2, 10),
        min_amp=0.0,
        **_STD_V1, **_DET1_0719),
    # Mesh scan of the same run; sub_run is only the products dir, stage 16
    # --scan mesh (and stage 11) loop the mesh_scan_det1_* sub_runs.
    'det1_meshscan1': _Config(
        'det1_meshscan1',
        run='p2_det1_long_run_mesh_scan_7-19-26',
        sub_run='mesh_scan',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:2',
        # Connector 2 reads out nothing at the far plane (z~702, FEUs 6/7):
        # 98-100% of its pads have zero hits in every 7-19 det1 run
        # (verified 2026-08-12 on mesh_scan_det1_430_740). Same cabling as det1_long5.
        dead_connectors=(1, 2, 10),
        min_amp=0.0,
        **_STD_V1, **_DET1_0719),

    'det4_initial1': _Config(
        'det4_initial1',
        run='p2_det3_mesh_scan_det4_initial_7-16-26',
        sub_run='initial_run_det3_420_820_det4_430_830',
        det_name='P2_4',
        det_tag='det4',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        min_amp=0.0),     # reprocessed w/ real pedestals (thr ~28 ADC)

    # det5 (bulked at CERN July 2026), installed 9-8-26 on the P1 (LOWER)
    # plane and cabled to FEUs 6/7 with connectors 1-8 in the usual
    # incremental order (c_1_bot -> FEU 6 slot 1); connectors 9 and 10 are not
    # connected. First sub_run of the 9-8-26 campaign: 2 h alignment run at the
    # operating point mesh 420 / drift 670 (drift gap 250 V). A fresh 200 V
    # pedestal was taken at the start of the session, so min_amp 0.
    'det5_initial1': _Config(
        'det5_initial1',
        run='p2_det5_alignment_mesh_drift_scan_9-8-26',
        sub_run='initial_run_det5_420_670',
        det_name='P2_5',
        det_tag='det5',
        spark_channel='1:0',
        dead_connectors=(9, 10),
        mask_gbr=MASK_GBR_CERN,    # bulked at CERN: 0.5 mm pillars on a 2 mm grid
        # 03 z-scan fits the plane ~14 mm above the nominal p1_z mounting
        # height (232 mm): 246 mm before the c8-top fix below, 245 mm after it
        # (FOM 1.9072, r_x 0.945, r_y 0.962) — stable, and 12's z-plateau is
        # flat to 0.1 pt across it. Registered like det2 (nominal 702 -> fitted
        # 712) so 04/06 project onto the measured plane, not the nominal one.
        plane_z=246.0,
        # Connector 8's TOP ribbon is cabled flipped: with the detector-wide
        # 'reverse' order its single-pad hits land a median 100 mm from the M3
        # impact, while all 15 other halves sit at 5-11 mm (c8 'bot' itself is
        # 4.8 mm). The hits are muon-like in amplitude and the tracks point at
        # connector 8's own footprint, so it is a channel permutation inside
        # that half — not noise, not a wrong connector, not M3 (whose chi2 and
        # NClus are identical for reco / mis-reco / no-hit rays).
        # 'linear' collapses it to 5.1 mm and takes the core sigma from
        # (9.9, 10.4) to (4.6, 4.6) mm and the Procrustes scale 0.922 -> 0.974.
        strategy_overrides={(8, 'top'): 'linear'},
        # Back to the 20 mm default now that c8-top is mapped correctly: the
        # 40 mm this run briefly used was compensating for that error's 100 mm
        # tail. At core sigma ~4.6 mm, 20 mm is ~4.3 sigma (>99.9% containment).
        min_amp=0.0,
        **_STD_V1, **_DET5_0908),

    # det5 24 h efficiency long run (9-9-26 10:33) at the point chosen from the
    # 9-8 mesh + drift scans: mesh 420 V / drift 820 V (drift gap 400 V,
    # E ~ 1333 V/cm) -- the top of the (never-plateaued) mesh turn-on, and the
    # best-timing end of the flat drift plateau. Single sub_run
    # long_run_det5_420_820. Same c8-top ribbon fix and fitted plane height as
    # det5_initial1; session pedestal -> min_amp 0. Fetched mid-run (the
    # on-the-fly processor lags the DAQ by ~1 chunk).
    'det5_long1': _Config(
        'det5_long1',
        run='p2_det5_long_run_9-9-26',
        sub_run='long_run_det5_420_820',
        det_name='P2_5',
        det_tag='det5',
        spark_channel='1:0',
        dead_connectors=(9, 10),
        mask_gbr=MASK_GBR_CERN,    # bulked at CERN: 0.5 mm pillars on a 2 mm grid
        plane_z=246.0,
        strategy_overrides={(8, 'top'): 'linear'},
        min_amp=0.0,
        **_STD_V1, **_DET5_0908),

    # det5 MESH scan (9-8-26 evening), taken right after the 2 h alignment run.
    # Mesh stepped 420 -> 350 V in 10 V steps with the drift moving in tandem
    # (drift = mesh + 250 V, so the drift gap is FIXED at 250 V and only the
    # amplification field changes), 30 min per point -> 8 points. sub_runs
    # mesh_scan_det5_<mesh>_<drift>; the sub_run here is only the products dir
    # (stage 16 --scan mesh, and stage 11, loop the mesh_scan_det5_* dirs).
    # Same session pedestal as det5_initial1 -> min_amp 0; same c8-top ribbon
    # fix and same fitted plane height.
    'det5_meshscan1': _Config(
        'det5_meshscan1',
        run='p2_det5_alignment_mesh_drift_scan_9-8-26',
        sub_run='mesh_scan',
        det_name='P2_5',
        det_tag='det5',
        spark_channel='1:0',
        dead_connectors=(9, 10),
        mask_gbr=MASK_GBR_CERN,    # bulked at CERN: 0.5 mm pillars on a 2 mm grid
        plane_z=246.0,
        strategy_overrides={(8, 'top'): 'linear'},
        min_amp=0.0,
        **_STD_V1, **_DET5_0908),

    # det5 DRIFT scan (9-8-26 night, 21:30 -> 01:34), after the mesh scan.
    # Mesh FIXED at 420 V, drift stepped 420 -> 820 V in 50 V steps (drift gap
    # 0 -> 400 V), 30 min per point -> 9 points. The first point (drift 420)
    # has ZERO drift field and is expected to be near-dead: it is kept as the
    # scan's own zero-field reference. sub_runs drift_scan_det5_420_<drift>;
    # the sub_run here is only the products dir (stage 16 --scan drift loops
    # them). Same pedestal / c8-top fix / plane height as det5_initial1.
    'det5_driftscan1': _Config(
        'det5_driftscan1',
        run='p2_det5_alignment_mesh_drift_scan_9-8-26',
        sub_run='drift_scan',
        det_name='P2_5',
        det_tag='det5',
        spark_channel='1:0',
        dead_connectors=(9, 10),
        mask_gbr=MASK_GBR_CERN,    # bulked at CERN: 0.5 mm pillars on a 2 mm grid
        plane_z=246.0,
        strategy_overrides={(8, 'top'): 'linear'},
        min_amp=0.0,
        **_STD_V1, **_DET5_0908),

    # det2 (P2_2) back on the bench 11-23-26, now on the P1 (LOWER) plane in
    # det5's slot: connectors 2-9 on det5's Dream slots (FEU 6 ch 1-8, then
    # FEU 7 ch 1-8), connectors 1 and 10 unplugged; HV on the P1 cables
    # mesh 1:0 / drift 1:1. Run series p2_det2_..._430_11-24-26 (started
    # 11-24 10:43): 1 h alignment at the operating point mesh 430 / drift 730
    # (gap 300 V; 440 V is det2's hard mesh cap -- it drew 5-6 uA there), mesh
    # scan 420 -> 340 V in 10 V steps at fixed 300 V gap, drift scan at mesh 430
    # from 430 -> 1000 V in 25 V steps. The DAQ hung with 0 events from the
    # 980 V point onwards (11-25 03:32), so drift_scan_det2_430_980/_1000 and
    # the long run carry no data and are not fetched. Session pedestal
    # (11-23 18:05, 200 V) -> min_amp 0. Mapping comes from run_config.json.
    'det2_initial2': _Config(
        'det2_initial2',
        run='p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26',
        sub_run='alignment_det2_430_730',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        plane_z=240.0,   # 03 z-scan on alignment_det2_430_730 (nominal 232; FOM 1.864)
        # Found 11-26 on det2_long_repos and confirmed here: connector 9 top is
        # flipped, FEU 6 even ch 384-446 are a dead pin row, and the same 13
        # dead-but-noisy pads fire 1.4-4.7x the median here too (see that key).
        strategy_overrides={(9, 'top'): 'linear'},
        dead_channels=(tuple((6, c) for c in range(384, 447, 2))
                       + tuple((6, c) for c in range(217, 228, 2))
                       + tuple((6, c) for c in range(246, 255, 2))
                       + ((7, 254), (7, 281))),
        # 8 shorted groups (waveform-identical, 11-26 crosstalk study; same on
        # 11-24): FEU6 48-51, 209/211, 236/238, 241/243; FEU7 271-273,
        # 338-340, 351/352, 353-355.
        shorted_channels=(((6, 48), (6, 49), (6, 50), (6, 51)), ((6, 209), (6, 211)),
                          ((6, 236), (6, 238)), ((6, 241), (6, 243)),
                          ((7, 271), (7, 272), (7, 273)), ((7, 338), (7, 339), (7, 340)),
                          ((7, 351), (7, 352)), ((7, 353), (7, 354), (7, 355))),
        dead_guard_mm=6.0,   # stage 30: dead-pad miss excess gone by ~6 mm (2 x 3 mm pointing)
        min_amp=0.0),
    'det2_meshscan2': _Config(
        'det2_meshscan2',
        run='p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26',
        sub_run='mesh_scan',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        plane_z=240.0,   # 03 z-scan on alignment_det2_430_730 (nominal 232; FOM 1.864)
        # Found 11-26 on det2_long_repos and confirmed here: connector 9 top is
        # flipped, FEU 6 even ch 384-446 are a dead pin row, and the same 13
        # dead-but-noisy pads fire 1.4-4.7x the median here too (see that key).
        strategy_overrides={(9, 'top'): 'linear'},
        dead_channels=(tuple((6, c) for c in range(384, 447, 2))
                       + tuple((6, c) for c in range(217, 228, 2))
                       + tuple((6, c) for c in range(246, 255, 2))
                       + ((7, 254), (7, 281))),
        # 8 shorted groups (waveform-identical, 11-26 crosstalk study; same on
        # 11-24): FEU6 48-51, 209/211, 236/238, 241/243; FEU7 271-273,
        # 338-340, 351/352, 353-355.
        shorted_channels=(((6, 48), (6, 49), (6, 50), (6, 51)), ((6, 209), (6, 211)),
                          ((6, 236), (6, 238)), ((6, 241), (6, 243)),
                          ((7, 271), (7, 272), (7, 273)), ((7, 338), (7, 339), (7, 340)),
                          ((7, 351), (7, 352)), ((7, 353), (7, 354), (7, 355))),
        dead_guard_mm=6.0,   # stage 30: dead-pad miss excess gone by ~6 mm (2 x 3 mm pointing)
        min_amp=0.0),
    'det2_driftscan2': _Config(
        'det2_driftscan2',
        run='p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26',
        sub_run='drift_scan',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        plane_z=240.0,   # 03 z-scan on alignment_det2_430_730 (nominal 232; FOM 1.864)
        # Found 11-26 on det2_long_repos and confirmed here: connector 9 top is
        # flipped, FEU 6 even ch 384-446 are a dead pin row, and the same 13
        # dead-but-noisy pads fire 1.4-4.7x the median here too (see that key).
        strategy_overrides={(9, 'top'): 'linear'},
        dead_channels=(tuple((6, c) for c in range(384, 447, 2))
                       + tuple((6, c) for c in range(217, 228, 2))
                       + tuple((6, c) for c in range(246, 255, 2))
                       + ((7, 254), (7, 281))),
        # 8 shorted groups (waveform-identical, 11-26 crosstalk study; same on
        # 11-24): FEU6 48-51, 209/211, 236/238, 241/243; FEU7 271-273,
        # 338-340, 351/352, 353-355.
        shorted_channels=(((6, 48), (6, 49), (6, 50), (6, 51)), ((6, 209), (6, 211)),
                          ((6, 236), (6, 238)), ((6, 241), (6, 243)),
                          ((7, 271), (7, 272), (7, 273)), ((7, 338), (7, 339), (7, 340)),
                          ((7, 351), (7, 352)), ((7, 353), (7, 354), (7, 355))),
        dead_guard_mm=6.0,   # stage 30: dead-pad miss excess gone by ~6 mm (2 x 3 mm pointing)
        min_amp=0.0),
    # det2 long run at 430/730 after REPOSITIONING (det2 had shifted out of the
    # M3 acceptance; the 11-25 13:56 run was stopped for that and is not used).
    # Started 11-25 17:30:42 with fresh pedestals (17:24, 200 V) -> min_amp 0.
    # The det2 mesh (1:0) TRIPPED at 11-26 01:07:36 (10 uA limit, sagged to
    # 110 V, powered off 01:08:06) and stayed off: trip = 7.615 h after run
    # start. t_max_h=7.58 drops everything from ~2 min before the trip (covers
    # the run-start -> first-trigger offset). Segments 007-010 (mesh off) were
    # deleted on rays; 000-006 fetched, 006 is cut by t_max_h.
    'det2_long_repos': _Config(
        'det2_long_repos',
        run='p2_det2_long_run_430_repositioned_11-25-26',
        sub_run='long_run_det2_430_730',
        det_name='P2_2',
        det_tag='det2',
        spark_channel='1:0',
        dead_connectors=(1, 10),
        plane_z=246.0,   # 34/35 slope fit with the trimmed alignment: 246.0 (was 240 from 03's FOM scan)
        t_max_h=7.58,    # mesh trip at 7.615 h (11-26 01:07:36)
        # Connector 9 top (FEU 7 ch 448-511) is cabled in the opposite order:
        # a ray over expected ch c fires ch ~959-c (mirror within the half),
        # so its whole edge row had 0% eff within 20 mm while firing normally.
        strategy_overrides={(9, 'top'): 'linear'},
        # Dead pin row: every EVEN channel 384-446 on FEU 6 (connector 5 bot),
        # 26 pads firing at ~10% of the median rate -> dropped as geometry.
        # Plus 13 dead-but-NOISY pads (core has_any 5-30%; they fire 300-1000x
        # at 40-70 ADC but ~never with a ray on their own pad, so they are noise
        # that also drags centroids): FEU 6 odd 217-227 + even 246-254 (conn 3
        # top), FEU 7 254 and 281. NOT dropped: weak pads FEU 6 452/456 and
        # FEU 7 261 (respond to rays on the pad at ~27% -> real gain defect).
        dead_channels=(tuple((6, c) for c in range(384, 447, 2))
                       + tuple((6, c) for c in range(217, 228, 2))
                       + tuple((6, c) for c in range(246, 255, 2))
                       + ((7, 254), (7, 281))),
        # 8 shorted groups (waveform-identical, 11-26 crosstalk study; same on
        # 11-24): FEU6 48-51, 209/211, 236/238, 241/243; FEU7 271-273,
        # 338-340, 351/352, 353-355.
        shorted_channels=(((6, 48), (6, 49), (6, 50), (6, 51)), ((6, 209), (6, 211)),
                          ((6, 236), (6, 238)), ((6, 241), (6, 243)),
                          ((7, 271), (7, 272), (7, 273)), ((7, 338), (7, 339), (7, 340)),
                          ((7, 351), (7, 352)), ((7, 353), (7, 354), (7, 355))),
        # 2026-11-27 alignment validation (stages 34/35, branch det2-cluster-align-pillar):
        # trimmed fit + slope-fitted plane z; with it the dead-border miss excess is
        # +14.6/+5.2/+2.9/+1.7/+0.7 % in 0.5 mm steps and gone by 2.5 mm (0.7 mm pointing),
        # so the guard drops 6 -> 2 mm, applied to the outer edge as well.
        # Was: plane_z 240, plain fit (scale 0.978), dead_guard 6 mm (backup of those
        # products: long_run_det2_430_730__v1_stage06_align_20261127/).
        dead_guard_mm=2.0,
        edge_guard_mm=2.0,
        fit_trim_mm=15.0,
        min_amp=0.0),

    # det1 DRIFT scan (7-19-26 afternoon), taken right after the mesh scan
    # settled on 415 V as the working point: mesh FIXED at 415 V, drift stepped
    # 415->965 V in 50 V steps (drift gap 0->550 V), 30 min per point. Probes
    # the drift-field response at fixed gain. sub_runs named
    # drift_scan_det1_415_<drift>; sub_run here is only the products dir (stage
    # 16 --scan drift loops them). Same 00:21 pedestal as det1_meshscan1 ->
    # min_amp 0. Fetched mid-run (processor lags the DAQ ~5-10 min/point).
    'det1_driftscan2': _Config(
        'det1_driftscan2',
        run='p2_det1_drift_scan_7-19-26',
        sub_run='drift_scan',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:2',
        # Connector 2 reads out nothing at the far plane (z~702, FEUs 6/7):
        # 98-100% of its pads have zero hits in every 7-19 det1 run
        # (verified 2026-08-12 on drift_scan_det1_415_615). Same cabling as det1_long5.
        dead_connectors=(1, 2, 10),
        min_amp=0.0,
        **_STD_V1, **_DET1_0719),

    # det1 24 h efficiency long run (7-19-26 19:24) at the working point chosen
    # from today's mesh + drift scans: mesh 415 V / drift 615 V (drift gap
    # 200 V, E ~ 667 V/cm) -- the timing-optimal AND efficiency-plateau point.
    # Single sub_run long_run_det1_415_615. Same 00:21 pedestal -> min_amp 0.
    # Fetched mid-run (products grow as the on-the-fly processor catches up).
    'det1_long5': _Config(
        'det1_long5',
        run='p2_det1_long_run_efficiency_7-19-26',
        sub_run='long_run_det1_415_615',
        det_name='P2_1',
        det_tag='det1',
        spark_channel='1:2',
        # Connector 2 added 2026-08-11: it reads out nothing. 101 of its 128
        # pads have ZERO hits and its median occupancy is 0, while connectors
        # 3-9 each have zero dead pads and a median of 464-706. The dead pads
        # form one contiguous strip (cy 23-117 mm across the full cx range) --
        # the grey band on the surface hitmap and the sharp dark region at
        # reference X > 160 mm on the efficiency map. Leaving it in scored
        # every track pointing at it as a miss and held the integrated
        # efficiency at 81.6% while the live area runs ~95-100%.
        # (det4_long2, same far plane and same FEUs 6/7, already lists it.)
        dead_connectors=(1, 2, 10),
        min_amp=0.0,
        **_STD_V1, **_DET1_0719),

    # det4 (P2_4) long run 7-20-26 21:56, now at the far plane (z=702) on FEUs
    # 6+7 (moved from p1_z/FEUs 3+4). Connectors 3,4,5,6,8,9 wired -> dead
    # (1,2,7,10). Mesh 410 / drift 610 V, mesh on CAEN 1:0. Fresh pedestal at
    # 21:53 (3 min before start) -> min_amp 0. Single sub_run
    # long_run_det4_410_610 (~10.4 h planned).
    'det4_long2': _Config(
        'det4_long2',
        run='p2_det4_long_run_7-20-26',
        sub_run='long_run_det4_410_610',
        det_name='P2_4',
        det_tag='det4',
        spark_channel='1:0',            # P2_4 mesh = CAEN card 1 ch 0
        dead_connectors=(1, 2, 7, 10),  # not wired this run
        min_amp=0.0,
        **_STD_V1, **_DET4_0720),

    'det3_driftscan1': _Config(
        'det3_driftscan1',
        run='p2_det3_det4_drift_scan_7-16-26',
        sub_run='drift_scan',
        det_name='P2_3',
        det_tag='det3',
        spark_channel='1:2',        # P2_3 mesh = CAEN card 1 ch 2
        # c_2..c_7 wired (FEU6: conns 2-5 both halves, FEU7: conns 6-7)
        dead_connectors=(1, 8, 9, 10),
        min_amp=0.0,
        **_STD_V1, **_DET3_0716),     # reprocessed w/ real pedestals (thr ~28 ADC)
    'det4_driftscan1': _Config(
        'det4_driftscan1',
        run='p2_det3_det4_drift_scan_7-16-26',
        sub_run='drift_scan',
        det_name='P2_4',
        det_tag='det4',
        spark_channel='1:0',        # P2_4 mesh = CAEN card 1 ch 0
        dead_connectors=(1, 10),
        min_amp=0.0),     # reprocessed w/ real pedestals (thr ~28 ADC)

    # det4 (P2_4) on the P1 plane in det2's place, same cabling as det2 minus
    # connectors 2 and 7 (unplugged: high current). Series 12-8-26 at mesh 430 /
    # drift 730: alignment 30 min, mesh scan 420->340 (10 V, drift in tandem),
    # drift scan 430->1000 (25 V), 24 h long run (started 12-09 03:43). Session
    # pedestal 12-08 10:14 (200 V) -> min_amp 0; mapping from run_config.json.
    # Defects and plane z: std_census of det4_long3 (see _DET4_1208).
    'det4_initial3': _Config('det4_initial3', run=_DET4_1208_RUN,
                             sub_run='alignment_det4_430_730', **_DET4_1208),
    'det4_meshscan3': _Config('det4_meshscan3', run=_DET4_1208_RUN,
                              sub_run='mesh_scan', **_DET4_1208),
    'det4_driftscan3': _Config('det4_driftscan3', run=_DET4_1208_RUN,
                               sub_run='drift_scan', **_DET4_1208),
    'det4_long3': _Config('det4_long3', run=_DET4_1208_RUN,
                          sub_run='long_run_det4_430_730', **_DET4_1208),

    # Fe55 mesh-HV scan of the SPS-telescope detectors on the banco bench
    # (7-18-26, banco_daplxa:/local/home/banco/P2_data/Fe55/runs/run_1):
    # det2 = P2_OUT (bulked 25-6-26, misaligned wall) and det3 = P2_MID
    # (bulked 2-7-26). NO M3 telescope here: the DREAM DAQ self-triggers on
    # the Fe55 source (TCM multiplicity), so none of the tracking/efficiency
    # stages apply -- the analysis is 18_fe55_spectra.py (per-event charge
    # spectrum + photopeak fit -> gain / resolution / rate vs mesh HV).
    # One sub_run per HV point, fe55_<NN>_mesh_out<V>_mid<V> (out = P2_OUT
    # mesh 420->365, mid = P2_MID mesh 510->455, both in 5 V steps with the
    # drifts stepped in tandem 700->645), 5 min per point. FEU 3 = P2_OUT,
    # FEU 4 = P2_MID, connectors 4-7 (both halves) each -- the channel table
    # is built from the run_config wiring, so no dead-connector drop needed.
    # Real pedestal/threshold run this time (do_pedestal_threshold_run=True).
    # burst_npads=0: in self-trigger mode with the source the per-event pad
    # multiplicity is naturally high (~12 hits/event on FEU 3 at 420 V), so
    # the cosmic burst veto would eat real events; HV spark veto still applies.
    'det2_fe55scan1': _Config(
        'det2_fe55scan1',
        run='p2_fe55_det2_det3_mesh_scan_7-18-26',
        sub_run='fe55_scan',
        det_name='P2_OUT',
        det_tag='det2',
        spark_channel='8:1',       # P2_OUT mesh = CAEN card 8 ch 1
        burst_npads=0),
    'det3_fe55scan1': _Config(
        'det3_fe55scan1',
        run='p2_fe55_det2_det3_mesh_scan_7-18-26',
        sub_run='fe55_scan',
        det_name='P2_MID',
        det_tag='det3',
        spark_channel='8:3',       # P2_MID mesh = CAEN card 8 ch 3
        burst_npads=0),

    # Mesh-HV scan (mesh 345->420 V in 5 V steps, drift = mesh + 180 V), one
    # sub_run per HV point (mesh_<NNN>V_drift_<MMM>V).
    'det1_hvscan': _Config(
        'det1_hvscan',
        run='p2_det1_mesh_hv_scan_7-2-26',
        sub_run='hv_scan',
        det_name='P2_1',
        # connectors 1 and 10 both disconnected during the HV scan
        dead_connectors=(1, 10)),
}


# --------------------------------------------------------------------------- #
# Minimal-cuts profile  (export P2_MINIMAL_CUTS=1)
# --------------------------------------------------------------------------- #
# The per-run cuts above were tuned against the PRE-August-2026 reconstruction.
# The mm_dream_reconstruction rebuild changed hit finding (matched-filter gate +
# CNS on by default, 3-6x more hits), so those thresholds cannot be assumed to
# carry over. This profile strips the tunable, data-quality cuts back to
# "keep everything" for a first look at the reprocessed data; the plots then
# tell us what each detector actually needs.
#
# RELAXED (set to keep-everything):
#   MIN_AMP -> 0        amplitude floor: keep every hit
#   NOISY_PADS -> ()    no hand-listed pad exclusions
#   HOT_PAD_RATIO -> 0  disable the automatic hot-pad drop
#   BURST_NPADS -> 0    disable the high-multiplicity burst veto
#   T_MIN_H/T_MAX_H     open the analysis time window (full run)
#
# DELIBERATELY KEPT (not data-quality cuts):
#   DEAD_CONNECTORS  physically disconnected channels. Keeping them in would
#                    count tracks pointing at absent electronics as misses and
#                    bias efficiency DOWN -- this is geometry, not a cut.
#   MATCH_R          track-hit match radius; set per plane (20 mm near /
#                    40 mm far) and scanned by 12_validation anyway.
#   SPARK_*          the pipeline already produces vetoed AND un-vetoed
#                    products, so the un-vetoed set is the minimal-cut view.
#   M3_CHI2_CUT / M3_MIN_NCLUS  already the loose end of the useful range
#                    (5.0 / 3); NClus>=3 is a correctness requirement, not a
#                    quality cut -- a 2-point fit is exact and carries a
#                    denormal chi2 that slips through any chi2 threshold.
#
# Configs with an OUT_TAG (windowed variants such as det4_long1_stable) are left
# untouched: a time window IS their purpose, and stripping it would just
# duplicate the parent run under a different name.
MINIMAL_CUT_FIELDS = {
    'MIN_AMP': 0.0,
    'NOISY_PADS': (),
    'HOT_PAD_RATIO': 0.0,
    'BURST_NPADS': 0,
    'T_MIN_H': None,
    'T_MAX_H': None,
}


def apply_minimal_cuts(runs=None, keep=()) -> list:
    """Relax the tunable data-quality cuts. Returns [(key, field, old, new)].

    `keep` names fields to leave at their registered values, so the profile can
    be walked back one cut at a time as the plots say which are needed. Set it
    from the shell with P2_MINIMAL_EXCEPT=FIELD[,FIELD...], e.g.

        P2_MINIMAL_CUTS=1 P2_MINIMAL_EXCEPT=HOT_PAD_RATIO

    which keeps the automatic hot-pad drop (a handful of oscillating pads can
    carry >50% of a run's hits and pin the charge-weighted centroid) while
    leaving MIN_AMP at 0 so the genuine low-amplitude population recovered by
    the 2026-08 reconstruction is kept.
    """
    keep = set(keep)
    changed = []
    for key, cfg in (runs or RUNS).items():
        if cfg.OUT_TAG:                      # windowed variant: leave as-is
            continue
        for field, new in MINIMAL_CUT_FIELDS.items():
            if field in keep:
                continue
            old = getattr(cfg, field)
            if old != new:
                changed.append((key, field, old, new))
            setattr(cfg, field, new)
    return changed


MINIMAL_CUTS = bool(os.environ.get('P2_MINIMAL_CUTS'))
MINIMAL_KEEP = tuple(f.strip() for f in
                     os.environ.get('P2_MINIMAL_EXCEPT', '').split(',') if f.strip())
if MINIMAL_CUTS:
    MINIMAL_CUT_CHANGES = apply_minimal_cuts(keep=MINIMAL_KEEP)
else:
    MINIMAL_CUT_CHANGES = []

# --------------------------------------------------------------------------- #
# Hot-pad ratio override  (export P2_HOT_PAD_RATIO=3.0)
# --------------------------------------------------------------------------- #
# hot_pad_mask's own docstring notes that genuine pads stay within ~2-3x of the
# median, so the shipped 5.0 is conservative. On det1 7-19 it left pads 703 and
# 705 (4.3x and 4.9x median) unmasked -- just under threshold. They carry only
# 1.0% of the hits, so they barely move the efficiency, but they set the linear
# colour scale of the surface hitmap to ~5x the median and squash the real
# structure into the bottom of the range.
#
# The occupancy distribution is cleanly bimodal here: 4.3-4.9x for the two bad
# pads, then nothing above 2.2x. Any threshold in 2.5-4.0 separates them
# identically, so 3.0 sits mid-gap and is robust to run-to-run fluctuation.
#
# Note 702 (already masked at 5.4x), 703 and 705 are neighbours -- a localised
# cluster, not three independent pads.
HOT_PAD_RATIO_OVERRIDE = os.environ.get('P2_HOT_PAD_RATIO')
if HOT_PAD_RATIO_OVERRIDE:
    _r = float(HOT_PAD_RATIO_OVERRIDE)
    for _cfg in RUNS.values():
        if not _cfg.OUT_TAG:
            _cfg.HOT_PAD_RATIO = _r


# --------------------------------------------------------------------------- #
# Run keys registered as data (detector_db/runs/<key>.json), STD-QA v1
# --------------------------------------------------------------------------- #
# A new chamber does not need a Python edit: `p2db.py register-run` writes a JSON file, and get_config()
# falls back to it for keys that are not in RUNS above (the RUNS entries always win, so no existing key
# changes). `p2db.py accept-defects` adds the reviewed std_census defect list to the same file.
DB_RUNS_DIR = os.path.join(REPO_ROOT, 'detector_db', 'runs')
# The standard profile for new keys: the settings validated on det2_long_repos (27 Nov 2026, stage 37):
# trimmed alignment, 2 mm guards at dead tiles and at the outer edge, 20 mm cluster link.
STD_PROFILE = dict(fit_trim_mm=15.0, dead_guard_mm=2.0, edge_guard_mm=2.0, cluster_link_mm=20.0)
MASKS = {'saclay_v1': MASK_GBR_PATH, 'cern': MASK_GBR_CERN, 'v3b_final': MASK_GBR_V3B_FINAL}


def _config_from_json(key):
    path = os.path.join(DB_RUNS_DIR, f'{key}.json')
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        d = json.load(f)
    kw = dict(STD_PROFILE) if d.get('profile', 'std-v1') == 'std-v1' else {}
    kw.update(d.get('config', {}))
    if 'mask' in d:
        kw['mask_gbr'] = MASKS[d['mask']]
    de = d.get('defects', {})
    kw.setdefault('dead_connectors', tuple(de.get('dead_connectors', ())))
    kw.setdefault('dead_channels', tuple(tuple(x) for x in de.get('dead_channels', ())))
    kw.setdefault('shorted_channels', tuple(tuple(tuple(x) for x in g) for g in de.get('shorted_channels', ())))
    kw.setdefault('noisy_pads', tuple(de.get('noisy_pads', ())))
    so = de.get('strategy_overrides', {})
    kw.setdefault('strategy_overrides', {(int(k.split(',')[0]), k.split(',')[1]): v for k, v in so.items()})
    cfg = _Config(key, run=d['run'], sub_run=d['sub_run'], det_name=d['det_name'],
                  det_tag=d.get('det_tag'), **kw)
    cfg.DB_RUN_FILE = path
    cfg.PROFILE = d.get('profile', 'std-v1')
    return cfg


def all_keys():
    """Every run key: the Python RUNS and the JSON-registered runs of detector_db/runs/."""
    import glob as _g
    js = [os.path.splitext(os.path.basename(p))[0] for p in sorted(_g.glob(os.path.join(DB_RUNS_DIR, '*.json')))]
    return list(RUNS) + [k for k in js if k not in RUNS]


def get_config(key=None) -> _Config:
    key = key or DEFAULT_RUN
    if key not in RUNS:
        cfg = _config_from_json(key)
        if cfg is None:
            raise KeyError(f'Unknown run key {key!r}. Known: {sorted(RUNS)} '
                           f'(+ {DB_RUNS_DIR}/*.json)')
        RUNS[key] = cfg
    return RUNS[key]


def config_from_argv() -> _Config:
    """First CLI arg (if present and a known key) selects the run."""
    key = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('-') \
        else DEFAULT_RUN
    return get_config(key)


if __name__ == '__main__':
    for k in RUNS:
        c = get_config(k)
        print(c)
        print('  run_config :', c.run_config_path,
              '(exists)' if os.path.isfile(c.run_config_path) else '(MISSING)')
        print('  hits_dir   :', c.combined_hits_dir,
              '(exists)' if os.path.isdir(c.combined_hits_dir) else '(MISSING)')
        print('  map_csv    :', c.MAP_CSV_PATH,
              '(exists)' if os.path.isfile(c.MAP_CSV_PATH) else '(MISSING)')
