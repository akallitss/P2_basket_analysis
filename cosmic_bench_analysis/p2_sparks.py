#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p2_sparks.py

Flag HV sparks on the P2 mesh from hv_monitor.csv and turn them into an
event-level veto that every analysis stage can apply.

Signal
------
The P2 amplification mesh is a single CAEN HV channel (cfg.SPARK_CHANNEL, e.g.
'1:0' at 420 V). A spark is a micro-discharge across the gap: it shows up as a
brief spike in the monitored current `imon` (and, for a hard discharge, a dip in
`vmon`), while the crate keeps the channel powered. Baseline imon on this mesh is
~0.07 uA; sparks reach several uA up to the ISet compliance (~10 uA). We flag a
sample as spark-like when imon >= cfg.SPARK_IMON_THR (default 2 uA, well above
the ~0.14 uA 90th-percentile baseline), then group consecutive spark samples
into spark *intervals* (one physical discharge / burst).

Time alignment
--------------
hv_monitor.csv carries wall-clock timestamps sampled every ~2 s. DAQ hits carry
`trigger_timestamp_ns`, which runs continuously across the combined-hits files
from 0 at run start. The HV monitor also starts at run start, so both share a
common t=0: HV time = (timestamp - timestamp[0]) in seconds equals event time =
trigger_timestamp_ns / 1e9. (Verified: the two spans agree to ~0.3 %.)

Veto
----
Each spark interval [t_start, t_end] is padded by cfg.SPARK_GUARD_BEFORE (clock
skew) and cfg.SPARK_GUARD_AFTER (post-spark recovery, during which the detector
response is degraded); overlapping padded intervals are merged. `apply_veto`
drops every event whose trigger time falls inside a vetoed interval, so sparks
are removed identically from every stage. `live_fraction` reports the surviving
live-time for efficiency normalisation.

Burst veto
----------
P2-internal discharges the mesh current misses appear in the DAQ as *burst
events* where tens of pads fire at once (real muon clusters are 1-3 pads,
median 1). Both `apply` and `vetoed_ids_from_hits` additionally veto events
with >= cfg.BURST_NPADS hits (default 20); the count of bursts found is kept in
`last_burst_events` for stage printouts.

Typical use in a stage
----------------------
    sp = p2_sparks.SparkVeto.from_cfg(cfg)          # detect + build intervals
    hits, n_removed = sp.apply(hits)                # drop spark-time events
    print(sp.summary())                             # text block for the log
"""

import numpy as np
import pandas as pd

# numpy 2.x renamed trapz -> trapezoid
_trapz = getattr(np, 'trapezoid', getattr(np, 'trapz', None))


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def load_hv(hv_csv, channel):
    """Load hv_monitor.csv for one channel. Returns a DataFrame with columns
    t (seconds since the first sample), imon [uA], vmon [V], power (0/1)."""
    df = pd.read_csv(hv_csv)
    ts = pd.to_datetime(df['timestamp'])
    out = pd.DataFrame({
        't': (ts - ts.iloc[0]).dt.total_seconds().to_numpy(),
        'imon': df[f'{channel} imon'].to_numpy(dtype=float),
        'vmon': df[f'{channel} vmon'].to_numpy(dtype=float),
        'power': df[f'{channel} power'].to_numpy(dtype=float),
    })
    return out


# --------------------------------------------------------------------------- #
# Spark detection
# --------------------------------------------------------------------------- #
def detect_sparks(hv, i_thr, merge_gap=6.0):
    """Group consecutive over-threshold mesh samples into spark intervals.

    hv        : DataFrame from load_hv (needs t, imon).
    i_thr     : imon threshold [uA].
    merge_gap : samples separated by <= this [s] are treated as one spark burst
                (default 6 s ~ up to two missed 2 s samples).

    Returns a DataFrame, one row per spark, with columns:
        t_start, t_end, t_peak, dur, peak_imon, charge (uA*s = uC), n_samples.
    """
    t = hv['t'].to_numpy()
    im = hv['imon'].to_numpy()
    spark = im >= i_thr
    if not spark.any():
        return pd.DataFrame(columns=['t_start', 't_end', 't_peak', 'dur',
                                     'peak_imon', 'charge', 'n_samples'])

    # index runs of consecutive over-threshold samples
    idx = np.flatnonzero(spark)
    breaks = np.flatnonzero(np.diff(idx) > 1)
    starts = np.concatenate([[idx[0]], idx[breaks + 1]])
    ends = np.concatenate([idx[breaks], [idx[-1]]])           # inclusive

    # merge runs whose time gap is within merge_gap (one flickering discharge)
    groups = [[starts[0], ends[0]]]
    for s, e in zip(starts[1:], ends[1:]):
        if t[s] - t[groups[-1][1]] <= merge_gap:
            groups[-1][1] = e
        else:
            groups.append([s, e])

    rows = []
    for s, e in groups:
        tt, ii = t[s:e + 1], im[s:e + 1]
        pk = int(np.argmax(ii))
        charge = float(_trapz(ii, tt)) if len(tt) > 1 else float(ii[0] * 2.0)
        rows.append({
            't_start': float(tt[0]), 't_end': float(tt[-1]),
            't_peak': float(tt[pk]), 'dur': float(tt[-1] - tt[0]),
            'peak_imon': float(ii[pk]), 'charge': charge,
            'n_samples': int(len(tt)),
        })
    return pd.DataFrame(rows, columns=['t_start', 't_end', 't_peak', 'dur',
                                       'peak_imon', 'charge', 'n_samples'])


# --------------------------------------------------------------------------- #
# Veto intervals
# --------------------------------------------------------------------------- #
def veto_intervals(sparks, guard_before, guard_after):
    """Pad each spark by (guard_before, guard_after) and merge overlaps.
    Returns a sorted list of (lo, hi) run-time intervals [s]."""
    if len(sparks) == 0:
        return []
    lo = sparks['t_start'].to_numpy() - guard_before
    hi = sparks['t_end'].to_numpy() + guard_after
    order = np.argsort(lo)
    lo, hi = lo[order], hi[order]
    merged = [[lo[0], hi[0]]]
    for a, b in zip(lo[1:], hi[1:]):
        if a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [(float(a), float(b)) for a, b in merged]


def _in_intervals(t, intervals):
    """Boolean mask: is each t [s] inside any (lo, hi) interval?"""
    mask = np.zeros(len(t), dtype=bool)
    for lo, hi in intervals:
        mask |= (t >= lo) & (t <= hi)
    return mask


# --------------------------------------------------------------------------- #
# Convenience wrapper
# --------------------------------------------------------------------------- #
class SparkVeto:
    """Detected sparks + veto intervals for one run, ready to apply to hits."""

    def __init__(self, hv, sparks, intervals, channel, i_thr,
                 guard_before, guard_after, burst_npads=20):
        self.hv = hv
        self.sparks = sparks
        self.intervals = intervals
        self.channel = channel
        self.i_thr = i_thr
        self.guard_before = guard_before
        self.guard_after = guard_after
        self.t_run = float(hv['t'].max()) if len(hv) else 0.0
        # P2-internal discharges invisible to the mesh current: burst events
        # where >= burst_npads pads fire at once (muon clusters are 1-3 pads).
        self.burst_npads = burst_npads
        self.last_burst_events = 0     # bursts found by the last apply/ids call

    @classmethod
    def from_cfg(cls, cfg):
        """Veto for the run's own hv_monitor.csv, restricted to the analysis
        window cfg.T_MIN_H/T_MAX_H (hours since run start = HV t=0, see the
        module docstring) so spark counts, rates and live time describe the
        same period as the hits (18 Dec 2026: det6 sparks/h had included the
        charging-up after t_max_h and the trip)."""
        return cls.from_csv(cfg.hv_monitor_csv, cfg,
                            t_min_h=getattr(cfg, 'T_MIN_H', None),
                            t_max_h=getattr(cfg, 'T_MAX_H', None))

    @classmethod
    def from_csv(cls, hv_csv, cfg, t_min_h=None, t_max_h=None):
        """Build a veto from an explicit hv_monitor.csv path using cfg's spark
        parameters (for multi-subrun scans, each with its own HV monitor).
        t_min_h/t_max_h keep only that window of the HV record (t stays
        relative to the first sample, so event times still line up)."""
        hv = load_hv(hv_csv, cfg.SPARK_CHANNEL)
        if t_min_h is not None:
            hv = hv[hv['t'] >= t_min_h * 3600.0].reset_index(drop=True)
        if t_max_h is not None:
            hv = hv[hv['t'] <= t_max_h * 3600.0].reset_index(drop=True)
        sparks = detect_sparks(hv, cfg.SPARK_IMON_THR)
        intervals = veto_intervals(sparks, cfg.SPARK_GUARD_BEFORE,
                                   cfg.SPARK_GUARD_AFTER)
        return cls(hv, sparks, intervals, cfg.SPARK_CHANNEL, cfg.SPARK_IMON_THR,
                   cfg.SPARK_GUARD_BEFORE, cfg.SPARK_GUARD_AFTER,
                   burst_npads=getattr(cfg, 'BURST_NPADS', 20))

    # -- veto application --------------------------------------------------- #
    @property
    def vetoed_seconds(self):
        return float(sum(hi - lo for lo, hi in self.intervals))

    def live_fraction(self):
        if self.t_run <= 0:
            return 1.0
        return max(0.0, 1.0 - self.vetoed_seconds / self.t_run)

    def event_mask(self, trigger_ns):
        """Boolean 'keep' mask for an array of trigger_timestamp_ns."""
        t = np.asarray(trigger_ns, dtype=float) / 1e9
        return ~_in_intervals(t, self.intervals)

    def _burst_ids(self, df, id_col='eventId'):
        """Set of eventIds with >= burst_npads hits in df (discharge bursts)."""
        if not self.burst_npads or id_col not in df.columns or not len(df):
            return set()
        n = df.groupby(id_col).size()
        return set(n[n >= self.burst_npads].index.astype(int))

    def apply(self, df, ts_col='trigger_timestamp_ns', id_col='eventId'):
        """Return (kept_df, n_removed_rows), dropping rows in a spark window
        and rows of discharge-like burst events (>= burst_npads pads at once)."""
        keep = np.ones(len(df), dtype=bool)
        if self.intervals and ts_col in df.columns:
            keep &= self.event_mask(df[ts_col].to_numpy())
        burst = self._burst_ids(df, id_col)
        self.last_burst_events = len(burst)
        if burst:
            keep &= ~df[id_col].isin(burst).to_numpy()
        if keep.all():
            return df, 0
        return df[keep].copy(), int((~keep).sum())

    def vetoed_event_ids(self, df, ts_col='trigger_timestamp_ns',
                         id_col='eventId'):
        """Set of eventIds that fall inside a spark window (for id-based cuts)."""
        if not self.intervals or ts_col not in df.columns:
            return set()
        bad = ~self.event_mask(df[ts_col].to_numpy())
        return set(df.loc[bad, id_col].astype(int))

    def vetoed_ids_from_hits(self, hits_dir, feus, min_amp=0.0, m3_dir=None):
        """Return the set of eventIds inside a spark window (plus burst events).
        Used by stages that cut by eventId (e.g. efficiency, which must drop the
        same events from both the M3 ray list and the P2 centroids).

        Event times come from the combined-hits files AND from the M3 tracking
        files, which hold every trigger. Until 17 Dec 2026 only the hits files
        were read: a spark-time event WITHOUT a P2 hit was never vetoed and
        stayed in the denominator as a miss (det6 at 410 V: 0.76 instead of
        0.82). evttime is trigger_timestamp_ns/10, the same clock.

        m3_dir: default = the m3_tracking_root next to hits_dir; False = hits
        files only (the old, biased behaviour, for comparisons).

        min_amp (pass cfg.MIN_AMP): count burst pads only above this amplitude.
        Without it, a stale-pedestal noise floor (hundreds of ~threshold hits
        per event on every pad) makes EVERY event a >= burst_npads 'burst'."""
        import glob
        import os
        import uproot
        if not self.intervals and not self.burst_npads:
            return set()
        feu_set = set(feus)
        branches = ['eventId', 'trigger_timestamp_ns', 'feu']
        if min_amp:
            branches.append('amplitude')
        ids = set()
        if self.intervals and m3_dir is not False:
            ids.update(self._spark_ids_from_m3(
                m3_dir or os.path.join(os.path.dirname(os.path.normpath(hits_dir)),
                                       'm3_tracking_root')))
        n_burst = 0
        for fp in sorted(glob.glob(os.path.join(hits_dir, '*.root'))):
            a = uproot.open(f'{fp}:hits').arrays(branches, library='pd')
            a = a[a['feu'].isin(feu_set)]
            if min_amp:
                a = a[a['amplitude'] >= min_amp]
            if self.intervals:
                bad = ~self.event_mask(a['trigger_timestamp_ns'].to_numpy())
                ids.update(a.loc[bad, 'eventId'].astype(int).tolist())
            burst = self._burst_ids(a)
            n_burst += len(burst)
            ids.update(burst)
        self.last_burst_events = n_burst
        return ids

    def _spark_ids_from_m3(self, m3_dir):
        """eventIds of ALL triggers (with or without P2 hits) in a spark window."""
        import glob
        import os
        import uproot
        files = sorted(glob.glob(os.path.join(m3_dir, '*.root')))
        if not files:
            print(f'[p2_sparks] WARNING: no M3 files in {m3_dir}: spark-time events '
                  'without P2 hits are NOT vetoed (efficiency biased low)')
        ids = set()
        for fp in files:
            a = uproot.open(f'{fp}:T').arrays(['evn', 'evttime'], library='np')
            bad = ~self.event_mask(a['evttime'].astype(float) * 10.0)
            ids.update(a['evn'][bad].astype(int).tolist())
        return ids

    # -- reporting ---------------------------------------------------------- #
    def summary(self):
        n = len(self.sparks)
        rate = n / (self.t_run / 3600.0) if self.t_run > 0 else 0.0
        lines = [
            f'HV spark veto  (channel {self.channel}, imon>={self.i_thr:g} uA)',
            f'  run duration        : {self.t_run/3600:.2f} h ({self.t_run:.0f} s)',
            f'  sparks detected     : {n}  ({rate:.1f} / h)',
            f'  guard window        : -{self.guard_before:g} / +{self.guard_after:g} s',
            f'  vetoed live-time    : {self.vetoed_seconds:.0f} s '
            f'({100*(1-self.live_fraction()):.2f}% of run)',
        ]
        if n:
            lines.append(f'  peak imon (max)     : {self.sparks["peak_imon"].max():.2f} uA')
            lines.append(f'  total spark charge  : {self.sparks["charge"].sum():.1f} uC')
        if self.burst_npads:
            lines.append(f'  burst veto          : events with >= {self.burst_npads} '
                         'pads (P2-internal discharges, applied per stage)')
        return '\n'.join(lines)
