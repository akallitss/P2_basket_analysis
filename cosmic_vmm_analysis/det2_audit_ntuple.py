#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Per-muon table of the VMM cosmic stand for the det2 missed-muon audit (29 Nov 2026).

Same selection and classes as muon_funnel.py (scintillator coincidence, clean time-group tags in the two other chambers,
straight line to the probe, pointing radius / edge margin / paddle cut), but instead of counts it writes ONE ROW PER
TAGGED MUON AND PROBE with everything needed to ask afterwards where a missed muon went:

  run, chunk, probe (3 = P2_IN, 2 = P2_MID, 1 = P2_OUT), ts (scintillator time, ns, SRS clock), wall (epoch s)
  tag A / B: x, y, time - ts, number of pads, largest ADC, summed ADC
  prediction px, py (pad frame of the probe, incl. the chunk's median offset), slopes tx, ty (mm / mm)
  nearest pad: chip, channel, centre, live flag, distance; paddle miss (mm and in sigmas), unphys, in_margin
  cls / cls_off: funnel class in the scintillator window and in the same window shifted by --offset
  dn: distance of the nearest live probe hit 140-310 ns after the scintillator; dn_tag: the same in the tag window
  dead-time context of the predicted chip / channel: time since their previous hit before ts + lo, chip hits in the
  10 us and 1 ms before, hits of each chamber within -200..+600 ns
  sc_adc: ADC of the scintillator-coincidence hit
  and, in flat arrays indexed by h_i0:h_i1, EVERY hit of the probe chamber within --hit-lo..--hit-hi ns of the
  scintillator (x, y, t - ts, ADC, chip, channel, live, over-threshold flag). Hits with the over-threshold flag 0
  (VMM neighbour read-out) are read as well and kept only in these arrays (flag 0); the classes use flag 1 only, as the
  funnel does.

Assumptions written into the output ('meta'): efficiency_tp.py parameters of every chunk json (map, gap, burst,
max_tag, cluster_r, fid_r, win), pointing json (probe_r, margin), paddle fit and cut, z planes 320 / 630 / 940 mm.

Usage: det2_audit_ntuple.py EFF_JSON [EFF_JSON ...] --out OUT.npz --pointing P.json --paddles FIT.json --paddle-cut 3
"""
import argparse
import json
import struct
import sys

import numpy as np

import orientation_check as O
from coincidence_check import gray, SRS_TICK_NS
from efficiency_tp import DET, split_groups, Z
from muon_funnel import Chamber, RING, TAGS, NAME, paddle_miss, paddle_miss_norm
from straight_track_rate import parse_veto
from spark_veto import first_packet_epoch

CLS = ['unphysical', 'outside_area', 'dead_pad', 'probe_silent', 'probe_far', 'probe_near_late', 'found']
CODE = {c: i for i, c in enumerate(CLS)}


def read_all(path, state):
    """as coincidence_check.read_times, but every hit word (over-threshold flag returned), with ADC."""
    out = []
    with open(path, 'rb', buffering=16 << 20) as f:
        head = f.read(12)
        if len(head) < 12 or struct.unpack('<I', head[8:12])[0] != 0x1A2B3C4D:
            raise SystemExit(f'{path}: not a little-endian pcapng')
        f.seek(0)
        while True:
            hdr = f.read(8)
            if len(hdr) < 8:
                break
            bt, bl = struct.unpack('<II', hdr)
            body = f.read(bl - 8)
            if len(body) < bl - 8:
                break
            if bt != 6:
                continue
            caplen = struct.unpack('<I', body[12:16])[0]
            data = body[20:20 + caplen]
            off = 14
            if data[12:14] == b'\x81\x00':
                off = 18
            elif data[12:14] != b'\x08\x00':
                continue
            if len(data) < off + 28 or data[off + 9] != 17:
                continue
            p = data[off + (data[off] & 0x0F) * 4 + 8:]
            if len(p) < 22 or p[4:7] != b'VM3':
                continue
            nw = (len(p) - 22 + 5) // 6
            b = np.frombuffer(p, dtype=np.uint8, count=6 * nw, offset=16).reshape(-1, 6).astype(np.int64)
            d1 = ((b[:, 0] << 24) | (b[:, 1] << 16) | (b[:, 2] << 8) | b[:, 3])
            d2 = ((b[:, 4] << 8) | b[:, 5])
            ishit = (d2 & 0x8000) != 0
            hv = ((d1 >> 22) & 0x1F).astype(np.int64)
            mid = ((d2 >> 10) & 0x1F).astype(np.int64)
            msrs = (d1 << 10) | (d2 & 0x3FF)
            sel = ishit
            pos_h = np.nonzero(sel)[0]
            srs_h = np.zeros(len(pos_h), dtype=np.float64)
            for vv in np.unique(np.concatenate([hv[pos_h], mid[~ishit]])):
                mpos = np.nonzero((~ishit) & (mid == vv))[0]
                hmask = hv[pos_h] == vv
                if hmask.any():
                    k = np.searchsorted(mpos, pos_h[hmask]) - 1
                    base = state.get(int(vv), 0)
                    vals = np.where(k >= 0, msrs[mpos][np.maximum(k, 0)] if len(mpos) else base, base)
                    srs_h[hmask] = vals
                if len(mpos):
                    state[int(vv)] = int(msrs[mpos[-1]])
            if not sel.any():
                continue
            offs = ((d1[sel] >> 27) & 0x1F).astype(np.int64)
            offs = np.where(offs < 16, offs, offs - 32)
            bcid = gray((d1[sel] & 0xFFF))
            tdc = (d2[sel] & 0xFF).astype(np.float64)
            chip = ((offs * 4096 + bcid + 1) * 22.5) - tdc * 60.0 / 255.0
            v = hv[sel]
            t = srs_h * SRS_TICK_NS + chip
            ok = srs_h > 0
            out.append((v[ok], t[ok], ((d2[sel] >> 8) & 0x3F)[ok].astype(np.int64),
                        ((d1[sel] >> 12) & 0x3FF)[ok].astype(np.int64), ((d2[sel] >> 14) & 1)[ok].astype(np.int64)))
    return out, first_packet_epoch(path)


def load_all(files):
    state = {}
    cols = [[] for _ in range(5)]
    anchors = []
    for p in files.split(','):
        recs, t_first = read_all(p, state)
        tmin = min((r[1].min() for r in recs if len(r[1])), default=None)
        if tmin is not None and t_first is not None:
            anchors.append((float(tmin), t_first))
        for r in recs:
            for i in range(5):
                cols[i].append(r[i])
    V, T, C, A, F = (np.concatenate(c) for c in cols)
    o = np.argsort(T, kind='stable')
    return V[o].astype(int), T[o], C[o].astype(int), A[o].astype(int), F[o].astype(int), anchors


def chan_times(v, c, t):
    key = v * 64 + c
    o = np.argsort(key, kind='stable')
    ks, st = np.unique(key[o], return_index=True)
    en = list(st[1:]) + [len(o)]
    to = t[o]
    return {int(k): to[s0:e0] for k, s0, e0 in zip(ks, st, en)}


def prev_dt(tt, t):
    """time from the last entry of sorted tt before t to t (inf if none)."""
    if tt is None or not len(tt):
        return np.inf
    k = np.searchsorted(tt, t) - 1
    return float(t - tt[k]) if k >= 0 else np.inf


def one_chunk(path, a, rows, hits, meta):
    J = json.load(open(path))
    p = J['params']
    X, Y = O.Mapper(p['conn_shift']).xy_table(O.parse_orders(p['order']))
    V0, T0, C0, A0, F0, anchors = load_all(p['files'])
    m1 = F0 == 1
    V, T, C, A = V0[m1], T0[m1], C0[m1], A0[m1]
    counts = np.zeros((32, 64), int)
    np.add.at(counts, (V, C), 1)
    live = np.isfinite(X) & (counts >= p['min_hits'])
    for v in {int(v) for v in str(p['dead_vmm']).split(',') if v}:
        live[v] = False
    vmask = np.zeros((32, 64), bool)
    for v, c in parse_veto(p['veto']):
        live[v, c] = False
        vmask[v, c] = True
    g = split_groups(T, p['gap'])
    burst_hit = np.bincount(g)[g] > p['burst']
    CH = {d: Chamber(d, V, T, C, A, X, Y, live, vmask[V, C], burst_hit, p) for d in (3, 2, 1)}
    # all hit words (both flags) per chamber, time-ordered, for the wide hit arrays
    ALL = {}
    for d in (3, 2, 1):
        m = DET[V0] == d
        ALL[d] = (T0[m], V0[m], C0[m], A0[m], F0[m])
    CT = {d: chan_times(CH[d].v, CH[d].c, CH[d].t) for d in (3, 2, 1)}
    CHIPT = {}
    for d in (3, 2, 1):
        for v in np.unique(CH[d].v):
            CHIPT[int(v)] = CH[d].t[CH[d].v == v]
    pads = {}
    for d in (3, 2, 1):
        vv, cc = np.nonzero(np.isfinite(X))
        k = DET[vv] == d
        pads[d] = (X[vv[k], cc[k]], Y[vv[k], cc[k]], vv[k], cc[k], live[vv[k], cc[k]])
    sv, sc = map(int, p['scint_ch'].split(':'))
    ms = (V == sv) & (C == sc)
    ts_s, adc_s = T[ms], A[ms]
    o = np.argsort(ts_s, kind='stable')
    ts_s, adc_s = ts_s[o], adc_s[o]
    keep = (ts_s > T[0] + 1e4) & (ts_s < T[-1] - 1e4)
    ts_all, adc_all = ts_s[keep], adc_s[keep]
    lo, hi = a.lo, a.hi
    S = {d: [CH[d].state(ts, lo, hi) for ts in ts_all] for d in (3, 2, 1)}
    A_anchor = np.array(sorted(anchors)) if anchors else None

    def wall(t):
        if A_anchor is None:
            return np.nan
        k = int(np.clip(np.searchsorted(A_anchor[:, 0], t, side='right') - 1, 0, len(A_anchor) - 1))
        return float(A_anchor[k, 1]) + (t - A_anchor[k, 0]) * 1e-9

    title = J['params']['title']
    chunk = int(title.split()[0].split('_')[1])
    meta.setdefault('chunks', {})[str(chunk)] = {
        'title': title, 'n_scint': int(len(ts_all)), 'span_s': float((T[-1] - T[0]) * 1e-9),
        'latency': {NAME[d]: J[f'probe_det{d}']['latency_ns'] for d in (3, 2, 1)},
        'offset': {NAME[d]: J[f'probe_det{d}']['offset_mm'] for d in (3, 2, 1)},
        'n_live': {NAME[d]: int(pads[d][4].sum()) for d in (3, 2, 1)},
        'dead': {NAME[d]: [[int(v), int(c)] for v, c, l in zip(pads[d][2], pads[d][3], pads[d][4]) if not l]
                 for d in (3, 2, 1)},
        'chip_hits': {str(v): int(counts[v].sum()) for v in range(20)},
        'n_flag0': int((F0 == 0).sum()), 'n_flag1': int(m1.sum())}
    meta['params'] = {k: v for k, v in p.items() if k != 'files'}
    # per-channel hit counts of the chunk (for rates): accumulate
    meta['_counts'] = meta.get('_counts', 0) + counts
    meta['_span'] = meta.get('_span', 0.0) + float((T[-1] - T[0]) * 1e-9)
    for pr, (ta, tb) in TAGS.items():
        key = NAME[pr]
        probe_r = a._pr[key]['probe_r'] if a._pr else p['probe_r']
        margin = a._pr[key]['margin_mm'] if a._pr else 0.0
        lat = J[f'probe_det{pr}']['latency_ns']
        off_xy = J[f'probe_det{pr}']['offset_mm']
        cx, cy, cv, cc, cl = pads[pr]
        tA, vA, cA, aA, fA = ALL[pr]
        for i_ts, ts in enumerate(ts_all):
            sa, ga = S[ta][i_ts]
            sb, gb = S[tb][i_ts]
            if sa != 'clean' or sb != 'clean':
                continue
            f = (Z[pr] - Z[ta]) / (Z[tb] - Z[ta])
            xa, ya, xb, yb = CH[ta].mx[ga], CH[ta].my[ga], CH[tb].mx[gb], CH[tb].my[gb]
            px = xa + f * (xb - xa) + off_xy[0]
            py = ya + f * (yb - ya) + off_xy[1]
            d2 = np.hypot(cx - px, cy - py)
            q = int(np.argmin(d2))
            t_tag = CH[ta].t0[ga]
            pm = paddle_miss(a._paddles, Z[ta], xa, ya, Z[tb], xb, yb) if a._paddles else np.nan
            pmn = (paddle_miss_norm(a._paddles, Z[ta], xa, ya, Z[tb], xb, yb, a._s_ch, a.paddle_sys)
                   if a._paddles else np.nan)
            unphys = bool(a.paddle_cut and a._paddles and pmn > a.paddle_cut)
            in_margin = True
            if margin > 0:
                rx, ry = px + margin * RING[:, 0], py + margin * RING[:, 1]
                dm = np.hypot(cx[None, :] - rx[:, None], cy[None, :] - ry[:, None]).min(1)
                in_margin = bool(np.all(dm < p['fid_r']))
            res = {}
            dn_on = dn_tag = np.inf
            for w, sh in (('on', 0.0), ('off', a.offset)):
                if d2[q] >= p['fid_r']:
                    c_ = 'outside_area'
                elif not cl[q]:
                    c_ = 'dead_pad'
                elif not CH[pr].any_hit(ts + lo + sh, ts + hi + sh):
                    c_ = 'probe_silent'
                else:
                    dn = CH[pr].nearest_live(px, py, ts + lo + sh, ts + hi + sh)
                    dt_ = CH[pr].nearest_live(px, py, t_tag + lat - p['win'] + sh, t_tag + lat + p['win'] + sh)
                    if w == 'on':
                        dn_on, dn_tag = dn, dt_
                    if dn > probe_r:
                        c_ = 'probe_far'
                    elif dt_ <= probe_r:
                        c_ = 'found'
                    else:
                        c_ = 'probe_near_late'
                res[w] = c_
            cls = res['on']
            if cls not in ('outside_area', 'dead_pad') and not in_margin:
                cls_f = 'outside_area'
            else:
                cls_f = cls
            if unphys:
                cls_f = 'unphysical'
            # groups of the tags
            sA0, sA1 = CH[ta].starts[ga], CH[ta].ends[ga]
            sB0, sB1 = CH[tb].starts[gb], CH[tb].ends[gb]
            kch = int(cv[q]) * 64 + int(cc[q])
            tref = ts + lo
            chipt = CHIPT.get(int(cv[q]))
            n10u = n1m = 0
            if chipt is not None:
                e_ = np.searchsorted(chipt, tref)
                n10u = int(e_ - np.searchsorted(chipt, tref - 1e4))
                n1m = int(e_ - np.searchsorted(chipt, tref - 1e6))
            nwin = [int(np.searchsorted(CH[d].t, ts + 600, side='right') - np.searchsorted(CH[d].t, ts - 200))
                    for d in (3, 2, 1)]
            # wide hit list of the probe (both flags)
            s0 = np.searchsorted(tA, ts + a.hit_lo)
            s1 = np.searchsorted(tA, ts + a.hit_hi, side='right')
            i0 = len(hits['t'])
            for k in range(s0, s1):
                hits['t'].append(tA[k] - ts)
                hits['v'].append(vA[k]); hits['c'].append(cA[k]); hits['a'].append(aA[k]); hits['f'].append(fA[k])
                hits['x'].append(X[vA[k], cA[k]]); hits['y'].append(Y[vA[k], cA[k]])
                hits['live'].append(bool(live[vA[k], cA[k]]))
            rows.append((
                int(title.split()[0].split('_')[1]) // 100, chunk, pr, ts, wall(ts),
                xa, ya, CH[ta].t0[ga] - ts, sA1 - sA0, int(CH[ta].a[sA0:sA1].max()), int(CH[ta].a[sA0:sA1].sum()),
                xb, yb, CH[tb].t0[gb] - ts, sB1 - sB0, int(CH[tb].a[sB0:sB1].max()), int(CH[tb].a[sB0:sB1].sum()),
                px, py, (xb - xa) / (Z[tb] - Z[ta]), (yb - ya) / (Z[tb] - Z[ta]),
                int(cv[q]), int(cc[q]), cx[q], cy[q], bool(cl[q]), d2[q],
                pm, pmn, unphys, in_margin, CODE[cls_f], CODE[cls], CODE[res['off']],
                dn_on, dn_tag, lat,
                prev_dt(chipt, tref), prev_dt(CT[pr].get(kch), tref), n10u, n1m,
                nwin[0], nwin[1], nwin[2], int(adc_all[i_ts]), i0, len(hits['t'])))


COLS = ['run', 'chunk', 'probe', 'ts', 'wall',
        'xa', 'ya', 'ta', 'na', 'amax_a', 'asum_a', 'xb', 'yb', 'tb', 'nb', 'amax_b', 'asum_b',
        'px', 'py', 'tx', 'ty', 'pv', 'pc', 'pcx', 'pcy', 'plive', 'pd',
        'pmiss', 'pmiss_n', 'unphys', 'in_margin', 'cls', 'cls_raw', 'cls_off',
        'dn', 'dn_tag', 'lat', 'dt_chip', 'dt_chan', 'n10u', 'n1m', 'n_in', 'n_mid', 'n_out', 'sc_adc', 'h_i0', 'h_i1']


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('jsons', nargs='+')
    ap.add_argument('--out', required=True)
    ap.add_argument('--lo', type=float, default=140)
    ap.add_argument('--hi', type=float, default=310)
    ap.add_argument('--offset', type=float, default=4000)
    ap.add_argument('--hit-lo', type=float, default=-1000)
    ap.add_argument('--hit-hi', type=float, default=3000)
    ap.add_argument('--paddles', default='')
    ap.add_argument('--pointing', default='')
    ap.add_argument('--paddle-cut', type=float, default=0.0)
    ap.add_argument('--paddle-sys', type=float, default=10.0)
    ap.add_argument('--sigma-ch', type=float, default=0.0)
    a = ap.parse_args()
    PJ = json.load(open(a.pointing)) if a.pointing else None
    a._pr = PJ['probes'] if PJ else None
    a._s_ch = a.sigma_ch or (PJ['measured']['REF']['P2_MID']['sigma_res'] / np.sqrt(1.5)
                             if PJ and 'REF' in PJ.get('measured', {}) else 4.0)
    a._paddles = None
    if a.paddles:
        F = json.load(open(a.paddles))
        g = F['geometry']['fit']
        zf = F['zfaces_mm']
        a._paddles = {'top': (g['top_x'], g['top_y'], g['top_angle']),
                      'bottom': (g['bottom_x'], g['bottom_y'], g['bottom_angle']),
                      'z_top': (zf[0], zf[1]), 'z_bottom': (zf[2], zf[3])}
    rows, meta = [], {}
    hits = {k: [] for k in ('t', 'v', 'c', 'a', 'f', 'x', 'y', 'live')}
    for j in a.jsons:
        one_chunk(j, a, rows, hits, meta)
        print(j, len(rows), flush=True)
    counts = meta.pop('_counts')
    span = meta.pop('_span')
    meta['span_s'] = span
    meta['classes'] = CLS
    meta['cols'] = COLS
    meta['args'] = {k: v for k, v in vars(a).items() if not k.startswith('_') and k != 'jsons'}
    meta['probe_r'] = {k: v['probe_r'] for k, v in a._pr.items()} if a._pr else None
    meta['margin_mm'] = {k: v['margin_mm'] for k, v in a._pr.items()} if a._pr else None
    R = np.array(rows, dtype=float) if rows else np.zeros((0, len(COLS)))
    np.savez_compressed(
        a.out, rows=R, cols=np.array(COLS), meta=json.dumps(meta), counts=counts,
        h_t=np.array(hits['t'], np.float32), h_v=np.array(hits['v'], np.int8), h_c=np.array(hits['c'], np.int8),
        h_a=np.array(hits['a'], np.int16), h_f=np.array(hits['f'], np.int8),
        h_x=np.array(hits['x'], np.float32), h_y=np.array(hits['y'], np.float32),
        h_live=np.array(hits['live'], bool))
    print('rows', len(rows), 'hits', len(hits['t']))


if __name__ == '__main__':
    sys.exit(main())
