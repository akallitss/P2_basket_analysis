#!/usr/bin/env python3
"""std_census.py -- automatic read-out defect finder for a P2 chamber (STD-QA v1, standard procedure).

Finds from the data alone, with NO hand-made defect list, what used to be read off plots and typed into
p2_qa_config.py:

  * cabling     every wired 64-channel half (FEU, DREAM connector) is tested against every physical
                connector half (1..10 bot/top) and every within-half order (reverse / linear / pairswap):
                own-pad response of the M3 tracks under each hypothesis. Finds flipped halves (det2 c9 top,
                det5 c8 top) and ribbons on the wrong connector (cross-wiring).
  * pads        per pad: hit rate, amplitude, own-pad response to tracks crossing its core, firing rate when
                the track is far away (noise). Classes:
                  silent         (almost) no hits
                  dead_low_rate  fires at < 30 % of the median and does not respond to tracks (dead pin row)
                  dead_noisy     fires, but ~never when a track crosses it (noise, drags centroids)
                  weak           responds to tracks, at < 50 % of the median own-pad response (gain defect)
                  pillar         weak overall, but responds normally away from a BIG insulation pillar that sits on the
                                 pad (mask Gerber, the same 5 positions on every board): a design feature, kept in the
                                 denominator, not a defect and not attributed to bench or chamber (pads 327/631/635/954
                                 on the Saclay and CERN masks; 10 Dec 2026)
                  hot            > 5 x the median rate while responding normally
                  shorted        member of a shorted group (see pairs)
                  unwired        connector half not in run_config (not read out)
                  ok
  * pairs       neighbouring electronics channels (same FEU, |dch| <= 4): co-fire fraction and amplitude
                ratio. A solder bridge gives co-fire ~1 at ratio 1.00; real charge sharing / crosstalk does not.

Inputs: combined_hits_root + m3_tracking_root (+ hv_monitor.csv for the spark veto). No decoded_root.
Alignment: own trimmed fit (15 mm, leading pad) on the raw table, plane z scanned around the configured
value, so a wrong cabling cannot bias it.

Outputs (<OUT_BASE>/std_census/):
  pads.csv, halves.csv, cabling.csv, pairs.csv, groups.csv
  defects_proposed.json   in the p2_qa_config vocabulary (dead_connectors, dead_channels, shorted_channels,
                          strategy_overrides, noisy_pads) + weak pads (kept, reported) + cabling remaps
  compare_config.txt      the proposal against the hand config of the run key
  census.png              class map, own-pad response map, rate map, cabling matrix
  summary.json            counts + thresholds + alignment, read by std_qa_summary.py

Usage:  python3 std_census.py <run_key> [--trim 15] [--zscan 20]
Thresholds are arguments (documented defaults calibrated on det2_long_repos, 29 Nov 2026).
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa      # noqa: E402
import p2_mapping as pmap      # noqa: E402
import p2_io as p2io           # noqa: E402
import p2_align as pa          # noqa: E402
import p2_sparks as ps         # noqa: E402

STRATS = ('reverse', 'linear', 'pairswap')
HALVES = [(n, h) for n in range(1, 11) for h in ('bot', 'top')]


def half_base(h):
    return 0 if h == 'bot' else 64


def cid_of(n, h, within, strategy):
    """channel_id of a within-index (0..63) on physical half (n, h) under a within-half order."""
    strip = pmap._within_to_strip(within, h, strategy)          # 1..128
    return (n - 1) * pmap.STRIPS_PER_CONN + (np.asarray(strip) - 1)


# --------------------------------------------------------------------------- #
def load_inputs(cfg):
    wiring, feus, _ = pmap.parse_dream_wiring(cfg.run_config_path, cfg.DET_TYPE, cfg.DET_NAME)
    sv = ps.SparkVeto.from_cfg(cfg) if os.path.isfile(cfg.hv_monitor_csv) else None
    bad = sv.vetoed_ids_from_hits(cfg.combined_hits_dir, feus, min_amp=cfg.MIN_AMP) if sv else set()
    parts = []
    for df in p2io.iter_hits(cfg.combined_hits_dir, ['eventId', 'feu', 'channel', 'amplitude'], feus,
                             t_max_h=cfg.T_MAX_H, t_min_h=cfg.T_MIN_H, min_amp=cfg.MIN_AMP, progress=False):
        parts.append(df)
    hits = pd.concat(parts, ignore_index=True)
    hits = hits[~hits['eventId'].isin(bad)]
    hits['amplitude'] = hits['amplitude'].clip(lower=0)
    hits = (hits.sort_values('amplitude', ascending=False)
                .drop_duplicates(['eventId', 'feu', 'channel']).reset_index(drop=True))
    # wired half of every hit
    dc = hits['channel'].to_numpy().astype(int) // 64 + 1
    key = list(zip(hits['feu'].to_numpy().astype(int), dc))
    nh = np.array([wiring.get(k, (0, ''))[0] for k in key])
    hh = np.array([wiring.get(k, (0, ''))[1] for k in key])
    hits['wN'], hits['wH'] = nh, hh
    hits['within'] = hits['channel'].to_numpy().astype(int) % 64
    hits = hits[hits['wN'] > 0].reset_index(drop=True)

    ep = pa.load_m3_endpoints(cfg.m3_tracking_dir, qa.M3_CHI2_CUT, qa.M3_MIN_NCLUS)
    ep = pa.filter_events_by_time(ep, cfg.m3_tracking_dir, cfg.T_MAX_H, t_min_h=cfg.T_MIN_H)
    ep = ep[~ep['eventId'].isin(bad)].reset_index(drop=True)
    n_burst_or_spark = len(bad)
    return wiring, feus, hits, ep, n_burst_or_spark


def declared_cid(hits, strategy='reverse'):
    """channel_id of every hit under the run_config wiring and the default order."""
    out = np.empty(len(hits), dtype=np.int64)
    for (n, h), idx in hits.groupby(['wN', 'wH']).groups.items():
        out[idx] = cid_of(n, h, hits.loc[idx, 'within'].to_numpy(), strategy)
    return out


def align(hits, ep, pad, z0, trim, zscan):
    """Trimmed leading-pad fit pad -> M3, plane z scanned in 2 mm steps around z0."""
    if not len(hits):
        raise ValueError('no hits')
    lead = hits.loc[hits.groupby('eventId')['amplitude'].idxmax()]
    lead = lead[lead['cid0'].isin(pad.index)]
    xy = pad.loc[lead['cid0'], ['pad_cx', 'pad_cy']].to_numpy(float)
    L = pd.DataFrame({'eventId': lead['eventId'].to_numpy(), 'xp': xy[:, 0], 'yp': xy[:, 1]})
    m = ep.merge(L, on='eventId')
    best = None
    for z in np.arange(z0 - zscan, z0 + zscan + 0.1, 2.0):
        x, y = pa.project_to_z(m, z)
        k = (np.abs(x) < 300) & (np.abs(y) < 300)
        T = pa.fit_transform(x[k], y[k], m['xp'].to_numpy()[k], m['yp'].to_numpy()[k], trim_mm=trim)
        px, py = T.apply(m['xp'].to_numpy()[k], m['yp'].to_numpy()[k])
        r = np.hypot(px - x[k], py - y[k])
        rms = float(np.sqrt(np.mean(r[r < trim] ** 2)))
        if best is None or rms < best[1]:
            best = (z, rms, T)
    return best


def m3_to_pad(T, x, y):
    M = np.column_stack([x - T.m3_mean[0], y - T.m3_mean[1]])
    P = (M @ T.R) / T.s + T.pad_mean
    return P[:, 0], P[:, 1]


def core_pad(px, py, pad, tree, margin):
    """channel_id of the pad whose tile contains (px, py) at >= margin mm from its border, else -1."""
    d, i = tree.query(np.column_stack([px, py]), k=1)
    cand = pad.index.to_numpy()[i]
    row = pad.loc[cand]
    a = np.radians(row['pad_angle'].to_numpy())
    dx, dy = px - row['pad_cx'].to_numpy(), py - row['pad_cy'].to_numpy()
    u = dx * np.cos(a) + dy * np.sin(a)
    v = -dx * np.sin(a) + dy * np.cos(a)
    ok = (np.abs(u) < row['pad_w'].to_numpy() / 2 - margin) & (np.abs(v) < row['pad_h'].to_numpy() / 2 - margin)
    return np.where(ok, cand, -1)


# --------------------------------------------------------------------------- #
def cabling_matrix(hits, ev_imp):
    """Own-pad response of every wired half under every (physical half, order) hypothesis."""
    cols = ['wired_N', 'wired_half', 'N', 'half', 'strategy', 'n_own', 'n_rays', 'resp']
    if not len(ev_imp):
        return pd.DataFrame(columns=cols)
    h = hits.merge(ev_imp[['eventId', 'cid_imp']], on='eventId')
    den = ev_imp['cid_imp'].map(lambda c: HALVES[(c // 128) * 2 + (1 if c % 128 >= 64 else 0)]).value_counts()
    rows = []
    for (wn, wh), g in h.groupby(['wN', 'wH']):
        w = g['within'].to_numpy()
        ev = g['eventId'].to_numpy()
        imp = g['cid_imp'].to_numpy()
        for (n, hh) in HALVES:
            nd = int(den.get((n, hh), 0))
            for s in STRATS:
                c = cid_of(n, hh, w, s)
                hit = np.unique(ev[c == imp]).size
                rows.append((wn, wh, n, hh, s, hit, nd, hit / nd if nd else np.nan))
    return pd.DataFrame(rows, columns=cols)


def best_cabling(cab, wired, min_rays):
    out = []
    for (wn, wh) in sorted(wired):
        g = cab[(cab['wired_N'] == wn) & (cab['wired_half'] == wh)]
        g = g[g['n_rays'] >= min_rays].sort_values('resp', ascending=False)
        if not len(g):
            out.append(dict(wired_N=wn, wired_half=wh, N=wn, half=wh, strategy='reverse', resp=np.nan,
                            declared_resp=np.nan, second=np.nan, verdict='no_tracks'))
            continue
        b, sec = g.iloc[0], (g.iloc[1]['resp'] if len(g) > 1 else 0.0)
        dec = g[(g['N'] == wn) & (g['half'] == wh) & (g['strategy'] == 'reverse')]['resp']
        dec = float(dec.iloc[0]) if len(dec) else np.nan
        if b['resp'] < 0.15:
            verdict = 'dead_or_unread'
        elif (b['N'], b['half'], b['strategy']) == (wn, wh, 'reverse'):
            verdict = 'as_declared'
        elif (b['N'], b['half']) == (wn, wh):
            verdict = f'order_{b["strategy"]}'
        else:
            verdict = f'moved_to_c{b["N"]}_{b["half"]}_{b["strategy"]}'
        out.append(dict(wired_N=wn, wired_half=wh, N=int(b['N']), half=b['half'], strategy=b['strategy'],
                        resp=float(b['resp']), declared_resp=dec, second=float(sec), verdict=verdict))
    return pd.DataFrame(out)


def pair_table(hits, max_dch=4):
    """Co-fire and amplitude ratio for neighbouring electronics channels (same FEU)."""
    h = hits[['eventId', 'feu', 'channel', 'amplitude']].copy()
    h['channel'] = h['channel'].astype(int)
    n = h.groupby(['feu', 'channel']).size()
    rows = []
    for k in range(1, max_dch + 1):
        b = h.copy()
        b['channel'] = b['channel'] - k
        m = h.merge(b, on=['eventId', 'feu', 'channel'], suffixes=('_a', '_b'))
        if not len(m):
            continue
        m['r'] = m['amplitude_b'] / m['amplitude_a'].clip(lower=1)
        m['r1'] = (np.abs(np.log(m['r'].clip(lower=1e-3))) < np.log(1.15))
        g = m.groupby(['feu', 'channel']).agg(n_both=('r', 'size'), ratio_med=('r', 'median'),
                                              frac_ratio1=('r1', 'mean'))
        g = g.reset_index()
        g['channel_b'] = g['channel'] + k
        g['dch'] = k
        g['n_a'] = [n.get((f, c), 0) for f, c in zip(g['feu'], g['channel'])]
        g['n_b'] = [n.get((f, c), 0) for f, c in zip(g['feu'], g['channel_b'])]
        rows.append(g)
    p = pd.concat(rows, ignore_index=True)
    p['cofire'] = p['n_both'] / np.minimum(p['n_a'], p['n_b']).clip(lower=1)
    p['cofire_max'] = p['n_both'] / np.maximum(p['n_a'], p['n_b']).clip(lower=1)
    return p.rename(columns={'channel': 'channel_a'})


def short_groups(pairs, cofire, frac1, min_both):
    s = pairs[(pairs['cofire'] >= cofire) & (pairs['cofire_max'] >= cofire * 0.8)
              & (pairs['frac_ratio1'] >= frac1) & (pairs['n_both'] >= min_both)]
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x
    for f, a, b in zip(s['feu'], s['channel_a'], s['channel_b']):
        parent[find((int(f), int(a)))] = find((int(f), int(b)))
    groups = {}
    for x in list(parent):
        groups.setdefault(find(x), []).append(x)
    return sorted(tuple(sorted(g)) for g in groups.values() if len(g) > 1), s


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('run_key')
    ap.add_argument('--trim', type=float, default=15.0, help='alignment trim [mm]')
    ap.add_argument('--zscan', type=float, default=20.0, help='+- plane z scan [mm]')
    ap.add_argument('--margin', type=float, default=2.0, help='core margin inside the pad tile [mm] (~3 sigma pointing)')
    ap.add_argument('--far', type=float, default=60.0, help='track this far from a pad = off-track [mm]')
    ap.add_argument('--min-rays', type=int, default=15, help='min core tracks per pad for a response verdict')
    ap.add_argument('--min-half-rays', type=int, default=100,
                    help='min core tracks per physical half for a cabling verdict')
    ap.add_argument('--min-pairs', type=int, default=300, help='min track-pad pairs to trust the alignment')
    ap.add_argument('--silent', type=float, default=0.01, help='silent: rate < this x local median')
    ap.add_argument('--local', type=float, default=30.0, help='neighbourhood for the local rate median [mm]')
    ap.add_argument('--low-rate', type=float, default=0.30, help='dead_low_rate: rate < this x local median')
    ap.add_argument('--dead-resp', type=float, default=0.10, help='dead: own-pad response < this')
    ap.add_argument('--weak', type=float, default=0.50, help='weak: response < this x median response')
    ap.add_argument('--pillar-guard', type=float, default=1.0,
                    help='big-pillar test: tracks at > r_pillar + this from the pillar centre count as away [mm]')
    ap.add_argument('--pillar-margin', type=float, default=1.0,
                    help='big-pillar test: tile margin for the away-from-pillar tracks [mm] (the 2 mm core is '
                         'mostly covered by the 6 mm pillar)')
    ap.add_argument('--hot', type=float, default=5.0, help='hot: rate > this x local AND global median')
    ap.add_argument('--short-cofire', type=float, default=0.80)
    ap.add_argument('--short-ratio1', type=float, default=0.60, help='fraction of co-fires at ratio 1 +- 15 %%')
    ap.add_argument('--short-min', type=int, default=30)
    ap.add_argument('--half-dead', type=float, default=0.80, help='half dead if this share of its pads is dead')
    ap.add_argument('--out-name', default='std_census')
    a = ap.parse_args()

    t0 = time.time()
    cfg = qa.get_config(a.run_key)
    out = cfg.out_dir(a.out_name)
    pad = pmap.load_pad_map(cfg.MAP_CSV_PATH)
    pad = pad[pad['pad_cx'].notna()]
    tree = cKDTree(pad[['pad_cx', 'pad_cy']].to_numpy(float))

    wiring, feus, hits, ep, n_bad = load_inputs(cfg)
    hits['cid0'] = declared_cid(hits)
    print(f'[census] {cfg.KEY}: {len(hits):,} hits in {hits.eventId.nunique():,} events, {len(ep):,} M3 tracks, '
          f'{len(wiring)} wired halves, {n_bad:,} spark/burst events vetoed')

    z0 = cfg.det_plane_z()
    status = 'ok'
    try:
        z, rms, T = align(hits, ep, pad, z0, a.trim, a.zscan)
        n_used = int(getattr(T, 'n_used', 0))
        if not np.isfinite(T.s) or n_used < a.min_pairs:
            raise ValueError(f'{n_used} track-pad pairs')
        print(f'[census] alignment: z {z:.0f} (configured {z0:.0f}), rot {T.rotation_deg:.2f} deg, '
              f'scale {T.s:.4f}, trimmed rms {rms:.2f} mm, used {n_used:,}')
        x, y = pa.project_to_z(ep, z)
        px, py = m3_to_pad(T, x, y)
        ep = ep.assign(px=px, py=py, cid_imp=core_pad(px, py, pad, tree, a.margin))
    except (ValueError, np.linalg.LinAlgError) as e:
        # no usable alignment (dead chamber, no M3, stale pedestals): rate-only census
        status = f'no_alignment ({e})'
        print(f'[census] WARNING alignment failed: {e} -> rate-only census (no cabling, no response)')
        z, rms = z0, float('nan')
        T = type('T', (), dict(rotation_deg=float('nan'), s=float('nan'), n_used=0))()
        ep = ep.assign(px=np.nan, py=np.nan, cid_imp=-1)
    ev_imp = ep[ep['cid_imp'] >= 0]

    # ---- cabling --------------------------------------------------------- #
    cab = cabling_matrix(hits, ev_imp)
    best = best_cabling(cab, set(wiring.values()), a.min_half_rays)
    cab.to_csv(f'{out}/cabling.csv', index=False)
    best.to_csv(f'{out}/halves.csv', index=False)
    for _, r in best.iterrows():
        if r['verdict'] != 'as_declared':
            print(f'[census] half c{r.wired_N} {r.wired_half}: {r.verdict}  (best {r.resp:.2f}, '
                  f'declared {r.declared_resp:.2f}, 2nd {r.second:.2f})')

    # remap hits with the best cabling of each wired half (dead halves keep the declared one)
    cid = np.empty(len(hits), dtype=np.int64)
    remap = {}
    for _, r in best.iterrows():
        use = (r['N'], r['half'], r['strategy']) if r['verdict'] not in ('dead_or_unread', 'no_tracks') \
            else (r['wired_N'], r['wired_half'], 'reverse')
        remap[(r['wired_N'], r['wired_half'])] = use
    for (n, h), idx in hits.groupby(['wN', 'wH']).groups.items():
        N, H, S = remap.get((n, h), (n, h, 'reverse'))
        cid[idx] = cid_of(N, H, hits.loc[idx, 'within'].to_numpy(), S)
    hits['cid'] = cid

    # ---- per pad ----------------------------------------------------------- #
    wired_cids = {}
    for (wn, wh), (N, H, S) in remap.items():
        for w in range(64):
            fe = [k for k, v in wiring.items() if v == (wn, wh)][0]
            wired_cids[int(cid_of(N, H, w, S))] = (fe[0], (fe[1] - 1) * 64 + w, wn, wh)
    P = pad[['pad_cx', 'pad_cy']].copy()
    P['wired'] = P.index.isin(list(wired_cids))
    P['feu'] = [wired_cids.get(c, (-1,))[0] for c in P.index]
    P['channel'] = [wired_cids.get(c, (-1, -1))[1] for c in P.index]
    P['connector_N'] = P.index // 128 + 1
    P['half'] = np.where(P.index % 128 >= 64, 'top', 'bot')
    P['n_hits'] = hits.groupby('cid').size().reindex(P.index).fillna(0).astype(int)
    P['amp_med'] = hits.groupby('cid')['amplitude'].median().reindex(P.index)
    # own-pad response on core tracks
    own = hits.merge(ev_imp[['eventId', 'cid_imp']], on='eventId')
    own = own[own['cid'] == own['cid_imp']].drop_duplicates('eventId')
    P['n_core'] = ev_imp.groupby('cid_imp').size().reindex(P.index).fillna(0).astype(int)
    P['n_own'] = own.groupby('cid').size().reindex(P.index).fillna(0).astype(int)
    P['resp'] = np.where(P['n_core'] > 0, P['n_own'] / P['n_core'].clip(lower=1), np.nan)
    P['amp_med_on'] = own.groupby('cid')['amplitude'].median().reindex(P.index)
    # off-track firing: events whose track is > far from the pad centre
    he = hits.merge(ep[['eventId', 'px', 'py']], on='eventId')
    cx = P['pad_cx'].reindex(he['cid']).to_numpy()
    cy = P['pad_cy'].reindex(he['cid']).to_numpy()
    far = np.hypot(he['px'].to_numpy() - cx, he['py'].to_numpy() - cy) > a.far
    P['n_off'] = he[far].groupby('cid').size().reindex(P.index).fillna(0).astype(int)
    P['off_rate'] = P['n_off'] / max(len(ep), 1)
    P['amp_med_off'] = he[far].groupby('cid')['amplitude'].median().reindex(P.index)

    # ---- big insulation pillars: response of the pad AWAY from the pillar ---- #
    # A big pillar (r ~3 mm, mask Gerber, same board frame as the pad map) sitting on a pad makes it look weak
    # on every chamber. The data decide: own-pad response on tracks that cross the pad (tile margin
    # --pillar-margin) at > r + --pillar-guard from the pillar centre.
    P['pillar_r'] = np.nan
    P['n_away_pillar'] = 0
    P['resp_away_pillar'] = np.nan
    pil = pmap.load_pillars(cfg.MASK_GBR_PATH)
    big = pil[pil['big']] if len(pil) else pil
    if len(big) and status == 'ok':
        on = core_pad(big['x'].to_numpy(float), big['y'].to_numpy(float), pad, tree, 0.0)
        cid_pm = pd.Series(core_pad(ep['px'].to_numpy(), ep['py'].to_numpy(), pad, tree, a.pillar_margin),
                           index=ep.index)
        hit_ev = hits.groupby('cid')['eventId'].agg(set)
        for (bx, by, br), c in zip(big[['x', 'y', 'r']].to_numpy(float), on):
            if c < 0 or c not in P.index:
                continue
            e = ep[(cid_pm == c).to_numpy()]
            away = e[np.hypot(e['px'] - bx, e['py'] - by) > br + a.pillar_guard]
            fired = away['eventId'].isin(hit_ev.get(c, set()))
            P.loc[c, ['pillar_r', 'n_away_pillar', 'resp_away_pillar']] = (
                br, len(away), float(fired.mean()) if len(away) else np.nan)

    live = P[P['wired'] & (P['n_hits'] > 0)]
    med_rate = float(live['n_hits'].median()) if len(live) else 0.0
    P['rate_rel_global'] = P['n_hits'] / max(med_rate, 1)
    # rate relative to the NEIGHBOURS (wired pads within --local mm): the muon flux seen by a pad depends on the
    # telescope acceptance, so a pad at the edge of the M3 area fires less without being bad. A dead pin row
    # (every other channel) or an isolated dead pad still stands out against its live neighbours.
    W = P[P['wired'] & (P['n_hits'] > 0)]
    nt = cKDTree(W[['pad_cx', 'pad_cy']].to_numpy(float))
    nb = nt.query_ball_point(P[['pad_cx', 'pad_cy']].to_numpy(float), r=a.local)
    wn = W['n_hits'].to_numpy(float)
    widx = W.index.to_numpy()
    loc = np.array([np.median(wn[[j for j in b if widx[j] != c]]) if len([j for j in b if widx[j] != c]) >= 3
                    else med_rate for b, c in zip(nb, P.index)])
    P['rate_local_median'] = loc
    P['rate_rel'] = P['n_hits'] / np.maximum(loc, 1)
    okr = P['wired'] & (P['n_core'] >= a.min_rays) & (P['rate_rel'] > a.low_rate)
    med_resp = float(P.loc[okr, 'resp'].median()) if okr.any() else np.nan
    med_off = float(P.loc[P['wired'] & (P['n_hits'] > 0), 'off_rate'].median())

    # ---- shorts -------------------------------------------------------------- #
    pairs = pair_table(hits)
    groups, spairs = short_groups(pairs, a.short_cofire, a.short_ratio1, a.short_min)
    pairs.to_csv(f'{out}/pairs.csv', index=False)
    short_ch = {x for g in groups for x in g}
    ch2cid = {(v[0], v[1]): c for c, v in wired_cids.items()}

    # ---- classes ------------------------------------------------------------- #
    has = P['n_core'] >= a.min_rays
    cls = np.full(len(P), 'ok', dtype=object)
    cls[(~has).to_numpy()] = 'ok_no_tracks'
    cls[((P['rate_rel'] > a.hot) & (P['rate_rel_global'] > a.hot)).to_numpy()] = 'hot'
    weak = has & (P['resp'] < a.weak * med_resp) & (P['resp'] >= a.dead_resp)
    cls[weak.to_numpy()] = 'weak'
    # weak only because of a big pillar on the pad: design feature, not a defect
    pil_ok = weak & P['pillar_r'].notna() & (P['n_away_pillar'] >= a.min_rays) & \
        (P['resp_away_pillar'] >= a.weak * med_resp)
    cls[pil_ok.to_numpy()] = 'pillar'
    dead_resp = has & (P['resp'] < a.dead_resp)
    cls[(dead_resp & (P['rate_rel'] >= a.low_rate)).to_numpy()] = 'dead_noisy'
    # low rate counts as dead only if the tracks do not contradict it (no tracks, or no/weak response)
    lowr = (P['rate_rel'] < a.low_rate) & (~has | (P['resp'] < a.weak * med_resp))
    cls[lowr.to_numpy()] = 'dead_low_rate'
    cls[((P['rate_rel'] < a.silent) & ~(has & (P['resp'] >= a.weak * med_resp))).to_numpy()] = 'silent'
    sc = P.index.isin([ch2cid[x] for x in short_ch if x in ch2cid])
    cls[sc] = 'shorted'
    cls[(~P['wired']).to_numpy()] = 'unwired'
    P['class'] = cls
    P.index.name = 'channel_id'
    P.to_csv(f'{out}/pads.csv')

    # ---- proposal in the p2_qa_config vocabulary ------------------------------ #
    dead_cls = ('silent', 'dead_low_rate', 'dead_noisy')
    dead_conn, dead_ch = [], []
    for n in range(1, 11):
        sub = P[(P['connector_N'] == n) & P['wired']]
        if not len(sub):
            continue
        halves_dead = []
        for h in ('bot', 'top'):
            s = sub[sub['half'] == h]
            if len(s) and s['class'].isin(dead_cls).mean() >= a.half_dead:
                halves_dead.append(h)
        if len(halves_dead) == 2 or (len(halves_dead) == 1 and len(sub[sub['half'] != halves_dead[0]]) == 0):
            dead_conn.append(n)
            continue
        for h in ('bot', 'top'):
            s = sub[sub['half'] == h]
            pick = s if h in halves_dead else s[s['class'].isin(dead_cls)]
            dead_ch += [(int(f), int(c)) for f, c in zip(pick['feu'], pick['channel'])]
    overrides = {f'{r.N},{r.half}': r.strategy for r in best.itertuples()
                 if r.verdict.startswith('order_')}
    moved = [dict(wired=f'c{r.wired_N}_{r.wired_half}', reads=f'c{r.N}_{r.half}', order=r.strategy,
                  resp=round(r.resp, 3), declared_resp=round(r.declared_resp, 3))
             for r in best.itertuples() if r.verdict.startswith('moved_')]
    hot = P[P['class'] == 'hot']
    weakp = P[P['class'] == 'weak']
    pilp = P[P['pillar_r'].notna()]
    prop = dict(
        run_key=cfg.KEY, det=cfg.DET_TAG, status=status, made=time.strftime('%Y-%m-%d %H:%M'), stage='std_census',
        dead_connectors=sorted(dead_conn),
        dead_channels=sorted(dead_ch),
        shorted_channels=[list(map(list, g)) for g in groups],
        strategy_overrides=overrides,
        cabling_moved=moved,
        noisy_pads=[int(c) for c in hot.index],
        weak_pads_kept=[dict(channel_id=int(c), feu=int(r.feu), channel=int(r.channel),
                             resp=round(float(r.resp), 3)) for c, r in weakp.iterrows()],
        big_pillar_pads=[dict(channel_id=int(c), feu=int(r.feu), channel=int(r.channel), cls=r['class'],
                              resp=None if pd.isna(r.resp) else round(float(r.resp), 3),
                              resp_away=None if pd.isna(r.resp_away_pillar) else round(float(r.resp_away_pillar), 3),
                              n_away=int(r.n_away_pillar)) for c, r in pilp.iterrows()],
        counts={k: int(v) for k, v in P['class'].value_counts().items()},
        thresholds={k: v for k, v in vars(a).items() if k not in ('run_key', 'out_name')},
        medians=dict(rate=med_rate, resp=med_resp, off_rate=med_off),
        alignment=dict(plane_z=float(z), plane_z_configured=float(z0), rotation_deg=float(T.rotation_deg),
                       scale=float(T.s), rms_trimmed=rms, n_used=int(getattr(T, 'n_used', 0))),
    )
    with open(f'{out}/defects_proposed.json', 'w') as f:
        json.dump(prop, f, indent=1)
    pd.DataFrame([dict(group=i, feu=f, channel=c, channel_id=ch2cid.get((f, c), -1))
                  for i, g in enumerate(groups) for f, c in g]).to_csv(f'{out}/groups.csv', index=False)

    # ---- against the hand config --------------------------------------------- #
    lines = compare(cfg, prop)
    with open(f'{out}/compare_config.txt', 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    summ = dict(prop)
    summ.pop('dead_channels'); summ.pop('shorted_channels')
    summ.update(n_dead_channels=len(dead_ch), n_shorted_groups=len(groups),
                n_shorted_channels=len(short_ch), n_hits=int(len(hits)), n_tracks=int(len(ep)),
                n_core_tracks=int(len(ev_imp)), n_wired_pads=int(P['wired'].sum()),
                runtime_s=round(time.time() - t0, 1))
    with open(f'{out}/summary.json', 'w') as f:
        json.dump(summ, f, indent=1)
    plot(P, cab, best, out, cfg, prop)
    print(f'[census] done in {time.time() - t0:.0f} s -> {out}')


def compare(cfg, prop):
    L = [f'census of {cfg.KEY} against the hand config in p2_qa_config.py', '']
    hc = set(cfg.DEAD_CONNECTORS)
    L.append(f'dead connectors : census {prop["dead_connectors"]}   config {sorted(hc)}')
    shorted = set(cfg.SHORTED_CHANNELS)
    hand_dead = set(cfg.DEAD_CHANNELS) - shorted
    got = set(map(tuple, prop['dead_channels']))
    L.append(f'dead channels   : census {len(got)}   config {len(hand_dead)}   '
             f'both {len(got & hand_dead)}   census only {len(got - hand_dead)}   config only {len(hand_dead - got)}')
    if got - hand_dead:
        L.append(f'   census only : {sorted(got - hand_dead)}')
    if hand_dead - got:
        L.append(f'   config only : {sorted(hand_dead - got)}')
    hg = {tuple(sorted(g)) for g in cfg.SHORTED_GROUPS}
    cg = {tuple(sorted(map(tuple, g))) for g in prop['shorted_channels']}
    L.append(f'shorted groups  : census {len(cg)}   config {len(hg)}   identical {len(cg & hg)}')
    for g in sorted(cg - hg):
        L.append(f'   census only : {g}')
    for g in sorted(hg - cg):
        L.append(f'   config only : {g}')
    ho = {f'{n},{h}': s for (n, h), s in cfg.STRATEGY_OVERRIDES.items()}
    L.append(f'order overrides : census {prop["strategy_overrides"]}   config {ho}')
    L.append(f'moved halves    : {prop["cabling_moved"] or "none"}')
    L.append(f'hot pads        : census {prop["noisy_pads"]}   config noisy {list(cfg.NOISY_PADS)}')
    L.append(f'weak pads kept  : {[(w["feu"], w["channel"], w["resp"]) for w in prop["weak_pads_kept"]]}')
    L.append(f'big-pillar pads : {[(w["channel_id"], w["cls"], w["resp"], w["resp_away"], w["n_away"]) for w in prop["big_pillar_pads"]]}'
             '  (pad, class, response, response away from the pillar, tracks away)')
    L.append(f'classes         : {prop["counts"]}')
    al = prop['alignment']
    L.append(f'alignment       : z {al["plane_z"]:.0f} (config {al["plane_z_configured"]:.0f}), '
             f'rot {al["rotation_deg"]:.2f}, scale {al["scale"]:.4f}, trimmed rms {al["rms_trimmed"]:.2f} mm')
    return L


COLORS = {'ok': '#4c9a5b', 'ok_no_tracks': '#a7c9ad', 'weak': '#e3b23c', 'pillar': '#7fb3d5', 'hot': '#d35400',
          'dead_noisy': '#8e44ad', 'dead_low_rate': '#555555', 'silent': '#111111',
          'shorted': '#2e86de', 'unwired': '#e6e6e6'}


def plot(P, cab, best, out, cfg, prop):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    pm = pmap.load_pad_map(cfg.MAP_CSV_PATH).reindex(P.index).reset_index()
    pm['mapped'] = True
    _, verts = pmap.pad_tiles(pm)
    fig, axs = plt.subplots(2, 2, figsize=(15, 13))
    ax = axs[0, 0]
    col = [COLORS.get(c, 'red') for c in P['class']]
    ax.add_collection(PolyCollection(verts, facecolors=col, edgecolors='white', linewidths=0.2))
    for k, v in COLORS.items():
        ax.scatter([], [], c=v, marker='s', label=f'{k} ({prop["counts"].get(k, 0)})')
    ax.legend(loc='upper left', fontsize=8, framealpha=0.9)
    ax.set_title(f'{cfg.DET_TAG} {cfg.KEY}: pad classes (census, no hand config)')
    for ax, q, lab, vmax in ((axs[0, 1], 'resp', 'own-pad response to core tracks', 1.0),
                             (axs[1, 0], 'rate_rel', 'hit rate / local median (neighbours)', 3.0)):
        v = P[q].to_numpy(float)
        pc = PolyCollection(verts, array=np.where(np.isfinite(v), v, np.nan), cmap='viridis',
                            edgecolors='none')
        pc.set_clim(0, vmax)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, shrink=0.8)
        ax.set_title(lab)
    for ax in (axs[0, 0], axs[0, 1], axs[1, 0]):
        ax.autoscale_view()
        ax.set_aspect('equal')
        ax.set_xlabel('pad x [mm]')
        ax.set_ylabel('pad y [mm]')
    ax = axs[1, 1]
    c = cab[cab['strategy'] == 'reverse'].copy()
    best_s = cab.sort_values('resp', ascending=False).drop_duplicates(['wired_N', 'wired_half', 'N', 'half'])
    piv = best_s.pivot_table(index=['wired_N', 'wired_half'], columns=['N', 'half'], values='resp')
    im = ax.imshow(piv.to_numpy(float), cmap='magma', vmin=0, vmax=1, aspect='auto')
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels([f'c{n} {h}' for n, h in piv.index], fontsize=7)
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels([f'c{n}{h[0]}' for n, h in piv.columns], fontsize=7, rotation=90)
    ax.set_ylabel('wired half (run_config)')
    ax.set_xlabel('read as physical half (best order)')
    ax.set_title('cabling: own-pad response per hypothesis')
    fig.colorbar(im, ax=ax, shrink=0.8)
    for i, (n, h) in enumerate(piv.index):
        r = best[(best['wired_N'] == n) & (best['wired_half'] == h)].iloc[0]
        if r['verdict'] != 'as_declared':
            ax.text(len(piv.columns) - 0.5, i, f' {r["verdict"]}', fontsize=7, va='center', color='crimson')
    del c
    fig.tight_layout()
    fig.savefig(f'{out}/census.png', dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main()
