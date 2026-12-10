#!/usr/bin/env python3
"""std_bench_channels.py -- which read-out defects belong to the BENCH and which to the CHAMBER (STD-QA v1).

std_census.py finds dead / weak / noisy / shorted channels and flipped halves per run, but a defect seen through
(FEU, channel) can sit in the chamber (pad, solder, mesh) or in the bench (FEU, DREAM connector, ribbon, adapter).
The bench read-out is shared by every chamber that goes on it, so the two separate across runs:

  bench    the same electronics channel (FEU, channel) / pair / DREAM connector is defective on >= 2 different
           chambers (different pads behind it)
  chamber  the same physical pad of one chamber is defective in >= 2 runs read through different electronics
  open     seen on one chamber only, always through the same electronics (cannot be separated yet)
  and per bench channel: the runs in which the same channel was wired and HEALTHY (when it broke / was fixed)

Reads every <OUT_BASE>/std_census/ that exists (run std_census.py first). Writes
<ANALYSIS_ROOT>/_bench_dream/: channels.csv (one row per defective electronics channel per run), bench_channels.csv,
attribution.csv (per run and defect: bench / chamber / open), halves.csv, summary.json, bench_channels.png, and per
run <OUT_BASE>/std_census/attribution.json (read by std_qa_summary.py).

Usage:  python3 std_bench_channels.py [run_key ...]      (default: every key with a census)
"""
import json
import os
import re
import sys
from datetime import date

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2_qa_config as qa      # noqa: E402

DEFECT = ('silent', 'dead_low_rate', 'dead_noisy', 'weak', 'shorted', 'hot')
DEAD = ('silent', 'dead_low_rate', 'dead_noisy')
HEALTHY = 0.70     # a run votes on bench/chamber attribution only if its halves respond at >= this (median)


def run_date(cfg):
    m = re.search(r'(\d{1,2})-(\d{1,2})-(\d{2})(?!\d)', cfg.RUN)
    return date(2000 + int(m.group(3)), int(m.group(1)), int(m.group(2))).isoformat() if m else ''


def load(keys):
    pads, halves, groups, meta = [], [], [], []
    for k in keys:
        cfg = qa.get_config(k)
        d = os.path.join(cfg.OUT_BASE, 'std_census')
        if not os.path.isfile(f'{d}/pads.csv'):
            continue
        s = json.load(open(f'{d}/summary.json'))
        h = pd.read_csv(f'{d}/halves.csv').assign(key=k, det=cfg.DET_TAG, date=run_date(cfg))
        # chamber health: median own-pad response of the halves with tracks (works for short runs too)
        hr = h.loc[h['verdict'] != 'no_tracks', 'resp']
        health = float(hr.median()) if len(hr) else float('nan')
        m = dict(key=k, det=cfg.DET_TAG, date=run_date(cfg), status=s.get('status', 'ok'),
                 n_core=s['n_core_tracks'], half_resp_median=health,
                 healthy=bool(s.get('status', 'ok') == 'ok' and health >= HEALTHY))
        meta.append(m)
        p = pd.read_csv(f'{d}/pads.csv')
        dead_h = {(int(r.wired_N), r.wired_half) for r in h.itertuples() if r.verdict == 'dead_or_unread'}
        p = p[p['wired']].assign(**{kk: m[kk] for kk in ('key', 'det', 'date')})
        # pads of a fully dead half are a half-level fact (unplugged / dead ribbon), not channel defects
        # ... also a half without tracks whose pads are (almost) all silent / dead (unread connector)
        sh = p.groupby(['connector_N', 'half'])['class'].apply(lambda c: c.isin(DEAD).mean())
        dead_h |= {(int(n), hh) for (n, hh), f in sh.items() if f >= 0.8}
        p['in_dead_half'] = [(int(n), hh) in dead_h for n, hh in zip(p['connector_N'], p['half'])]
        pads.append(p)
        halves.append(h)
        g = pd.read_csv(f'{d}/groups.csv') if os.path.getsize(f'{d}/groups.csv') > 2 else pd.DataFrame()
        if len(g):
            groups.append(g.assign(key=k, det=cfg.DET_TAG, date=m['date']))
    return (pd.DataFrame(meta), pd.concat(pads, ignore_index=True), pd.concat(halves, ignore_index=True),
            pd.concat(groups, ignore_index=True) if groups else pd.DataFrame())


def wiring_of(key):
    """(feu, dream_conn) -> wired (N, half) of a run (from its census halves.csv + run_config)."""
    import p2_mapping as pmap
    cfg = qa.get_config(key)
    w, _, _ = pmap.parse_dream_wiring(cfg.run_config_path, cfg.DET_TYPE, cfg.DET_NAME)
    return w


def main():
    keys = sys.argv[1:] or qa.all_keys()
    meta, pads, halves, groups = load(keys)
    out = os.path.join(qa.ANALYSIS_ROOT, '_bench_dream')
    os.makedirs(out, exist_ok=True)
    meta = meta.sort_values('date')
    good = set(meta.loc[meta['healthy'], 'key'])   # working chamber, track-based census
    print('runs voting  :', ' '.join(sorted(good)))
    print('runs ignored :', ' '.join(f"{r.key}({r.half_resp_median:.2f})" for r in meta.itertuples() if not r.healthy))

    # ---------- electronics channels ------------------------------------------------ #
    pads['defect'] = pads['class'].isin(DEFECT) & pads['key'].isin(good) & ~pads['in_dead_half']
    # 'pillar' (std_census: weak only under a big insulation pillar, normal response away from it) = a healthy channel
    pads['healthy'] = pads['class'].isin(('ok', 'pillar')) & pads['key'].isin(good)
    ch = pads[pads['defect']][['key', 'det', 'date', 'feu', 'channel', 'channel_id', 'connector_N', 'half',
                                'class', 'rate_rel', 'resp']]
    ch.to_csv(f'{out}/channels.csv', index=False)

    rows = []
    for (f, c), g in ch.groupby(['feu', 'channel']):
        dets = sorted(set(g['det']))
        okruns = pads[(pads['feu'] == f) & (pads['channel'] == c) & pads['healthy']]
        rows.append(dict(feu=int(f), channel=int(c), dream_conn=int(c) // 64 + 1, pin=int(c) % 64,
                         n_dets_bad=len(dets), dets_bad=' '.join(dets),
                         runs_bad=' '.join(f'{r.key}:{r["class"]}' for _, r in g.sort_values('date').iterrows()),
                         first_bad=g['date'].min(), last_bad=g['date'].max(),
                         runs_ok=' '.join(sorted(set(okruns['key']))),
                         last_ok_before=okruns.loc[okruns['date'] < g['date'].min(), 'date'].max()
                         if len(okruns) else '',
                         verdict='bench' if len(dets) >= 2 else 'open'))
    bench = pd.DataFrame(rows).sort_values(['feu', 'channel'])

    # same physical pad of one chamber bad through different electronics -> chamber
    chamber_pads = set()
    for (d, cid), g in ch.groupby(['det', 'channel_id']):
        if g[['feu', 'channel']].drop_duplicates().shape[0] >= 2:
            chamber_pads.add((d, int(cid)))

    # ---------- shorted pairs --------------------------------------------------------- #
    pair_rows = []
    if len(groups):
        for (k, gi), g in groups.groupby(['key', 'group']):
            pair_rows.append(dict(key=k, det=g['det'].iloc[0], date=g['date'].iloc[0],
                                  members=tuple(sorted(zip(g['feu'].astype(int), g['channel'].astype(int)))),
                                  pads=tuple(sorted(g['channel_id'].astype(int)))))
    sp = pd.DataFrame(pair_rows)
    short_verdict = {}
    if len(sp):
        for mem, g in sp.groupby('members'):
            short_verdict[mem] = 'bench' if g['det'].nunique() >= 2 else 'open'
        # overlapping groups on different chambers (a pin shared) also point at the bench
        allm = list(short_verdict)
        for i, a in enumerate(allm):
            for b in allm[i + 1:]:
                if set(a) & set(b):
                    da = set(sp.loc[sp['members'] == a, 'det']); db = set(sp.loc[sp['members'] == b, 'det'])
                    if da != db:
                        short_verdict[a] = short_verdict[b] = 'bench'
        # the same pads of one chamber shorted through DIFFERENT electronics -> the short is in the chamber
        for (d, pads_), g in sp.groupby(['det', 'pads']):
            if g['members'].nunique() >= 2:
                for mem in g['members']:
                    short_verdict[mem] = ('bench+chamber' if short_verdict.get(mem) == 'bench' else 'chamber')
        sp['verdict'] = sp['members'].map(short_verdict)
        sp['pads'] = sp['pads'].map(lambda m: ' '.join(map(str, m)))
        sp['members'] = sp['members'].map(lambda m: ' '.join(f'{f}:{c}' for f, c in m))
        sp.to_csv(f'{out}/shorted_groups.csv', index=False)

    # ---------- halves (cabling) ------------------------------------------------------ #
    hv = halves[halves['verdict'].str.startswith(('order_', 'moved_'))].copy()
    hrows = []
    for k, g in hv.groupby('key'):
        w = {v: kk for kk, v in wiring_of(k).items()}
        for _, r in g.iterrows():
            fe, dc = w[(int(r['wired_N']), r['wired_half'])]
            hrows.append(dict(key=k, det=r['det'], date=r['date'], feu=fe, dream_conn=dc,
                              wired=f'c{r.wired_N}_{r.wired_half}', verdict=r['verdict'], resp=r['resp'],
                              declared_resp=r['declared_resp']))
    hdf = pd.DataFrame(hrows)
    if len(hdf):
        nd = hdf.groupby(['feu', 'dream_conn'])['det'].nunique()
        hdf['attribution'] = [('bench' if nd[(f, d)] >= 2 else 'open') for f, d in zip(hdf['feu'], hdf['dream_conn'])]
        # was the same DREAM connector read in the declared order on another run? (when it changed)
        ok_runs = []
        for _, r in hdf.iterrows():
            okk = []
            for k2 in good:
                w2 = wiring_of(k2)
                if (r['feu'], r['dream_conn']) in w2:
                    n2, h2 = w2[(r['feu'], r['dream_conn'])]
                    v = halves[(halves['key'] == k2) & (halves['wired_N'] == n2) & (halves['wired_half'] == h2)]
                    if len(v) and v['verdict'].iloc[0] == 'as_declared':
                        okk.append(k2)
            ok_runs.append(' '.join(sorted(okk)))
        hdf['runs_declared_order_ok'] = ok_runs
        hdf.to_csv(f'{out}/halves.csv', index=False)

    bench.to_csv(f'{out}/bench_channels.csv', index=False)
    dh = halves[(halves['verdict'] == 'dead_or_unread') & halves['key'].isin(good)].copy()
    if len(dh):
        dh['feu_dc'] = [str(next((kk for kk, v in wiring_of(k).items() if v == (int(n), hh)), ''))
                        for k, n, hh in zip(dh['key'], dh['wired_N'], dh['wired_half'])]
        dh[['key', 'det', 'date', 'wired_N', 'wired_half', 'feu_dc', 'resp']].to_csv(f'{out}/dead_halves.csv',
                                                                                    index=False)

    # ---------- per-run attribution --------------------------------------------------- #
    att_all = []
    for k in meta['key']:
        cfg = qa.get_config(k)
        c = ch[ch['key'] == k]
        rows = []
        for _, r in c.iterrows():
            b = bench[(bench['feu'] == r['feu']) & (bench['channel'] == r['channel'])]
            v = b['verdict'].iloc[0] if len(b) else 'open'
            if (r['det'], int(r['channel_id'])) in chamber_pads:
                v = 'chamber' if v != 'bench' else 'bench+chamber'
            rows.append(dict(feu=int(r['feu']), channel=int(r['channel']), channel_id=int(r['channel_id']),
                             cls=r['class'], attribution=v))
        att = dict(run_key=k, det=cfg.DET_TAG, date=run_date(cfg), channels=rows,
                   halves=hdf[hdf['key'] == k].drop(columns=['key']).to_dict('records') if len(hdf) else [],
                   shorted=sp[sp['key'] == k][['members', 'verdict']].to_dict('records') if len(sp) else [])
        cnt = pd.Series([r['attribution'] for r in rows]).value_counts().to_dict() if rows else {}
        att['counts'] = {str(kk): int(vv) for kk, vv in cnt.items()}
        with open(os.path.join(cfg.OUT_BASE, 'std_census', 'attribution.json'), 'w') as f:
            json.dump(att, f, indent=1, default=str)
        att_all += [dict(key=k, det=cfg.DET_TAG, date=att['date'], **r) for r in rows]
    pd.DataFrame(att_all).to_csv(f'{out}/attribution.csv', index=False)

    summ = dict(made=pd.Timestamp.now().isoformat(timespec='minutes'), healthy_cut=HEALTHY,
                runs=meta.to_dict('records'),
                n_bench_channels=int((bench['verdict'] == 'bench').sum()),
                bench_dream_connectors=hdf[hdf['attribution'] == 'bench'][['feu', 'dream_conn', 'verdict']]
                .drop_duplicates().to_dict('records') if len(hdf) else [],
                bench_shorts=sorted({m for m, v in short_verdict.items() if v == 'bench'}))
    with open(f'{out}/summary.json', 'w') as f:
        json.dump(summ, f, indent=1, default=str)
    report(meta, bench, sp, hdf, out)
    plot(meta, pads, out)


def report(meta, bench, sp, hdf, out):
    L = ['# DREAM cosmic bench: read-out channels that are bad on more than one chamber', '',
         f'Made {pd.Timestamp.now():%Y-%m-%d %H:%M} by `std_bench_channels.py` from the std_census of '
         f'{len(meta)} runs.', '']
    b = bench[bench['verdict'] == 'bench']
    L.append(f'## Electronics channels bad on >= 2 chambers: {len(b)}')
    L.append('')
    if len(b):
        for (f, dc), g in b.groupby(['feu', 'dream_conn']):
            L.append(f'- FEU {f} DREAM connector {dc}: {len(g)} channels '
                     f'({", ".join(str(c) for c in g["channel"])}); chambers {sorted(set(" ".join(g["dets_bad"]).split()))}; '
                     f'first bad {g["first_bad"].min()}')
    L.append('')
    if len(sp):
        L.append('## Shorted groups')
        L.append('')
        for _, r in sp.drop_duplicates(['members', 'det']).sort_values('members').iterrows():
            L.append(f'- {r["members"]} on {r["det"]} ({r["key"]}, pads {r["pads"]}): **{r["verdict"]}**')
        L.append('')
    if len(hdf):
        L.append('## Connector halves read in a non-declared order')
        L.append('')
        for _, r in hdf.sort_values(['feu', 'dream_conn', 'date']).iterrows():
            L.append(f'- FEU {r.feu} DREAM conn {r.dream_conn} = {r.wired} on {r.det} ({r.key}, {r.date}): {r.verdict} '
                     f'(response {r.resp:.2f} vs declared {r.declared_resp:.2f}) -> **{r.attribution}**; declared order OK on: '
                     f'{r.runs_declared_order_ok or "-"}')
    with open(f'{out}/README.md', 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))


def plot(meta, pads, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    order = list(meta['key'])
    codes = {'unwired': 0, 'ok': 1, 'ok_no_tracks': 1, 'pillar': 1, 'weak': 2, 'hot': 3, 'shorted': 4, 'dead_noisy': 5,
             'dead_low_rate': 6, 'silent': 7}
    cmap = ListedColormap(['#f2f2f2', '#9bd09f', '#e3b23c', '#d35400', '#2e86de', '#8e44ad', '#555555', '#111111'])
    feus = sorted(pads['feu'].unique())
    fig, axs = plt.subplots(len(feus), 1, figsize=(16, 1.2 + 0.32 * len(order) * len(feus)), squeeze=False)
    for ax, f in zip(axs[:, 0], feus):
        M = np.zeros((len(order), 512))
        for i, k in enumerate(order):
            p = pads[(pads['key'] == k) & (pads['feu'] == f)]
            M[i, p['channel'].astype(int)] = p['class'].map(codes).fillna(1)
        ax.imshow(M, aspect='auto', cmap=cmap, vmin=-0.5, vmax=7.5, interpolation='nearest')
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels([f'{k} ({d})' for k, d in zip(meta['key'], meta['date'])], fontsize=7)
        ax.set_xticks(np.arange(0, 513, 64))
        for x in range(64, 512, 64):
            ax.axvline(x - 0.5, color='k', lw=0.5)
        ax.set_title(f'FEU {f}: channel class per run (columns = DREAM channel, lines = DREAM connectors)', fontsize=9)
    labels = ['unwired', 'ok', 'weak', 'hot', 'shorted', 'dead_noisy', 'dead_low_rate', 'silent']
    for i, lab in enumerate(labels):
        axs[0, 0].scatter([], [], color=cmap(i), marker='s', label=lab)
    axs[0, 0].legend(ncol=8, fontsize=7, loc='lower left', bbox_to_anchor=(0, 1.15))
    fig.tight_layout()
    fig.savefig(f'{out}/bench_channels.png', dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main()
