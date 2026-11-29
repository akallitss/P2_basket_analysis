#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Missed-muon class table of the wk2 global threshold scan (runs 181-230, 3-5 Nov 2026) from the per-muon ntuples
of det2_audit_ntuple.py (det2 audit, 29 Nov 2026).

Definition = the weekend funnel (muon_funnel.py --pointing --paddles --paddle-cut 3): among the tagged muons whose
final class is probe_silent / probe_far / probe_near_late / found (i.e. tags clean in the two other chambers, track
through both paddles within 3 sigma, prediction on a LIVE pad and more than the pointing margin inside the chamber),
the fraction of each class, with binomial errors sqrt(p (1 - p) / n). The 'off' version is the class of the SAME rows
with the probe windows shifted by +4000 ns (cls_off): what random hits alone would give.

Four selections of the tested muons (column 'sel'):
  all    the weekend definition, nothing else (this is the table that compares with the weekend REF funnel)
  live   + no dead / masked pad within the probe radius of the prediction (dead = not live in that 3-min chunk).
         Needed at negative K, where up to 105 of the 384 MID pads are masked: a muon predicted on a live pad next to
         masked ones can have left its charge on a masked pad (pointing sigma_res 4.7 mm on 12 mm pads).
  clean  + no BLIND pad within the probe radius. Blind = the channels that got the leakage bit 'sl 1' on 13 Nov 2026
         ("baseline 30-450 mV too high, blind to signals", comment in the weekend config); list taken from the applied
         config of --blind-from (run 268): VMM 4 ch 36-63, VMM 7 ch 23-63, VMM 9 ch 19-63, VMM 16 ch 33. They fire in
         wk2 (so they are 'live'), but see few muons.
  fixed  + no pad of the FIXED dead set within the probe radius: the pads that never fire in at least one FULL run of
         the scan. The same detector area at every K, so the K dependence is free of the selection made by the
         adaptive masks (which remove the channels with the lowest effective threshold first). Absolute level = that
         of the quietest ~quarter of the chamber.
(live / clean / fixed are not part of the weekend definition and need --padmap.)

Tables (all three probes):
  class_table_runs.csv    per run and selection
  class_table_K.csv       per nominal K (cfg name) and selection, runs pooled (full points and clean 2-min probes)
  class_table_chipK.csv   muons grouped by the K ACTUALLY applied to the chip of the predicted pad (sdt - sdt of run
                          187 from the applied p2b-config; chips 'held' by the adaptive scan are not at the nominal K)
  class_table_chip.csv    per nominal K and predicted chip (selections all and clean)
  run_list.csv            K, cfg, files, chunks, span, scintillator coincidences, wall-clock range, live pads (per
                          chunk and run level), masked channels, transient-dead rows
  fixed_dead_pads.json    the fixed dead set and the blind list (for re-use on other runs: --fixed-dead)
ADC of the muons: for every 'found' muon the largest ADC among the probe hits that are over-threshold (flag 1), on a
live pad, within the probe radius of the prediction and 140-310 ns after the scintillator: median, mode (10-ADC bins),
1 % and 5 % quantiles (the threshold edge as the muons see it); and the 1 % / 5 % quantiles of ALL flag-1 live probe
hits in the wide window (-1000..3000 ns) of the probe rows (muon hits + random hits).

Live pads: det2_audit_ntuple.py calls a pad live in a chunk when its channel has >= min_hits (1) over-threshold hit
in that chunk; masked channels never fire, so they are 'dead_pad' and leave the denominator. Checked here: every
masked channel of the applied config is dead in every chunk (column masked_alive must be 0). A pad that is silent in
one 3-min chunk but fires in another chunk of the run is 'transient dead': rows on such pads are counted (trans_dead).

Usage: det2_audit_wk2_table.py NTUPLE_DIR CONFIGS.json OUT_DIR [--padmap padmap_wk2.npz] [--full 181,184,...]
                               [--blind-from 268] [--fixed-dead fixed_dead_pads.json]
"""
import argparse
import csv
import datetime
import glob
import json
import os
import re
import sys

import numpy as np

NAME = {3: 'P2_IN', 2: 'P2_MID', 1: 'P2_OUT'}
CHIPS = {'P2_IN': range(2, 8), 'P2_MID': range(8, 14), 'P2_OUT': range(14, 20)}
CL = ['probe_silent', 'probe_far', 'probe_near_late', 'found']
SHORT = {'probe_silent': 'silent', 'probe_far': 'far', 'probe_near_late': 'late', 'found': 'found'}
SELS = ['all', 'live', 'clean', 'fixed']


def load(path):
    z = np.load(path, allow_pickle=False)
    cols = [str(c) for c in z['cols']]
    R = z['rows']
    d = {c: R[:, i] for i, c in enumerate(cols)}
    meta = json.loads(str(z['meta']))
    h = {k[2:]: z[k] for k in z.files if k.startswith('h_')}
    return d, h, meta, z['counts']


def frac(k, n):
    if n <= 0:
        return float('nan'), float('nan')
    p = k / n
    return p, float(np.sqrt(max(p * (1 - p), 0) / n))


def class_counts(cls, cls_off, code):
    m = np.isin(cls, [code[c] for c in CL])
    out = {'n': int(m.sum())}
    for c in CL:
        out[SHORT[c]] = int((cls[m] == code[c]).sum())
        out[SHORT[c] + '_off'] = int((cls_off[m] == code[c]).sum())
    return out


def add(a, b):
    for k, v in b.items():
        a[k] = a.get(k, 0) + v
    return a


def adc_stats(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return {'n': int(len(x))}
    hist, edges = np.histogram(x, np.arange(0, 1034, 10))
    return {'n': int(len(x)), 'median': float(np.median(x)), 'mode': float(edges[int(np.argmax(hist))] + 5),
            'q01': float(np.quantile(x, 0.01)), 'q05': float(np.quantile(x, 0.05)), 'min': float(x.min())}


def muon_adc(d, h, meta, pr, code):
    """largest ADC of the found muons of probe pr (see the module docstring), one value per found muon with a hit:
    (ADC, chip of that hit, number of found muons without such a hit, row indices)."""
    r = meta['probe_r'][NAME[pr]] if meta.get('probe_r') else meta['params']['probe_r']
    lo, hi = meta['args']['lo'], meta['args']['hi']
    sel = np.nonzero((d['probe'] == pr) & (d['cls'] == code['found']))[0]
    out, chip, rows, nohit = [], [], [], 0
    for i in sel:
        s, e = int(d['h_i0'][i]), int(d['h_i1'][i])
        q = (h['live'][s:e] & (h['f'][s:e] == 1) & (h['t'][s:e] >= lo) & (h['t'][s:e] <= hi) &
             (np.hypot(h['x'][s:e] - d['px'][i], h['y'][s:e] - d['py'][i]) <= r))
        if q.any():
            k = int(np.argmax(np.where(q, h['a'][s:e], -1)))
            out.append(int(h['a'][s + k]))
            chip.append(int(h['v'][s + k]))
            rows.append(i)
        else:
            nohit += 1
    return np.array(out), np.array(chip), nohit, np.array(rows, int)


def row_fracs(c):
    out = {'n': c.get('n', 0)}
    for k in ('found', 'silent', 'far', 'late'):
        p, e = frac(c.get(k, 0), c.get('n', 0))
        out[k], out[k + '_err'] = p, e
    for k in ('found', 'silent', 'far', 'late'):
        out[k + '_off'] = frac(c.get(k + '_off', 0), c.get('n', 0))[0]
    return out


def fmt(v):
    if isinstance(v, float):
        return '' if np.isnan(v) else f'{v:.4f}' if abs(v) < 10 else f'{v:.1f}'
    return v


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0])
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(v) for k, v in r.items()})


def near(px, py, pads, PM, r):
    """True where a pad of the list [(vmm, ch), ...] has its centre within r mm of (px, py)."""
    if not len(pads) or not len(px):
        return np.zeros(len(px), bool)
    p = np.array(sorted(pads), int).reshape(-1, 2)
    dx, dy = PM['X'][p[:, 0], p[:, 1]], PM['Y'][p[:, 0], p[:, 1]]
    return np.hypot(px[:, None] - dx[None, :], py[:, None] - dy[None, :]).min(1) <= r


def ksort(k):
    return -999 if k is None else k


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('ntuple_dir')
    ap.add_argument('configs')
    ap.add_argument('out_dir')
    ap.add_argument('--full', default='181,184,187,190,193,196,199,202,205,208,211,214,218,221,223,225',
                    help='runs that are full scan points (the others are 2-min probes)')
    ap.add_argument('--padmap', default='', help='npz with X, Y [vmm, channel] pad centres: enables live/clean/fixed')
    ap.add_argument('--blind-from', type=int, default=268, help='run whose applied config gives the sl 1 channels')
    ap.add_argument('--fixed-dead', default='', help='take the fixed dead set from this json (default: build it from '
                    'the full runs found in NTUPLE_DIR)')
    a = ap.parse_args()
    PM = np.load(a.padmap) if a.padmap else None
    sels = SELS if PM is not None else ['all']
    CFG = json.load(open(a.configs))
    cfg = {int(r): v for r, v in CFG['runs'].items()}
    full = {int(x) for x in a.full.split(',') if x}
    os.makedirs(a.out_dir, exist_ok=True)
    runs = sorted(int(re.search(r'run(\d+)\.npz', f)[1]) for f in glob.glob(os.path.join(a.ntuple_dir, 'run*.npz')))
    blind = {(int(v), ch) for v, x in cfg.get(a.blind_from, {}).get('vmm', {}).items() for ch in x.get('sl', [])}
    # ---- pass 1: the fixed dead set (pads that never fire in at least one full run)
    if a.fixed_dead:
        FD = json.load(open(a.fixed_dead))
        fixed_dead = {tuple(x) for x in FD['fixed_dead']}
        fd_runs = FD.get('runs')
    else:
        fixed_dead, fd_runs = set(), []
        for r in runs:
            if r not in full:
                continue
            z = np.load(os.path.join(a.ntuple_dir, f'run{r}.npz'))
            ch = json.loads(str(z['meta']))['chunks']
            for nm in CHIPS:
                fixed_dead |= set.intersection(*(set(map(tuple, x['dead'][nm])) for x in ch.values()))
            fd_runs.append(r)
    json.dump({'fixed_dead': sorted(fixed_dead), 'runs': fd_runs, 'blind': sorted(blind), 'blind_from': a.blind_from,
               'n_fixed_dead': {nm: sum(v in CHIPS[nm] for v, _ in fixed_dead) for nm in CHIPS},
               'n_blind': {nm: sum(v in CHIPS[nm] for v, _ in blind) for nm in CHIPS}},
              open(os.path.join(a.out_dir, 'fixed_dead_pads.json'), 'w'))
    print('fixed dead set:', {nm: sum(v in CHIPS[nm] for v, _ in fixed_dead) for nm in CHIPS}, 'from runs', fd_runs,
          '| blind (sl 1 in run %d):' % a.blind_from, {nm: sum(v in CHIPS[nm] for v, _ in blind) for nm in CHIPS})

    run_rows, cls_runs, chip_rows_acc = [], [], {}
    byK, byChipK, adcK, adcChipK, adcAllK = {}, {}, {}, {}, {}
    J = {'runs': {}, 'ref_run_K': CFG.get('ref_run')}
    for r in runs:
        d, h, meta, counts = load(os.path.join(a.ntuple_dir, f'run{r}.npz'))
        code = {c: i for i, c in enumerate(meta['classes'])}
        c = cfg.get(r, {})
        K = c.get('K_name')
        vm = c.get('vmm', {})
        kchip = {int(v): x.get('K_chip') for v, x in vm.items()}
        masked = {(int(v), ch) for v, x in vm.items() for ch in x.get('masked', [])}
        ch = meta['chunks']
        rr = {'run': r, 'K': K, 'kind': 'full' if r in full else 'probe',
              'cfg': c.get('cfg_dir', '').replace('cfg_gain4.5_peaktime200_opt_cosmic_', ''),
              'files': c.get('files'), 'chunks': len(ch), 'span_s': round(meta['span_s'], 1),
              'n_scint': sum(x['n_scint'] for x in ch.values())}
        w = d['wall'][np.isfinite(d['wall'])] if len(d['wall']) else np.array([])
        iso = lambda t: datetime.datetime.fromtimestamp(float(t), datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')
        rr['wall_first_utc'] = iso(w.min()) if len(w) else ''
        rr['wall_last_utc'] = iso(w.max()) if len(w) else ''
        rr['wall_nan'] = int((~np.isfinite(d['wall'])).sum()) if len(d['wall']) else 0
        dead_sets = {}
        for p_ in (3, 2, 1):
            nm = NAME[p_]
            nl = np.array([x['n_live'][nm] for x in ch.values()])
            ds = [set(map(tuple, x['dead'][nm])) for x in ch.values()]
            dead_sets[p_] = ds
            always_dead = set.intersection(*ds)
            ever_dead = set.union(*ds)
            mk = {m for m in masked if m[0] in CHIPS[nm]}
            rr[f'live_{nm}_med'] = int(np.median(nl))
            rr[f'live_{nm}_min'] = int(nl.min())
            rr[f'live_{nm}_max'] = int(nl.max())
            rr[f'live_{nm}_run'] = 384 - len(always_dead)          # live in at least one chunk
            rr[f'live_{nm}_always'] = 384 - len(ever_dead)         # live in every chunk
            rr[f'masked_{nm}'] = len(mk)
            rr[f'masked_alive_{nm}'] = len(mk - always_dead)       # masked channels with a hit in some chunk
            rr[f'dead_unmasked_{nm}'] = len(always_dead - mk)      # never fire in the run although not masked
        if vm:
            rr['K_chip_MID'] = ' '.join(str(kchip.get(v)) for v in CHIPS['P2_MID'])
            rr['K_chip_IN'] = ' '.join(str(kchip.get(v)) for v in CHIPS['P2_IN'])
            rr['K_chip_OUT'] = ' '.join(str(kchip.get(v)) for v in CHIPS['P2_OUT'])
            rr['sdt_MID'] = ' '.join(str(vm[str(v)]['sdt']) for v in CHIPS['P2_MID'])
        J['runs'][r] = {'K': K, 'probes': {}}
        for p_ in (3, 2, 1):
            nm = NAME[p_]
            m = d['probe'] == p_
            allc = {cl: int((d['cls'][m] == i).sum()) for cl, i in code.items()}
            dm = np.nonzero(m & (d['cls'] == code['dead_pad']))[0]
            always_dead = set.intersection(*dead_sets[p_])
            trans = sum((int(d['pv'][i]), int(d['pc'][i])) not in always_dead for i in dm)
            rr[f'rows_{nm}'] = int(m.sum())
            rr[f'dead_pad_{nm}'] = len(dm)
            rr[f'trans_dead_{nm}'] = int(trans)
            # ---- selections
            S = {'all': m.copy()}
            if PM is not None:
                pr_r = meta['probe_r'][nm] if meta.get('probe_r') else meta['params']['probe_r']
                nd = np.zeros(len(m), bool)
                for ck, x in ch.items():
                    mc = np.nonzero(m & (d['chunk'] == int(ck)))[0]
                    nd[mc] = near(d['px'][mc], d['py'][mc], [tuple(q) for q in x['dead'][nm]], PM, pr_r)
                idx = np.nonzero(m)[0]
                nb, nf = np.zeros(len(m), bool), np.zeros(len(m), bool)
                nb[idx] = near(d['px'][idx], d['py'][idx], [q for q in blind if q[0] in CHIPS[nm]], PM, pr_r)
                nf[idx] = near(d['px'][idx], d['py'][idx], [q for q in fixed_dead if q[0] in CHIPS[nm]], PM, pr_r)
                S['live'] = m & ~nd
                S['clean'] = S['live'] & ~nb
                S['fixed'] = S['clean'] & ~nf
            adc, achip, nohit, arow = muon_adc(d, h, meta, p_, code)
            adc_row = np.full(len(m), np.nan)
            adc_row[arow] = adc
            achip_row = np.full(len(m), -1)
            achip_row[arow] = achip
            sel = np.nonzero(m)[0]
            ah = np.concatenate([h['a'][int(d['h_i0'][i]):int(d['h_i1'][i])][
                (h['f'][int(d['h_i0'][i]):int(d['h_i1'][i])] == 1) & h['live'][int(d['h_i0'][i]):int(d['h_i1'][i])]]
                for i in sel]) if len(sel) else np.array([])
            sta = adc_stats(ah)
            adcAllK.setdefault((K, nm), []).append(ah)
            J['runs'][r]['probes'][nm] = {'all_classes': allc, 'adc_allhits': sta, 'sel': {}}
            n_all = None
            for sname in sels:
                ms = S[sname]
                cc = class_counts(d['cls'][ms], d['cls_off'][ms], code)
                n_all = cc['n'] if sname == 'all' else n_all
                st = adc_stats(adc_row[ms])
                row = {'run': r, 'K': K, 'kind': rr['kind'], 'probe': nm, 'sel': sname, **row_fracs(cc),
                       'kept_of_all': frac(cc['n'], n_all)[0],
                       'adc_n': st.get('n'), 'adc_median': st.get('median', float('nan')),
                       'adc_mode': st.get('mode', float('nan')), 'adc_q01': st.get('q01', float('nan')),
                       'adc_q05': st.get('q05', float('nan')), 'live_pads_med': rr[f'live_{nm}_med']}
                if sname == 'all':
                    rr[f'tested_{nm}'] = cc['n']
                    row.update({'found_no_hit_in_scint_window': nohit, 'allhits_n': sta.get('n'),
                                'allhits_q01': sta.get('q01', float('nan')), 'allhits_q05': sta.get('q05', float('nan')),
                                'allhits_median': sta.get('median', float('nan')), 'dead_pad_rows': len(dm),
                                'trans_dead_rows': int(trans), **{'all_' + k: v for k, v in allc.items()}})
                cls_runs.append(row)
                J['runs'][r]['probes'][nm]['sel'][sname] = {'counts': cc, 'adc': st}
                add(byK.setdefault((sname, K, nm), {}), cc)
                byK[(sname, K, nm)].setdefault('_runs', []).append(r)
                adcK.setdefault((sname, K, nm), []).append(adc_row[ms])
                for v in CHIPS[nm]:
                    mv = ms & (d['pv'] == v)
                    c2 = class_counts(d['cls'][mv], d['cls_off'][mv], code)
                    kc = kchip.get(v)
                    add(byChipK.setdefault((sname, nm, kc), {}), c2)
                    adcChipK.setdefault((sname, nm, kc), []).append(adc_row[mv])
                    if sname in ('all', 'clean'):
                        add(chip_rows_acc.setdefault((sname, K, nm, v, kc), {}), c2)
        run_rows.append(rr)
        print(f'run {r} K {K}: rows {len(d["run"])}, tested IN/MID/OUT '
              f'{rr["tested_P2_IN"]}/{rr["tested_P2_MID"]}/{rr["tested_P2_OUT"]}, live MID {rr["live_P2_MID_med"]}',
              flush=True)

    K_rows = []
    for (sname, K, nm), c in sorted(byK.items(), key=lambda x: (SELS.index(x[0][0]), x[0][2], ksort(x[0][1]))):
        rs = c.pop('_runs')
        st = adc_stats(np.concatenate(adcK[(sname, K, nm)]))
        sta = adc_stats(np.concatenate(adcAllK[(K, nm)]))
        lv = [x[f'live_{nm}_med'] for x in run_rows if x['run'] in rs and x['kind'] == 'full'] or \
             [x[f'live_{nm}_med'] for x in run_rows if x['run'] in rs]
        n_all = byK[('all', K, nm)]['n']
        row = {'sel': sname, 'K': K, 'probe': nm, 'runs': ' '.join(map(str, rs)), **row_fracs(c),
               'kept_of_all': frac(c['n'], n_all)[0], 'live_pads': ' '.join(map(str, lv)),
               'adc_n': st.get('n'), 'adc_median': st.get('median', float('nan')),
               'adc_mode': st.get('mode', float('nan')), 'adc_q01': st.get('q01', float('nan')),
               'adc_q05': st.get('q05', float('nan'))}
        if sname == 'all':
            row.update({'allhits_n': sta.get('n'), 'allhits_q01': sta.get('q01', float('nan')),
                        'allhits_q05': sta.get('q05', float('nan')), 'allhits_median': sta.get('median', float('nan'))})
        K_rows.append(row)
    cK_rows = []
    for (sname, nm, kc), c in sorted(byChipK.items(), key=lambda x: (SELS.index(x[0][0]), x[0][1], ksort(x[0][2]))):
        st = adc_stats(np.concatenate(adcChipK[(sname, nm, kc)]))
        cK_rows.append({'sel': sname, 'probe': nm, 'K_chip': kc, **row_fracs(c), 'adc_n': st.get('n'),
                        'adc_median': st.get('median', float('nan')), 'adc_mode': st.get('mode', float('nan')),
                        'adc_q01': st.get('q01', float('nan')), 'adc_q05': st.get('q05', float('nan'))})
    chip_rows = [{'sel': sname, 'K': K, 'probe': nm, 'chip': v, 'K_chip': kc, **row_fracs(c)}
                 for (sname, K, nm, v, kc), c in sorted(chip_rows_acc.items(),
                                                        key=lambda x: (x[0][0], x[0][2], ksort(x[0][1]), x[0][3]))]
    write_csv(os.path.join(a.out_dir, 'run_list.csv'), run_rows)
    write_csv(os.path.join(a.out_dir, 'class_table_runs.csv'), cls_runs)
    write_csv(os.path.join(a.out_dir, 'class_table_K.csv'), K_rows)
    write_csv(os.path.join(a.out_dir, 'class_table_chipK.csv'), cK_rows)
    write_csv(os.path.join(a.out_dir, 'class_table_chip.csv'), chip_rows)
    J['per_K'] = K_rows
    J['per_chip_K'] = cK_rows
    J['run_list'] = run_rows
    json.dump(J, open(os.path.join(a.out_dir, 'class_table.json'), 'w'), indent=1,
              default=lambda o: None if isinstance(o, float) and np.isnan(o) else str(o))

    def pct(r, k):
        return '   -  ' if r['n'] == 0 else f'{100 * r[k]:5.1f}'

    TXT = {'all': 'weekend definition', 'live': 'LIVE: no dead / masked pad within the probe radius',
           'clean': 'CLEAN: live + no blind (later sl-cured) pad within the probe radius',
           'fixed': 'FIXED: clean + no pad that is dead in any full run within the probe radius (same area at every K)'}
    with open(os.path.join(a.out_dir, 'class_table.txt'), 'w') as f:
        f.write('% of the tested muons (binomial error); off = same rows, probe window +4000 ns; ADC = largest ADC of '
                'the found muons (n median mode q01 q05); kept = fraction of the "all" sample\n\n')
        for title, rows, key in (('per nominal K (runs pooled)', K_rows, 'K'),
                                 ('per K actually applied to the predicted chip', cK_rows, 'K_chip'),
                                 ('per run', cls_runs, 'run')):
            for sname in sels:
                f.write(f'== {title}; selection {sname} = {TXT[sname]}\n')
                for nm in ('P2_MID', 'P2_IN', 'P2_OUT'):
                    f.write(f'{nm}\n {key:>6} {"K":>4} {"n":>6}   found          silent         far            late         |'
                            f' off: found silent far late | ADC found: n median mode q01 q05 | kept | live pads\n')
                    for r in rows:
                        if r['probe'] != nm or r['sel'] != sname:
                            continue
                        f.write(f' {str(r[key]):>6} {str(r.get("K", r.get("K_chip"))):>4} {r["n"]:6d}  ' + '  '.join(
                            f'{pct(r, k)} +- {100 * r[k + "_err"]:4.1f}' if r['n'] else '      -      '
                            for k in ('found', 'silent', 'far', 'late')) + ' | ' + ' '.join(
                            pct(r, k + '_off') for k in ('found', 'silent', 'far', 'late')) +
                            f' | {r.get("adc_n")} {fmt(r.get("adc_median", ""))} {fmt(r.get("adc_mode", ""))} '
                            f'{fmt(r.get("adc_q01", ""))} {fmt(r.get("adc_q05", ""))} | {fmt(r.get("kept_of_all", ""))} | '
                            f'{r.get("live_pads", r.get("live_pads_med", ""))}\n')
                    f.write('\n')
    print(open(os.path.join(a.out_dir, 'class_table.txt')).read())


if __name__ == '__main__':
    sys.exit(main())
