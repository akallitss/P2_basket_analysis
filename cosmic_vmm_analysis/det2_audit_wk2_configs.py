#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""What was applied to the VMM chips in each sub-run of the wk2 threshold scan (det2 audit, 29 Nov 2026).

Reads the applied chip configuration runs/run_N/p2b-config-*.txt (the 'ext' file: one line per exception from the base
yaml) and writes, per run and per VMM (VMM = 2 * Hyb + Vmm; P2_IN = 2-7, P2_MID = 8-13, P2_OUT = 14-19):
  sdt   global threshold DAC of the chip = bank1spi2.sdt * 64 + bank1spi1.sdt (10 bit)
  sg, st, sfm, sng ...  every other chip-level field
  masked  channels with 'channel[c] sm 1' (the LAST line of a channel wins, as the slow control applies them in order)
  trims   per-channel threshold trim (5 bit), REAL value = the 'sd' field with its 5 bits reversed (the config files
          of this slow-control build say so in their comments: "trim = 0..31, lowers the channel threshold by about
          1.1 mV per step; the value in the line is the trim with its 5 bits reversed")
  sl      channels with the leakage bit 'sl 1' (cure of the 30-450 mV high baselines found on 13 Nov 2026)
K_chip of a run = sdt(run) - sdt(reference run) per chip (--ref RUN, default the first K0 run found).
K_name = the K of the cfg directory name, for the adaptive-scan names '..._adwk<N>_K<p|m><n>_i<k>' only (the 'Km18' in
'trimmed_Km18_v1' is a table name, not an offset from this base config).

Usage: det2_audit_wk2_configs.py RUNS_DIR OUT.json RUN [RUN ...] [--ref RUN]
"""
import argparse
import glob
import json
import os
import re
import sys

LINE = re.compile(r'^Sys\s+(\d+)\s+Bec\s+(\d+)\s+Hyb\s+(\d+)\s+(?:Vmm\s+(\d+)\s+)?Reg\s+(\S+)\s+Field\s+(\S+)\s+(\S+)')
DET = {**{v: 'P2_IN' for v in range(2, 8)}, **{v: 'P2_MID' for v in range(8, 14)}, **{v: 'P2_OUT' for v in range(14, 20)},
       0: 'H0', 1: 'H0'}


def parse(path):
    chips = {}
    for raw in open(path, errors='replace'):
        s = raw.split('#')[0].strip()
        m = LINE.match(s)
        if not m:
            continue
        _, _, hyb, vmm, reg, field, val = m.groups()
        if vmm is None:
            continue
        v = 2 * int(hyb) + int(vmm)
        c = chips.setdefault(v, {'fields': {}, 'chan': {}})
        try:
            val = int(val)
        except ValueError:
            pass
        cm = re.match(r'channel\[(\d+|\*)\]', reg)
        if cm:
            ch = cm.group(1)
            for k in (range(64) if ch == '*' else [int(ch)]):
                c['chan'].setdefault(k, {})[field] = val
        else:
            c['fields'][f'{reg}.{field}'] = val
    out = {}
    for v, c in sorted(chips.items()):
        f = c['fields']
        lo, hi = f.get('bank1spi1.sdt'), f.get('bank1spi2.sdt')
        out[v] = {'det': DET.get(v, '?'),
                  'sdt': None if lo is None or hi is None else hi * 64 + lo,
                  'fields': {k: x for k, x in sorted(f.items()) if not k.endswith('.sdt')},
                  'masked': sorted(k for k, d in c['chan'].items() if d.get('sm') == 1),
                  'trims': {k: int(f'{d["sd"]:05b}'[::-1], 2) for k, d in sorted(c['chan'].items()) if 'sd' in d},
                  'sl': sorted(k for k, d in c['chan'].items() if d.get('sl') == 1),
                  'chan_other': sorted({ff for d in c['chan'].values() for ff in d if ff not in ('sm', 'sd', 'sl')})}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('runs_dir')
    ap.add_argument('out')
    ap.add_argument('runs', nargs='+', type=int)
    ap.add_argument('--ref', type=int, default=0)
    a = ap.parse_args()
    res = {}
    for r in a.runs:
        f = sorted(glob.glob(f'{a.runs_dir}/run_{r}/p2b-config-*.txt'))
        cfg = sorted(glob.glob(f'{a.runs_dir}/run_{r}/cfg_*'))
        if len(f) != 1:
            print(f'run_{r}: {len(f)} config files, skipped', file=sys.stderr)
            continue
        lab = os.path.basename(cfg[0]) if cfg else ''
        km = re.search(r'_adwk\d+_K([pm]?)(\d+)_', lab + '_')    # only the adaptive-scan names carry a K offset
        res[r] = {'config': os.path.basename(f[0]), 'cfg_dir': lab,
                  'K_name': None if not km else (-1 if km.group(1) == 'm' else 1) * int(km.group(2)),
                  'files': len(glob.glob(f'{cfg[0]}/raw_daq_data/*.pcapng')) if cfg else 0,
                  'vmm': parse(f[0])}
    ref = a.ref or next((r for r, d in sorted(res.items()) if d['K_name'] == 0), None)
    for r, d in res.items():
        for v, c in d['vmm'].items():
            s0 = res[ref]['vmm'].get(v, {}).get('sdt') if ref in res else None
            c['K_chip'] = None if s0 is None or c['sdt'] is None else c['sdt'] - s0
    json.dump({'ref_run': ref, 'runs': res}, open(a.out, 'w'), indent=1)
    print(f'reference run {ref}')
    print(' run Kname files | sdt - sdt_ref per VMM 2..19 (P2_IN | P2_MID | P2_OUT) | masked IN/MID/OUT | trims')
    for r, d in sorted(res.items()):
        ks = [d['vmm'].get(v, {}).get('K_chip') for v in range(2, 20)]
        fm = lambda x: ' '.join('%4s' % ('.' if k is None else k) for k in x)
        nm = [sum(len(d['vmm'].get(v, {}).get('masked', [])) for v in rng) for rng in (range(2, 8), range(8, 14), range(14, 20))]
        nt = sum(len(d['vmm'].get(v, {}).get('trims', {})) for v in range(2, 20))
        print(f'{r:4d} {str(d["K_name"]):>5} {d["files"]:5d} | {fm(ks[:6])} | {fm(ks[6:12])} | {fm(ks[12:])} | '
              f'{nm[0]:3d} {nm[1]:3d} {nm[2]:3d} | {nt}')


if __name__ == '__main__':
    sys.exit(main())
