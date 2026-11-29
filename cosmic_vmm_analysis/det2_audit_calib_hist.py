#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Full-resolution pdo ADC spectrum of every VMM channel of a run (det2 audit, threshold calibration, 29 Nov 2026).

For each run: every capture file of its sub-run (or an evenly spaced sample up to --max-mb) is decoded word by word
(same hit word as coincidence_check.read_times: VM3 payload, 6-byte words from offset 16, hit when d2 bit 15 is set,
vmm = d1>>22 & 0x1F, adc = d1>>12 & 0x3FF, channel = d2>>8 & 0x3F, over-threshold flag = d2>>14 & 1). No timing, no
selection: ALL hits. Two histograms per (vmm, channel), 1 ADC count per bin:

    H1[32, 64, 1024]   hits with the over-threshold flag set (the channel fired itself)
    H0[32, 64, 1024]   hits with the flag clear (neighbour read-outs, sng 1: the ADC of a channel that did not fire)

and the applied chip configuration read from run_N/p2b-config-*.txt: per chip sdt, sg, sng, sfm, sdp10 (LAST value in
the file wins, as in the slow control), per channel sd (trim), sm (mask), st (test pulse enable).

Output: OUT_DIR/hist_run<N>.npz  (H1, H0 uint32; cfg; files used / total; bytes; sdt[32]; sg[32]; sng[32]; sd[32,64];
sm[32,64]; stp[32,64]; first and last file names).

Usage: det2_audit_calib_hist.py RUNS_DIR OUT_DIR RUN [RUN ...] [--max-mb 0]
"""
import argparse
import glob
import os
import re
import struct
import sys

import numpy as np

LINE = re.compile(r'Hyb\s+(\d+)\s+Vmm\s+(\d+)\s+Reg\s+(\S+)\s+Field\s+(\w+)\s+(\d+)')


def chip_config(path):
    """applied config -> dict of arrays; -1 where the file does not set the field (base config value applies)"""
    out = {k: np.full(32, -1, np.int32) for k in ('sg', 'sng', 'sfm', 'sdp10', 'spi1', 'spi2', 'st_chip', 'sp')}
    ch = {k: np.full((32, 64), -1, np.int32) for k in ('sd', 'sm', 'stp')}
    for line in open(path):
        line = line.split('#')[0]
        m = LINE.search(line)
        if not m:
            continue
        hyb, vmm, reg, field, val = int(m[1]), int(m[2]), m[3], m[4], int(m[5])
        v = 2 * hyb + vmm
        if v >= 32:
            continue
        mc = re.match(r'channel\[(\d+|\*)\]', reg)
        if mc:
            key = {'sd': 'sd', 'sm': 'sm', 'st': 'stp'}.get(field)
            if key is None:
                continue
            if mc[1] == '*':
                ch[key][v, :] = val
            else:
                ch[key][v, int(mc[1])] = val
        elif field == 'sdt':
            out['spi1' if reg == 'bank1spi1' else 'spi2'][v] = val
        elif field == 'st':
            out['st_chip'][v] = val
        elif field in out:
            out[field][v] = val
    out['sdt'] = np.where((out['spi1'] >= 0) & (out['spi2'] >= 0), out['spi2'] * 64 + out['spi1'], -1)
    out.update(ch)
    return out


WORD = np.dtype([('d1', '>u4'), ('d2', '>u2')])


def _flush(parts, H):
    w = np.frombuffer(b''.join(parts), dtype=WORD)
    d2 = w['d2']
    hit = (d2 & 0x8000) != 0
    d1 = w['d1'][hit].astype(np.int64)
    d2 = d2[hit].astype(np.int64)
    idx = (((d2 >> 14) & 1) << 21) | (((d1 >> 22) & 0x1F) << 16) | (((d2 >> 8) & 0x3F) << 10) | ((d1 >> 12) & 0x3FF)
    H += np.bincount(idx, minlength=1 << 22)
    return int(hit.sum())


def hist_file(path, H, flush_bytes=24 << 20):
    """adds the hits of one pcapng to H (flat, index flag * 2^21 + vmm * 2^16 + ch * 2^10 + adc). Returns hits.
    The file is streamed block by block and decoded every flush_bytes of payload (captures of several GB exist)."""
    un = struct.unpack_from
    parts, acc, nh = [], 0, 0
    with open(path, 'rb', buffering=16 << 20) as f:
        head = f.read(12)
        if len(head) < 12 or un('<I', head, 8)[0] != 0x1A2B3C4D:
            print(f'{path}: not a little-endian pcapng, skipped', flush=True)
            return 0
        f.seek(0)
        while True:
            hdr = f.read(8)
            if len(hdr) < 8:
                break
            bt, bl = un('<II', hdr)
            if bl < 12:
                break
            body = f.read(bl - 8)
            if len(body) < bl - 8:
                break
            if bt != 6:
                continue
            caplen = un('<I', body, 12)[0]
            et = body[32:34]
            off = 14
            if et == b'\x81\x00':
                off = 18
            elif et != b'\x08\x00':
                continue
            if caplen < off + 28 or body[20 + off + 9] != 17:
                continue
            p0 = 20 + off + (body[20 + off] & 0x0F) * 4 + 8
            plen = 20 + caplen - p0
            if plen < 22 or body[p0 + 4:p0 + 7] != b'VM3':
                continue
            nw = (plen - 22 + 5) // 6
            parts.append(body[p0 + 16:p0 + 16 + 6 * nw])
            acc += 6 * nw
            if acc >= flush_bytes:
                nh += _flush(parts, H)
                parts, acc = [], 0
    if parts:
        nh += _flush(parts, H)
    return nh


def sample(files, max_bytes):
    """evenly spaced files up to max_bytes (0 = all)"""
    if not max_bytes:
        return files
    sizes = [os.path.getsize(f) for f in files]
    tot = sum(sizes)
    if tot <= max_bytes:
        return files
    k = max(1, int(len(files) * max_bytes / tot))
    pick = np.unique(np.linspace(0, len(files) - 1, k).round().astype(int))
    return [files[i] for i in pick]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('runs_dir'); ap.add_argument('out_dir'); ap.add_argument('runs', nargs='+', type=int)
    ap.add_argument('--max-mb', type=float, default=0, help='evenly spaced sample of the capture files up to this')
    ap.add_argument('--force', action='store_true', help='redo existing outputs')
    a = ap.parse_args()
    for r in a.runs:
        rdir = os.path.join(a.runs_dir, f'run_{r}')
        subs = sorted(glob.glob(os.path.join(rdir, 'cfg_*')))
        if not subs:
            print(f'run_{r}: no sub-run', flush=True)
            continue
        for si, sdir in enumerate(subs):
            sub = os.path.basename(sdir)
            cfgs = glob.glob(os.path.join(rdir, 'p2b-config-*' + sub[len('cfg'):] + '.txt'))
            conf = chip_config(cfgs[0]) if cfgs else {}
            tag = f'run{r}' if len(subs) == 1 else f'run{r}_{si}'
            out = os.path.join(a.out_dir, f'hist_{tag}.npz')
            if os.path.exists(out) and not a.force:
                print(f'run_{r} {sub}: exists', flush=True)
                continue
            files = sorted(glob.glob(os.path.join(sdir, 'raw_daq_data', '*.pcapng')))
            use = sample(files, a.max_mb * 1e6)
            H = np.zeros(1 << 22, np.int64)
            nh = nb = 0
            for f in use:
                try:
                    nh += hist_file(f, H)
                    nb += os.path.getsize(f)
                except Exception as e:                       # a truncated capture must not lose the run
                    print(f'{f}: {e!r}', flush=True)
            H = H.reshape(2, 32, 64, 1024)
            tmp = f'/tmp/calib_hist_{os.getpid()}_{tag}.npz'
            np.savez_compressed(tmp, H1=H[1].astype(np.uint32), H0=H[0].astype(np.uint32), run=r, cfg=sub,
                                files_used=len(use), files_total=len(files), bytes=nb, hits=nh,
                                first=os.path.basename(use[0]) if use else '', last=os.path.basename(use[-1]) if use else '',
                                has_config=bool(cfgs), **conf)
            with open(tmp, 'rb') as s, open(out, 'wb') as d:      # EOS: plain copy (cp -p fails there)
                d.write(s.read())
            os.remove(tmp)
            print(f'run_{r} {sub}: {len(use)}/{len(files)} files, {nb / 1e6:.0f} MB, {nh} hits '
                  f'({int(H[0].sum())} flag 0) -> {out}', flush=True)


if __name__ == '__main__':
    sys.exit(main())
