#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figures of the det2 VMM missed-muon audit (29 Nov 2026) from breakdown/results.json and results_det5.json.

Usage: det2_audit_figures.py [--dir AUDIT_DIR]   -> AUDIT_DIR/breakdown/fig_*.png
"""
import argparse
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import det2_audit_breakdown as B        # noqa: E402

C = dict(vmm='#eb6834', dream='#2a78d6', thr='#f2a93b', det='#5b6b7b', bad='#8e44ad', small='#9aa5b1', rest='#d9534f', ok='#1baf7a')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=B.DEF_DIR)
    a = ap.parse_args()
    O = os.path.join(a.dir, 'breakdown')
    R = json.load(open(os.path.join(O, 'results.json')))
    R5 = json.load(open(os.path.join(O, 'results_det5.json'))) if os.path.exists(os.path.join(O, 'results_det5.json')) else None
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25, 'axes.spines.top': False, 'axes.spines.right': False})

    # 1. budget
    bud = R['budget'][:-1]
    tot = R['budget'][-1]['value']
    fig, ax = plt.subplots(figsize=(11, 1.9))
    cols = [C['det'], C['thr'], C['bad'], C['small'], C['small'], C['small'], C['small'], C['rest']]
    x = 0
    for (b, c) in zip(bud, cols):
        v = 100 * b['value']
        ax.barh(0, v, left=x, color=c, edgecolor='white')
        if v > 0.6:
            ax.text(x + v / 2, 0, f'{v:.1f}', ha='center', va='center', color='white', fontweight='bold')
        x += v
    ax.set_xlim(0, 100 * tot * 1.01)
    ax.set_yticks([])
    ax.set_xlabel(f'% of the tested muons of det2 on the VMM stand that leave no hit (total {100 * tot:.1f} %)')
    lab = ['chamber: nothing for DREAM either', 'VMM threshold on the low tail', 'pads far above prediction', 'dead time, chain loss, HV, time window', None, None, None, 'not attributed']
    h = [plt.Rectangle((0, 0), 1, 1, color=c) for c, l in zip(cols, lab) if l]
    ax.legend(h, [l for l in lab if l], ncol=3, loc='lower left', bbox_to_anchor=(0.0, 1.04), frameon=False, fontsize=9)
    ax.grid(False)
    fig.tight_layout()
    fig.savefig(os.path.join(O, 'fig_budget.png'), dpi=130, bbox_inches='tight')
    plt.close(fig)

    # 2. angle
    T = pd.DataFrame(R['by_tan']).iloc[:7]
    xc = [0.025, 0.075, 0.125, 0.175, 0.225, 0.275, 0.35]
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    ax.errorbar(xc, T.silent, T.err, fmt='o', color=C['vmm'], label='VMM stand: silent', capsize=2)
    ax.errorbar(xc, T.pred, T.dream_err, fmt='s-', color=C['thr'], label='DREAM spectrum cut at the VMM threshold', capsize=2)
    ax.plot(xc, T.pred_DREAM0, 'd--', color=C['dream'], label='DREAM at its own threshold (2.5 % of the median)')
    ax.set_xlabel('tan(theta) of the track')
    ax.set_ylabel('muons without a hit [%]')
    ax.set_ylim(0, 17)
    ax.legend(frameon=False, fontsize=9, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    fig.savefig(os.path.join(O, 'fig_angle.png'), dpi=130, bbox_inches='tight')
    plt.close(fig)

    # 3. closure: predicted vs observed
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    ax.plot([0, 45], [0, 45], color='k', lw=0.8)
    cf = pd.DataFrame(R['by_cfg'])
    lo = cf[~cf.cfg.str.startswith('g9')]
    hi = cf[cf.cfg.str.startswith('g9')]
    ax.errorbar(lo.pred, lo.silent, lo.err, fmt='o', color=C['vmm'], label='weekend, gain 3 / 4.5 / 6 (7 configurations)', capsize=2)
    ax.errorbar(hi.pred, hi.silent, hi.err, fmt='^', color=C['bad'], label='weekend, gain 9', capsize=2)
    z = pd.DataFrame(R['by_zT'])
    ax.errorbar(z.pred, z.silent, z.err, fmt='s', mfc='none', color=C['thr'], label='weekend, by threshold / local signal', capsize=2)
    if 'kscan' in R:
        k = pd.DataFrame(R['kscan'])
        ax.errorbar(100 * k.pred, 100 * k.silent, 100 * k.err, fmt='D', color=C['dream'], label='threshold scan 3-5 Nov (K -12 ... +64)', capsize=2)
    if R5:
        g = R5['groups']['connector 5 (chips 12, 13), all pads']
        ax.errorbar([100 * g['pred']], [100 * g['silent']], [100 * g['err']], fmt='*', ms=13, color=C['ok'], label='det5 at the same position, connector 5')
    ax.set_xlabel('predicted from the DREAM spectrum of the chamber and the VMM threshold [%]')
    ax.set_ylabel('silent on the VMM stand [%]')
    ax.set_xlim(5, 42)
    ax.set_ylim(5, 45)
    ax.legend(frameon=False, fontsize=8.5, loc='upper left')
    fig.tight_layout()
    fig.savefig(os.path.join(O, 'fig_closure.png'), dpi=130)
    plt.close(fig)

    # 4. spectra
    S = R['spectrum']['survival']
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for a_, xl in ((ax[0], (0, 3.3)), (ax[1], (0, 0.6))):
        a_.plot(S['z'], 100 * np.array(S['dream']), color=C['dream'], lw=2, label='DREAM bench, 25 Nov (same angles)')
        for g, ls in (('g3', '-'), ('g4.5', '--'), ('g6', ':')):
            a_.plot(S['z'], 100 * np.array(S[g]), ls, color=C['vmm'], label=f'VMM stand, gain {g[1:]}')
        a_.set_xlim(*xl)
        a_.set_xlabel('pulse height of the largest pad / local median signal')
    ax[0].set_ylabel('muons above that pulse height [%]')
    ax[0].set_ylim(0, 100)
    ax[1].set_ylim(60, 100)
    ax[0].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(O, 'fig_spectrum.png'), dpi=130)
    plt.close(fig)

    # 5. pads
    P = pd.DataFrame(R['pads'])
    P = P[P.n >= 30]
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.9))
    for a_, col, lab, vm in ((ax[0], 100 * P.sil, 'VMM silent [%]', (0, 40)), (ax[1], 100 * P.pred, 'predicted from DREAM [%]', (0, 40)),
                             (ax[2], P.zsc, '(silent - prediction - constant) / sigma', (-5, 5))):
        s = a_.scatter(P.cx, P.cy, c=col, s=42, marker='s', vmin=vm[0], vmax=vm[1], cmap='RdBu_r' if 'sigma' in lab else 'viridis')
        plt.colorbar(s, ax=a_, shrink=0.8)
        a_.set_title(lab, fontsize=10)
        a_.set_aspect('equal')
        a_.grid(False)
        a_.set_xlabel('pad x [mm]')
    ax[0].set_ylabel('pad y [mm]')
    fig.tight_layout()
    fig.savefig(os.path.join(O, 'fig_pads.png'), dpi=120)
    plt.close(fig)

    # 6. DREAM anatomy of the tail (stage 59 budget)
    if 'dream_budget' in R:
        b = pd.DataFrame(R['dream_budget'])
        cols_ = b.columns.tolist()
        b = b[b['sample'] == 'conn3-5']
        try:
            sp, bp, tf, di = 'small_pillars', 'big_pillars', 'tail_far', 'distant'
            labs = [t.replace('DREAM hit rule', 'DREAM rule\n(x = 0.025)') for t in b['threshold'].astype(str)]
            fig, ax = plt.subplots(figsize=(6.6, 3.8))
            bot = np.zeros(len(b))
            for c, col, l in ((sp, C['dream'], 'small pillars (3 mm lattice)'), (bp, C['det'], 'big pillars'), (tf, C['thr'], 'low tail far from pillars'), (di, C['small'], 'hit only far from the track')):
                ax.bar(range(len(b)), b[c], bottom=bot, color=col, label=l)
                bot += b[c].to_numpy()
            ax.set_xticks(range(len(b)))
            ax.set_xticklabels(labs)
            ax.set_xlabel('threshold as a fraction x of the median signal')
            ax.set_ylabel('lost tracks on the DREAM bench [%]')
            ax.legend(frameon=False, fontsize=9)
            fig.tight_layout()
            fig.savefig(os.path.join(O, 'fig_dream_tail.png'), dpi=130)
            plt.close(fig)
        except Exception as e:      # column names of stage 59 changed
            print('dream budget figure skipped:', e)

    # 7. det5 by chip
    if R5:
        d = pd.DataFrame(R5['by_chip'])
        fig, ax = plt.subplots(figsize=(6.2, 3.8))
        ax.errorbar(d.pv, d.silent, d.err, fmt='o', color=C['vmm'], label='det5 on the VMM stand: silent', capsize=2)
        ax.plot(d.pv, d.pred, 's-', color=C['thr'], label='predicted from DREAM det5 and the threshold')
        ax.set_xlabel('VMM chip (8, 9 = connector 3; 10, 11 = connector 4; 12, 13 = connector 5)')
        ax.set_ylabel('muons without a hit [%]')
        ax.set_ylim(0, 28)
        ax.legend(frameon=False, fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(O, 'fig_det5.png'), dpi=130)
        plt.close(fig)
    print('figures in', O)


if __name__ == '__main__':
    sys.exit(main())
