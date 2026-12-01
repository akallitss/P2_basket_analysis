#!/usr/bin/env python3
"""Figures for the pedagogical det2 efficiency deck (weekly meeting, Dec 2026).

Schematics (bench, Micromegas cross-section, pillar shadow, lattice, threshold) and simplified redraws of the
det2 cosmic-bench results (25 Nov long run 430/730 V, connectors 2-9; stage 41/42/49/59/60 outputs and the
audits of 27-29 Nov). Every number is taken from those outputs or audit tables (sources in the comments).

Usage: python make_figs.py OUTDIR
"""
import csv
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle, RegularPolygon

OUT = sys.argv[1].rstrip('/') + '/'
R = ('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/'
     'p2_det2_long_run_430_repositioned_11-25-26/long_run_det2_430_730/')

RED, NAVY, TEAL, GREY = '#E50019', '#3E4A83', '#0093A7', '#6B6B6B'
AMBER, GREEN, DARK, LIGHT = '#E8A33D', '#2E8B3E', '#262626', '#F2F2F2'
PALE = '#A9AEC9'

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 14, 'axes.titlesize': 15, 'axes.labelsize': 14,
    'xtick.labelsize': 13, 'ytick.labelsize': 13, 'legend.fontsize': 12, 'axes.edgecolor': '#808080',
    'axes.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
    'grid.color': '#E6E6E6', 'grid.linewidth': 0.8, 'axes.axisbelow': True, 'text.color': DARK,
    'axes.labelcolor': DARK, 'xtick.color': '#404040', 'ytick.color': '#404040', 'savefig.dpi': 200,
})


def save(fig, name):
    fig.savefig(OUT + name, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', name)


def blank(ax):
    ax.set_axis_off()
    ax.set_aspect('equal')


def arrow(ax, x1, y1, x2, y2, c=GREY, lw=1.6, ms=14, style='-|>'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, mutation_scale=ms, color=c, lw=lw))


# ================================================================ 1. the cosmic bench
def fig_bench():
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    blank(ax)
    W = 6.0
    planes = [(9.2, 'tracker plane (M3)'), (8.6, 'tracker plane (M3)'), (4.6, 'det2 (P2 chamber under test)'),
              (1.0, 'tracker plane (M3)'), (0.4, 'tracker plane (M3)')]
    for y, lab in planes:
        test = 'det2' in lab
        ax.add_patch(Rectangle((0, y - 0.09), W, 0.18, color=RED if test else NAVY, lw=0))
        ax.text(W + 0.25, y, lab, va='center', fontsize=13, color=RED if test else NAVY,
                fontweight='bold' if test else 'normal')
    ax.add_patch(Rectangle((0.5, -0.55), 5.0, 0.3, color=GREY, lw=0))
    ax.text(W + 0.25, -0.4, 'scintillator: "a muon is here"', va='center', fontsize=13, color=GREY)
    # the muon
    x_top, x_bot = 1.6, 4.3
    yt, yb = 10.0, -0.7
    ax.plot([x_top, x_bot], [yt, yb], color=DARK, lw=2.2)
    ax.text(x_top - 0.15, yt + 0.05, 'cosmic muon', ha='right', va='bottom', fontsize=13)
    xm = x_top + (x_bot - x_top) * (yt - 4.6) / (yt - yb)
    for y in (9.2, 8.6, 1.0, 0.4):
        xx = x_top + (x_bot - x_top) * (yt - y) / (yt - yb)
        ax.plot(xx, y, 'o', ms=8, color='white', mec=NAVY, mew=2)
    # predicted point and search circle (drawn as an ellipse in perspective)
    from matplotlib.patches import Ellipse
    ax.add_patch(Ellipse((xm, 4.6), 2.0, 0.55, fill=False, ec=GREEN, lw=2.2, ls='--'))
    ax.plot(xm, 4.6, marker='x', ms=13, mew=3, color=DARK)
    ax.annotate('predicted point\n(from the 4 tracker planes)', xy=(xm + 0.05, 4.75), xytext=(3.0, 6.4), fontsize=12.5,
                ha='left', arrowprops=dict(arrowstyle='-|>', color=GREY, lw=1.4))
    ax.annotate('look for a det2 hit\nwithin 20 mm', xy=(xm + 0.9, 4.45), xytext=(4.4, 2.6), fontsize=12.5,
                color=GREEN, ha='left', arrowprops=dict(arrowstyle='-|>', color=GREEN, lw=1.4))
    ax.set_xlim(-0.6, 11.6)
    ax.set_ylim(-1.0, 10.6)
    save(fig, 'bench.png')


# ================================================================ 2. how a Micromegas sees a muon
def fig_mm():
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    blank(ax)
    L = 10.0
    yd, ym, yp = 5.0, 1.0, 0.0          # drift cathode, mesh, pads (amplification gap exaggerated)
    ax.add_patch(Rectangle((0, yd), L, 0.12, color=NAVY))
    ax.text(L + 0.2, yd + 0.06, 'drift electrode', va='center', fontsize=12.5, color=NAVY)
    ax.plot([0, L], [ym, ym], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
    ax.text(L + 0.2, ym, 'micro-mesh', va='center', fontsize=12.5)
    for i, x0 in enumerate([0.15, 3.55, 6.95]):
        ax.add_patch(Rectangle((x0, yp - 0.22), 3.2, 0.22, color='#C8A24A'))
    ax.text(L + 0.4, yp - 0.11, 'readout pads (12 mm)', va='center', fontsize=12.5, color='#8A6D1F')
    for x in (2.3, 7.6):            # pillars hold the mesh
        ax.add_patch(Rectangle((x - 0.18, yp), 0.36, ym - yp, color=GREY))
    ax.annotate('pillar (holds the mesh)', xy=(7.6, 0.5), xytext=(8.3, 2.0), fontsize=12, color=GREY,
                arrowprops=dict(arrowstyle='-|>', color=GREY, lw=1.2))
    # gaps
    ax.annotate('', xy=(-0.35, ym), xytext=(-0.35, yd), arrowprops=dict(arrowstyle='<->', color=TEAL, lw=1.6))
    ax.text(-0.5, (ym + yd) / 2, 'drift gap\n~4 mm', ha='right', va='center', fontsize=12.5, color=TEAL)
    ax.annotate('', xy=(-0.35, yp), xytext=(-0.35, ym), arrowprops=dict(arrowstyle='<->', color=RED, lw=1.6))
    ax.text(-0.5, (ym + yp) / 2, 'amplification\n0.13 mm', ha='right', va='center', fontsize=12.5, color=RED)
    # the muon and its clusters
    xa, xb = 4.0, 5.2
    ax.plot([xa, xb], [yd + 0.9, yp - 0.6], color=DARK, lw=2.2)
    ax.text(xa - 0.1, yd + 0.95, 'muon', ha='right', fontsize=13)
    rng = np.random.default_rng(3)
    ys = np.sort(rng.uniform(ym + 0.25, yd - 0.15, 11))
    for k, y in enumerate(ys):
        x = xa + (xb - xa) * (yd + 0.9 - y) / (yd + 0.9 - yp + 0.6)
        n = 1 + (k % 3 == 0) + (k == 6) * 2
        for j in range(n):
            ax.plot(x + 0.09 * j, y, 'o', ms=5.5, color=TEAL)
        if k in (1, 4, 8):
            arrow(ax, x + 0.25, y, x + 0.25, ym + 0.08, c=TEAL, lw=1.0, ms=10)
    ax.text(5.6, 3.6, '~3 clusters of electrons per mm\n(only ~12 in the whole gap!)', fontsize=12.5, color=TEAL)
    # avalanche
    xc = 4.95
    ax.add_patch(Polygon([[xc, ym], [xc - 0.45, yp + 0.05], [xc + 0.45, yp + 0.05]], color=RED, alpha=0.85))
    ax.annotate('avalanche (x ~10 000)', xy=(xc + 0.3, 0.4), xytext=(5.9, -0.65), fontsize=12, color=RED,
                arrowprops=dict(arrowstyle='-|>', color=RED, lw=1.2))
    ax.set_xlim(-2.6, 14.2)
    ax.set_ylim(-1.0, 6.3)
    save(fig, 'micromegas.png')


# ================================================================ 3. the pillar shadow
def fig_shadow():
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.6))
    for ax, (ttl, ang) in zip(axs, [('Vertical muon right above a pillar', 0.0),
                                    ('Inclined muon (13°, like P2 electrons)', 13.0)]):
        blank(ax)
        yd, ym, yp = 4.0, 0.55, 0.0
        ax.add_patch(Rectangle((-2.5, yd), 5.0, 0.1, color=NAVY))
        ax.plot([-2.5, 2.5], [ym, ym], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
        ax.add_patch(Rectangle((-2.5, yp - 0.15), 5.0, 0.15, color='#C8A24A'))
        ax.add_patch(Rectangle((-0.4, yp), 0.8, ym - yp, color=GREY))
        t = np.tan(np.radians(ang))
        x0 = -0.15 if ang else 0.0                   # x of the track at the top of the gap
        xt = lambda yy: x0 + t * (yd - yy)
        ax.plot([xt(yd + 0.4), xt(-0.5)], [yd + 0.4, -0.5], color=DARK, lw=2.0)
        for y in np.linspace(ym + 0.35, yd - 0.25, 9):
            x = xt(y)
            dead = abs(x) < 0.4
            c = GREY if dead else TEAL
            ax.plot(x, y, 'o', ms=6, color=c, zorder=3)
            arrow(ax, x, y - 0.1, x, ym + 0.05, c=c, lw=0.9, ms=8)
            if not dead:
                ax.add_patch(Polygon([[x, ym], [x - 0.2, yp + 0.02], [x + 0.2, yp + 0.02]], color=RED, alpha=0.8))
        ax.text(2.55, 3.4, 'grey: electron\nlost on the pillar', ha='right', fontsize=11.5, color=GREY)
        ax.set_title(ttl, fontsize=14, color=DARK)
        ax.set_xlim(-2.6, 2.6)
        ax.set_ylim(-1.3, 4.7)
        if ang:
            ax.text(0, -0.75, 'charge spread over 4 mm x tan(13°) ≈ 0.9 mm:\nonly part falls on the pillar → smaller signal',
                    ha='center', va='center', fontsize=12.5, color=DARK)
        else:
            ax.text(0, -0.75, 'all electrons land on the pillar:\nno avalanche → no signal at all',
                    ha='center', va='center', fontsize=12.5, color=RED)
    save(fig, 'shadow.png')


# ================================================================ 4. drawing vs data lattice
def hexlat(pitch, x0, y0, size):
    pts = []
    dy = pitch * np.sqrt(3) / 2
    for j in range(-2, int(size / dy) + 3):
        for i in range(-2, int(size / pitch) + 3):
            pts.append((x0 + i * pitch + (j % 2) * pitch / 2, y0 + j * dy))
    return [(x, y) for x, y in pts if -0.5 <= x <= size + 0.5 and -0.5 <= y <= size + 0.5]


def fig_lattice():
    fig, axs = plt.subplots(1, 2, figsize=(9.6, 5.0))
    S = 12.0
    for ax, (ttl, p, col, frac) in zip(axs, [('What the drawing says', 4.0, PALE, '3.6 %'),
                                            ('What the data say', 3.0, RED, '6.5 %')]):
        blank(ax)
        ax.add_patch(Rectangle((0, 0), S, S, fill=False, ec='#C8A24A', lw=3))
        for x, y in hexlat(p, 0.7, 0.9, S):
            if 0.3 < x < S - 0.3 and 0.3 < y < S - 0.3:
                ax.add_patch(Circle((x, y), 0.4, color=col))
        ax.set_title(f'{ttl}\npillars every {p:.0f} mm', fontsize=14)
        ax.text(S / 2, -1.2, f'pillars cover {frac} of the area', ha='center', fontsize=13.5,
                color=RED if p == 3 else GREY, fontweight='bold' if p == 3 else 'normal')
        ax.set_xlim(-0.5, S + 0.5)
        ax.set_ylim(-2.2, S + 0.3)
    fig.text(0.5, 0.0, 'one 12 x 12 mm pad, 0.8 mm pillars, drawn to scale', ha='center', fontsize=12, color=GREY)
    save(fig, 'lattice.png')


# ================================================================ 5. shadow profile vs angle (audit pillar §2 table)
def fig_profile():
    d = np.array([0.125, 0.375, 0.625, 0.875, 1.125, 1.375, 1.625])
    rows = {'almost vertical (0-4°)': ([26.6, 18.8, 8.0, 5.0, 2.7, 1.7, 1.3], RED),
            '8-12°': ([16.4, 8.6, 5.2, 2.5, 1.4, 1.4, 1.4], AMBER),
            '16-20°': ([1.3, 1.9, 1.6, 1.8, 1.1, 1.1, 0.5], NAVY)}
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    for lab, (v, c) in rows.items():
        ax.plot(d, v, '-o', color=c, lw=2.2, ms=7, mec='white', mew=1.5)
        ax.text(d[0] + 0.07, v[0] + (0.6 if c != NAVY else 0.8), lab, color=DARK, fontsize=12.5, va='bottom')
    ax.axvspan(0, 0.4, color=LIGHT, zorder=0)
    ax.text(0.2, 5.5, 'pillar\nradius', ha='center', fontsize=11.5, color=GREY)
    ax.set_xlabel('distance from the muon to the nearest pillar centre [mm]')
    ax.set_ylabel('muons with no hit [%]')
    ax.set_xlim(0, 1.75)
    ax.set_ylim(0, 30)
    save(fig, 'profile.png')


# ================================================================ 6. shadow vs drift field (audit pillar §2, 11-24 series)
def fig_field():
    E = ['< 200', '200-400', '400-600', '600-800', '800-1000', '1000-1200']
    v = [9.4, 7.2, 2.8, 2.8, 1.4, 1.3]
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    cols = [PALE] * 6
    cols[3] = NAVY
    cols[4] = GREEN
    b = ax.bar(range(6), v, color=cols, width=0.7)
    for i, val in enumerate(v):
        ax.text(i, val + 0.2, f'{val:.1f}', ha='center', fontsize=13)
    ax.text(3, 4.1, 'today\n(750 V/cm)', ha='center', fontsize=12, color=NAVY)
    ax.text(4, 2.6, 'drift at\n830 V', ha='center', fontsize=12, color=GREEN)
    ax.set_xticks(range(6))
    ax.set_xticklabels([e.replace('-', '-\n') for e in E], fontsize=12)
    ax.set_xlabel('drift field [V/cm]  (mesh at 430 V)')
    ax.set_ylabel('extra lost vertical muons\nfrom the pillars [points]')
    ax.set_ylim(0, 10.8)
    ax.grid(axis='x', visible=False)
    save(fig, 'field.png')


# ================================================================ 7. maps: drift gap and gain (stage 49 pads.csv)
def read_pads():
    rows = list(csv.DictReader(open(R + '49_deform_decomposition/pads.csv')))
    f = lambda k: np.array([float(r[k]) if r[k] not in ('', 'nan') else np.nan for r in rows])
    return f('pad_cx'), f('pad_cy'), f('gap'), f('lnG')


def fig_maps():
    x, y, gap, lnG = read_pads()
    gap = gap * 1.11            # dry-gas mm -> measured drift velocity (audit deformation §8, factor 1.11)
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 5.0))
    m = np.isfinite(gap)
    sc = axs[0].scatter(x[m], y[m], c=np.clip(gap[m], 3.3, 7.5), cmap='Blues', marker='s', s=34, vmin=3.0, vmax=7.5,
                        edgecolors='none')
    cb = fig.colorbar(sc, ax=axs[0], shrink=0.85)
    cb.set_label('drift gap [mm]')
    axs[0].set_title('Drift gap (from the pulse timing)', loc='left')
    axs[0].annotate('thick ridge\n~7 mm', xy=(225, 285), xytext=(70, 380), fontsize=12.5,
                    arrowprops=dict(arrowstyle='-|>', color=DARK, lw=1.3))
    axs[0].annotate('thin centre\n~3.7 mm', xy=(378, 279), xytext=(470, 400), fontsize=12.5,
                    arrowprops=dict(arrowstyle='-|>', color=DARK, lw=1.3))
    m = np.isfinite(lnG)
    g = np.exp(lnG[m])
    sc = axs[1].scatter(x[m], y[m], c=g, cmap='RdBu_r', marker='s', s=34, vmin=0.5, vmax=1.5, edgecolors='none')
    cb = fig.colorbar(sc, ax=axs[1], shrink=0.85)
    cb.set_label('gain / chamber median')
    axs[1].set_title('Gain (drift-gap effect removed)', loc='left')
    for ax in axs:
        ax.set_aspect('equal')
        ax.set_xlim(60, 620)
        ax.set_ylim(0, 490)
        ax.set_xlabel('x [mm]')
        ax.grid(False)
        ax.set_xticks([100, 300, 500])
        ax.set_yticks([100, 300])
    axs[0].set_ylabel('y [mm]')
    save(fig, 'maps.png')


# ================================================================ 8. what the gap does (stage 49 classes + stage 60 data)
def fig_gap_effects():
    gaps = ['3.7', '4.4', '5.3', '7.0']           # gap classes x 1.11
    amp = [982, 1104, 1452, 1859]
    lost_dream = [4.6, 4.1, 3.3, 1.8]             # no hit near the track (the 96 % rule), stage 60 part A (was the
                                                  # stage-49 no-hit-in-event share 3.8 / 3.4 / 2.4 / 0.9 before 1 Dec)
    lost_vmm = [10.7, 9.2, 7.1, 3.7]              # x = 0.140 (STUDY_vmm_efficiency_outlook §2)
    st = [19.8, 21.1, 24.7, 32.4]
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.3))
    xs = np.arange(4)
    axs[0].bar(xs, amp, color=TEAL, width=0.65)
    axs[0].set_title('signal size [ADC, median]')
    for i, v in enumerate(amp):
        axs[0].text(i, v + 30, f'{v}', ha='center', fontsize=12.5)
    axs[0].set_ylim(0, 2100)
    w = 0.36
    axs[1].bar(xs - w / 2, lost_dream, w, color=NAVY, label='DREAM threshold')
    axs[1].bar(xs + w / 2, lost_vmm, w, color=RED, label='VMM threshold')
    for i in range(4):
        axs[1].text(i - w / 2, lost_dream[i] + 0.2, f'{lost_dream[i]:.1f}', ha='center', fontsize=11.5)
        axs[1].text(i + w / 2, lost_vmm[i] + 0.2, f'{lost_vmm[i]:.1f}', ha='center', fontsize=11.5)
    axs[1].set_title('muons lost [%]')
    axs[1].legend(frameon=False, loc='upper right')
    axs[1].set_ylim(0, 13.5)
    axs[2].bar(xs, st, color=AMBER, width=0.65)
    for i, v in enumerate(st):
        axs[2].text(i, v + 0.5, f'{v:.0f}', ha='center', fontsize=12.5)
    axs[2].set_title('time resolution [ns]')
    axs[2].set_ylim(0, 37)
    for ax in axs:
        ax.set_xticks(xs)
        ax.set_xticklabels(gaps)
        ax.set_xlabel('local drift gap [mm]')
        ax.grid(axis='x', visible=False)
    fig.tight_layout(w_pad=2.5)
    save(fig, 'gap_effects.png')


# ================================================================ 9. gain thirds (stage 59 summary, connectors 3-5)
def fig_gain_effect():
    lab = ['lowest-gain third', 'middle third', 'highest-gain third']
    dream = [6.3, 3.9, 3.0]
    vmm = [13.9, 10.2, 6.5]          # x = 0.15
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    xs = np.arange(3)
    w = 0.36
    ax.bar(xs - w / 2, dream, w, color=NAVY, label='DREAM threshold')
    ax.bar(xs + w / 2, vmm, w, color=RED, label='VMM-like threshold')
    for i in range(3):
        ax.text(i - w / 2, dream[i] + 0.25, f'{dream[i]:.1f}', ha='center', fontsize=12.5)
        ax.text(i + w / 2, vmm[i] + 0.25, f'{vmm[i]:.1f}', ha='center', fontsize=12.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(['low gain', 'middle', 'high gain'])
    ax.set_ylabel('muons lost [%]')
    ax.set_xlabel('pads sorted by their local gain (three equal groups)')
    ax.legend(frameon=False, loc='upper right')
    ax.set_ylim(0, 16)
    ax.grid(axis='x', visible=False)
    save(fig, 'gain_effect.png')


# ================================================================ 10. the threshold on the signal spectrum (stage 59 spectra.csv)
def fig_threshold():
    thr, L = [], []
    for r in csv.DictReader(open(R + '59_vmm_threshold_emulation/spectra.csv')):
        if (r['dataset'], r['sample'], r['split'], r['cls']) == ('long', 'conn3-5', 'all', 'all'):
            thr.append(float(r['thr']))
            L.append(float(r['L_near']))
    thr, L = np.array(thr), np.array(L)
    o = np.argsort(thr)
    thr, L = thr[o], L[o]
    med = 1142.0
    z = thr / med
    # density per unit z from the cumulative, smoothed
    zz = np.linspace(z[0], 1.35, 140)
    Lz = np.interp(zz, z, L)
    dens = np.gradient(Lz, zz)
    k = np.exp(-0.5 * (np.arange(-6, 7) / 2.5) ** 2)
    dens = np.convolve(dens, k / k.sum(), mode='same')
    dens[:4] = dens[4]
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    zd, zv = 28 / med, 0.140
    ax.fill_between(zz, 0, dens, color=PALE, lw=0)
    ax.fill_between(zz, 0, dens, where=zz <= zv, color=RED, alpha=0.75, lw=0)
    ax.plot(zz, dens, color=NAVY, lw=2)
    nos = L[0] * 100
    ax.bar(-0.035, nos / 100 / 0.05, width=0.05, color=DARK)
    ax.annotate(f'no signal at all ({nos:.0f} %)', xy=(-0.035, nos / 100 / 0.05 * 0.6), xytext=(0.3, 0.78), fontsize=12.5,
                va='center', arrowprops=dict(arrowstyle='-|>', color=DARK, lw=1.2))
    ax.axvline(zd, color=NAVY, lw=2, ls='--')
    ax.axvline(zv, color=RED, lw=2, ls='--')
    ax.annotate('DREAM threshold: 2.5 % of a typical muon', xy=(zd, 1.06), xytext=(0.3, 1.06), color=NAVY,
                fontsize=12.5, va='center', arrowprops=dict(arrowstyle='-|>', color=NAVY, lw=1.2))
    ax.annotate('VMM threshold: 14 % of a typical muon', xy=(zv, 0.93), xytext=(0.3, 0.93), color=RED,
                fontsize=12.5, va='center', arrowprops=dict(arrowstyle='-|>', color=RED, lw=1.2))
    Lv = np.interp(zv, z, L) * 100
    ax.annotate(f'lost only by the VMM:\n~{Lv - nos:.0f} % of the muons', xy=(0.09, 0.22), xytext=(0.3, 0.22),
                fontsize=12.5, color=RED, bbox=dict(fc='white', ec='none', alpha=0.9), arrowprops=dict(arrowstyle='-|>', color=RED, lw=1.4))
    ax.set_xlim(-0.08, 1.35)
    ax.set_ylim(0, 1.15)
    ax.set_yticks([])
    ax.set_xlabel('signal of the muon / signal of a typical muon')
    ax.set_ylabel('number of muons')
    ax.grid(False)
    save(fig, 'threshold.png')
    return nos, Lv


# ================================================================ 11. DREAM budget (stage 59 budget.csv, all connectors, DREAM hit rule)
def fig_budget_dream():
    parts = [('small pillars (shadow)', 1.62, RED), ('weak signal away from pillars', 1.27, AMBER),
             ('tracker points elsewhere', 0.88, PALE), ('big pillars', 0.21, GREY)]
    fig, ax = plt.subplots(figsize=(7.6, 3.9))
    tot = sum(p[1] for p in parts)
    left = 0
    for lab, v, c in parts:
        ax.barh(0, v, left=left, color=c, height=0.55, edgecolor='white', lw=2)
        left += v
    ax.text(tot + 0.08, 0, f'{tot:.1f} % lost', va='center', fontsize=14, fontweight='bold')
    ys = [0.75, -0.75, 0.75, -0.75]
    left = 0
    for (lab, v, c), yy in zip(parts, ys):
        xc = left + v / 2
        ax.annotate(f'{lab}\n{v:.1f}', xy=(xc, 0.3 * np.sign(yy)), xytext=(xc, yy), ha='center',
                    va='bottom' if yy > 0 else 'top', fontsize=12.5,
                    arrowprops=dict(arrowstyle='-', color=GREY, lw=1))
        left += v
    ax.set_xlim(0, 5.0)
    ax.set_ylim(-1.7, 1.7)
    ax.set_yticks([])
    ax.set_xlabel('muons lost [% of all muons]')
    ax.spines['left'].set_visible(False)
    ax.grid(axis='y', visible=False)
    save(fig, 'budget_dream.png')


# ================================================================ 12. DREAM bench vs VMM stand (VMM audit §11, measured pedestals)
def fig_vmm_stack():
    fig, ax = plt.subplots(figsize=(7.8, 5.0))
    bars = {
        'DREAM bench\n(25 Nov)': [('the chamber itself', 4.0, NAVY)],
        'VMM stand\n(19-22 Nov)': [('the chamber itself', 4.1, NAVY), ('threshold cuts small signals', 6.2, RED),
                                  ('6 bad VMM channels', 1.1, AMBER), ('dead time, timing window', 0.7, GREY),
                                  ('not yet explained', 1.6, '#D0D0D0')],
    }
    for i, (k, parts) in enumerate(bars.items()):
        b = 0
        for lab, v, c in parts:
            ax.bar(i, v, bottom=b, color=c, width=0.55, edgecolor='white', lw=2,
                   hatch='//' if 'not yet' in lab else None)
            if i == 1:
                ax.text(i + 0.33, b + v / 2, f'{lab}  {v:.1f}', va='center', fontsize=12.5)
            b += v
        ax.text(i, b + 0.3, '4.0 %' if i == 0 else '13.8 %', ha='center', fontsize=15, fontweight='bold')
    ax.text(0, 2.0, 'pillars,\nbig pillars,\nweak\nsignals', ha='center', va='center', fontsize=11.5, color='white')
    ax.set_xticks([0, 1])
    ax.set_xticklabels(list(bars.keys()))
    ax.set_xlim(-0.45, 2.6)
    ax.set_ylim(0, 15.5)
    ax.set_ylabel('muons with no hit [%]')
    ax.grid(axis='x', visible=False)
    save(fig, 'vmm_stack.png')


# ================================================================ 13. who are the muons only the VMM loses (stage 59 anatomy, x = 0.15)
def fig_who():
    cats = ['within 1 mm\nof a pillar', 'on a low-gain\npad (lowest third)', 'on a thin-gap\npad (< 4 mm)']
    allv = [39.9, 29.9, 9.5]
    lost = [68.9, 39.6, 10.9]
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    xs = np.arange(3)
    w = 0.36
    ax.bar(xs - w / 2, allv, w, color=PALE, label='all muons')
    ax.bar(xs + w / 2, lost, w, color=RED, label='muons DREAM sees but the VMM loses')
    for i in range(3):
        ax.text(i - w / 2, allv[i] + 1, f'{allv[i]:.0f} %', ha='center', fontsize=12.5)
        ax.text(i + w / 2, lost[i] + 1, f'{lost[i]:.0f} %', ha='center', fontsize=12.5, fontweight='bold')
    ax.set_xticks(xs)
    ax.set_xticklabels(cats)
    ax.set_ylabel('share of the group [%]')
    ax.set_ylim(0, 85)
    ax.legend(frameon=False, loc='upper right')
    ax.grid(axis='x', visible=False)
    save(fig, 'who.png')


# ================================================================ 14. roadmap (stage 60, STUDY_vmm_efficiency_outlook §1)
def fig_roadmap():
    steps = [('det2 today\n(VMM stand)', 86.2, 86.2, '22 ns', NAVY),
             ('+ fix 6 bad\nVMM channels', 87.5, 87.5, '22 ns', NAVY),
             ('+ new board:\n0.5 mm pillars\nevery 4.11 mm', 92.7, 93.8, '22 ns', GREEN),
             ('+ drift gap\n6 mm', 94.3, 94.6, '30 ns', AMBER)]
    fig, ax = plt.subplots(figsize=(9.4, 5.0))
    for i, (lab, lo, hi, ts, c) in enumerate(steps):
        mid = (lo + hi) / 2
        ax.bar(i, mid - 80, bottom=80, color=c, width=0.6)
        if hi > lo:
            ax.plot([i, i], [lo, hi], color=DARK, lw=2)
            ax.plot([i - 0.08, i + 0.08], [lo, lo], color=DARK, lw=2)
            ax.plot([i - 0.08, i + 0.08], [hi, hi], color=DARK, lw=2)
            ax.text(i, max(hi + 0.35, 95.5), f'{lo:.1f}-{hi:.1f} %', ha='center', fontsize=13, fontweight='bold')
        else:
            ax.text(i, hi + 0.35, f'{hi:.1f} %', ha='center', fontsize=13, fontweight='bold')
        ax.text(i, 81.0, f'time res.\n{ts}', ha='center', fontsize=11.5, color='white')
    ax.axhline(95, color=GREY, ls='--', lw=1.5)
    ax.text(-0.4, 95.25, 'ceiling ~95 %', ha='left', fontsize=12, color=GREY)
    ax.set_xticks(range(4))
    ax.set_xticklabels([s[0] for s in steps], fontsize=12.5)
    ax.set_ylim(80, 97.5)
    ax.set_ylabel('efficiency with the VMM [%]')
    ax.grid(axis='x', visible=False)
    save(fig, 'roadmap.png')


fig_bench()
fig_mm()
fig_shadow()
fig_lattice()
fig_profile()
fig_field()
fig_maps()
fig_gap_effects()
fig_gain_effect()
nos, Lv = fig_threshold()
print(f'threshold figure: no signal {nos:.2f} %, lost at x=0.14 {Lv:.2f} %')
fig_budget_dream()
fig_vmm_stack()
fig_who()
fig_roadmap()


# ================================================================ 15. how the drift gap is measured (one figure per method)
S44 = ('/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/'
       'p2_det2_alignment_mesh_drift_scan_long_run_430_11-24-26/44_deform_scan_regions/')
# reg24 regions of stage 44 grouped by their drift-time ratio (stage 44 summary): thin centre, normal, thick ridge
ZONES = [('thin centre', ['12', '13', '16'], TEAL), ('normal zone', ['11', '17', '20', '22', '23'], NAVY),
         ('thick ridge', ['2', '4'], RED)]


def mix(f):
    return tuple((1 - f) * np.array(matplotlib.colors.to_rgb(TEAL)) + f * np.array(matplotlib.colors.to_rgb(RED)))


def fig_gm_idea():
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    blank(ax)
    for x0, gap, Td, lab in [(0.0, 4.4, 118, 'normal gap\n4.4 mm'), (4.2, 7.0, 190, 'thick gap\n~7 mm')]:
        ax.add_patch(Rectangle((x0, gap), 2.6, 0.14, color=NAVY))
        ax.plot([x0, x0 + 2.6], [0, 0], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
        ax.add_patch(Rectangle((x0, -0.32), 2.6, 0.2, color='#C8A24A'))
        ax.plot(x0 + 1.0, gap - 0.25, 'o', ms=10, color=RED, zorder=3)
        arrow(ax, x0 + 1.0, gap - 0.5, x0 + 1.0, 0.1, c=RED, lw=2, ms=16)
        ax.text(x0 + 1.25, gap / 2, f'{Td} ns', fontsize=15, color=RED, fontweight='bold', va='center')
        ax.text(x0 + 1.3, -0.65, lab, ha='center', va='top', fontsize=13)
    ax.set_xlim(-0.2, 7.0)
    ax.set_ylim(-1.9, 7.4)
    save(fig, 'gm_idea.png')


def fig_gm_pulses():
    t = np.arange(0, 1000, 1.0)
    tau = 50.0
    h = (t / tau) ** 3 * np.exp(-t / tau)

    def pulse(T, shift=0.0):
        box = ((t >= shift) & (t < shift + T)).astype(float)
        p = np.convolve(box, h)[:len(t)]
        return p / p.max()
    p1, p2, p3 = pulse(125), pulse(189), pulse(125, 40)
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    ax.plot(t, p1, color=NAVY, lw=2.6, label='normal zone (drift 125 ns)')
    ax.plot(t, p2, color=RED, lw=2.6, label='thick ridge (drift 189 ns)')
    ax.plot(t, p3, color=GREY, lw=1.8, ls='--', label='if it were only a cable delay')
    ax.annotate('blue and red\nstart together', xy=(95, 0.1), xytext=(-40, 0.55), fontsize=12.5,
                arrowprops=dict(arrowstyle='-|>', color=DARK, lw=1.2))
    ax.annotate('red is\nstretched', xy=(330, 0.75), xytext=(420, 0.95), fontsize=12.5, color=RED,
                arrowprops=dict(arrowstyle='-|>', color=RED, lw=1.2))
    ax.set_xlim(-50, 650)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel('time [ns]')
    ax.set_ylabel('average pulse (peak = 1)')
    ax.set_yticks([0, 0.5, 1])
    ax.legend(frameon=False, loc='upper center', fontsize=12, bbox_to_anchor=(0.5, -0.18), ncol=1)
    save(fig, 'gm_pulses.png')


def pad_map(col, label, name, vmin, vmax):
    rows = list(csv.DictReader(open(R + '49_deform_decomposition/pads.csv')))
    x = np.array([float(r['pad_cx']) for r in rows])
    y = np.array([float(r['pad_cy']) for r in rows])
    v = np.array([float(r[col]) if r[col] not in ('', 'nan') else np.nan for r in rows])
    m = np.isfinite(v)
    fig, ax = plt.subplots(figsize=(6.0, 4.6))
    sc = ax.scatter(x[m], y[m], c=v[m], cmap='Blues', marker='s', s=34, vmin=vmin, vmax=vmax, edgecolors='none')
    cb = fig.colorbar(sc, ax=ax, shrink=0.85)
    cb.set_label(label)
    ax.set_aspect('equal')
    ax.set_xlim(60, 620)
    ax.set_ylim(0, 490)
    ax.set_xticks([100, 300, 500])
    ax.set_yticks([100, 300])
    ax.set_xlabel('x [mm]')
    ax.set_ylabel('y [mm]')
    ax.grid(False)
    save(fig, name)


def fig_gm_spread():
    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    blank(ax)
    rng = np.random.default_rng(7)
    for x0, gap, Td, lab in [(0.0, 4.0, 118, 'normal gap'), (4.6, 7.0, 200, 'thick gap')]:
        ax.add_patch(Rectangle((x0, gap), 2.6, 0.12, color=NAVY))
        ax.plot([x0, x0 + 2.6], [0, 0], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
        xt = x0 + 1.3
        ax.plot([xt, xt], [gap + 0.5, -0.3], color=DARK, lw=2.0)
        for y in np.sort(rng.uniform(0.25, gap - 0.2, int(3 * gap))):
            ax.plot(xt, y, 'o', ms=6.5, color=mix(min(y / 6.8, 1.0)), zorder=3)
        arrow(ax, xt + 0.45, gap - 0.3, xt + 0.45, 0.15, c=GREY, lw=1.2, ms=11)
        ax.text(xt + 0.6, gap / 2, 'drift', rotation=90, va='center', fontsize=11.5, color=GREY)
        ax.text(xt, gap + 0.65, lab, ha='center', fontsize=13, fontweight='bold')
        y0 = -1.3
        ax.plot([x0, x0 + 2.6], [y0, y0], color=GREY, lw=1)
        w = 2.6 * Td / 220
        ax.add_patch(Rectangle((x0, y0 + 0.05), w, 0.45, color=AMBER))
        ax.text(x0, y0 - 0.25, '0', ha='center', va='top', fontsize=11.5)
        ax.text(x0 + w, y0 - 0.25, f'{Td} ns', ha='center', va='top', fontsize=11.5)
        ax.text(x0 + 1.3, y0 - 0.95, 'arrival times', ha='center', va='top', fontsize=12, color=GREY)
    ax.set_xlim(-0.3, 7.6)
    ax.set_ylim(-2.6, 8.1)
    save(fig, 'gm_spread.png')


def fig_gm_twopads():
    fig, ax = plt.subplots(figsize=(6.0, 5.0))
    blank(ax)
    gap = 4.0
    ax.add_patch(Rectangle((-3.2, gap), 6.4, 0.12, color=NAVY))
    ax.plot([-3.2, 3.2], [0.35, 0.35], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
    ax.add_patch(Rectangle((-3.15, 0), 3.1, 0.2, color='#C8A24A'))
    ax.add_patch(Rectangle((0.05, 0), 3.1, 0.2, color='#C8A24A'))
    ax.text(-1.6, -0.35, 'pad A', ha='center', va='top', fontsize=13, fontweight='bold')
    ax.text(1.6, -0.35, 'pad B', ha='center', va='top', fontsize=13, fontweight='bold')
    xa, xb = -1.7, 1.7
    xt = lambda y: xa + (xb - xa) * (gap + 0.6 - y) / (gap + 0.6 + 0.4)
    ax.plot([xt(gap + 0.6), xt(-0.4)], [gap + 0.6, -0.4], color=DARK, lw=2.2)
    ax.text(xt(gap + 0.6) - 0.1, gap + 0.65, 'muon', ha='right', fontsize=12.5)
    for y in np.linspace(0.65, gap - 0.25, 9):
        x = xt(y)
        c = RED if x < 0 else TEAL
        ax.plot(x, y, 'o', ms=6.5, color=c, zorder=3)
        arrow(ax, x, y - 0.12, x, 0.42, c=c, lw=0.9, ms=8)
    ax.text(-3.35, 2.4, 'from the top\nof the gap:\nlong drift', fontsize=12, color=RED, va='center')
    ax.text(3.3, 3.1, 'from the bottom:\nshort drift', fontsize=12, color=TEAL, va='center', ha='right')
    ax.text(-1.6, -1.05, 'fires LATER', ha='center', va='top', fontsize=12.5, color=RED, fontweight='bold')
    ax.text(1.6, -1.05, 'fires FIRST', ha='center', va='top', fontsize=12.5, color=TEAL, fontweight='bold')
    ax.set_xlim(-3.4, 3.4)
    ax.set_ylim(-1.8, 5.3)
    save(fig, 'gm_twopads.png')


def zone_curves(ycol, xcol, sub_t0):
    rows = [r for r in csv.DictReader(open(S44 + 'region_stats.csv')) if r['kind'] == 'drift' and r['scheme'] == 'reg24']
    t0 = {r['region']: float(r['t0']) for r in csv.DictReader(open(S44 + 'zero_drift_t0.csv'))
          if r['scheme'] == 'reg24' and r['amin'] == '0'}
    out = {}
    for name, regs, c in ZONES:
        per = []
        for reg in regs:
            sel = sorted([r for r in rows if r['region'] == reg], key=lambda r: float(r[xcol]))
            xv = np.array([float(r[xcol]) for r in sel])
            yv = np.array([float(r[ycol]) for r in sel]) - (t0[reg] if sub_t0 else 0.0)
            per.append((xv, yv))
        out[name] = per
    return out


def fig_gm_peak():
    cur = zone_curves('tom_med_300', 'E', True)
    fig, ax = plt.subplots(figsize=(6.8, 4.7))
    ref = None
    res = {}
    for name, regs, c in ZONES:
        xv = cur[name][0][0]
        yv = np.mean([p[1] for p in cur[name]], axis=0)
        m = xv >= 240
        ax.plot(xv[m], yv[m], '-o', color=c, lw=2.2, ms=6, mec='white', mew=1.2)
        res[name] = (xv[m], yv[m])
    nx, ny = res['normal zone']
    for name, regs, c in ZONES:
        xv, yv = res[name]
        hi = xv >= 600
        ratio = np.mean(yv[hi] / ny[hi])
        dy = {'thick ridge': 0, 'normal zone': 12, 'thin centre': -12}[name]
        ax.text(1340, yv[-1] + dy, f'{name}  × {ratio:.2f}', color=c, fontsize=12.5, va='center')
    ax.set_xlim(220, 1800)
    ax.set_xticks([400, 600, 800, 1000, 1200])
    ax.set_ylim(0, 180)
    ax.set_xlabel('drift field [V/cm]   (drift-voltage scan, 24 Nov)')
    ax.set_ylabel('extra delay of the signal peak [ns]')
    save(fig, 'gm_peak.png')
    return {k: float(np.mean(res[k][1][res[k][0] >= 600] / ny[nx >= 600])) for k in res}


def fig_gm_amp():
    cur = zone_curves('amp_med', 'dV', False)
    stretch = {'thin centre': 0.85, 'normal zone': 1.0, 'thick ridge': 1.45}     # stage 44 fit (audit section 3)
    fig, axs = plt.subplots(1, 2, figsize=(10.0, 4.3), sharey=True)
    for name, regs, c in ZONES:
        curves = []
        for xv, yv in cur[name]:
            sm = np.convolve(yv, np.ones(3) / 3, mode='same')
            curves.append(yv / sm[1:-1].max())
        xv = cur[name][0][0]
        yv = np.mean(curves, axis=0)
        m = xv <= 300
        axs[0].plot(xv[m], yv[m], '-o', color=c, lw=2.2, ms=6, mec='white', mew=1.2, label=name)
        axs[1].plot(xv[m] / stretch[name], yv[m], '-o', color=c, lw=2.2, ms=6, mec='white', mew=1.2,
                    label=f'{name}: voltage ÷ {stretch[name]:.2f}')
    axs[0].set_xlabel('drift voltage above the mesh [V]')
    axs[0].set_ylabel('signal size\n(1 = its maximum)')
    axs[0].set_title('measured', fontsize=14)
    axs[1].set_xlabel('drift voltage ÷ stretch factor [V]')
    axs[1].set_title('after stretching the voltage axis', fontsize=14)
    axs[0].legend(frameon=False, loc='lower right')
    axs[1].legend(frameon=False, loc='lower right', fontsize=11)
    for ax in axs:
        ax.set_xlim(0, 260)
        ax.set_ylim(0, 1.25)
    fig.tight_layout(w_pad=2)
    save(fig, 'gm_amp.png')


fig_gm_idea()
fig_gm_pulses()
pad_map('sl_T_fit', 'drift time from the pulse shape [ns]', 'gm_map_T.png', 100, 200)
pad_map('sl_s_l20', 'spread of arrival times [ns]', 'gm_map_s.png', 17, 33)
fig_gm_spread()
fig_gm_twopads()
print('peak-delay ratios', fig_gm_peak())
fig_gm_amp()


def fig_gm_sum():
    """Method 1 mechanism: the muon pulse = sum of identical one-electron pulses arriving during the drift time."""
    t = np.arange(-50, 800, 1.0)
    tau = 45.0

    def ser(t0):
        x = np.clip(t - t0, 0, None)
        return (x / tau) ** 3 * np.exp(-x / tau) / 1.344        # peak 1 (3^3 e^-3)
    fig, axs = plt.subplots(2, 1, figsize=(6.8, 4.9), sharex=True)
    for ax, (T, n, c, lab) in zip(axs, [(125, 7, NAVY, 'normal gap: electrons keep arriving for 125 ns'),
                                         (189, 11, RED, 'thick gap: electrons keep arriving for 189 ns')]):
        arr = np.linspace(0, T, n)
        tot = np.zeros_like(t)
        for a in arr:
            s = ser(a)
            tot += s
            ax.plot(t, s, color=GREY, lw=0.9, alpha=0.8)
        ax.plot(t, tot, color=c, lw=2.6)
        ax.axvspan(0, T, color=c, alpha=0.08, lw=0)
        ax.axvline(0, color=DARK, lw=1, ls=':')
        ax.text(5, 9.6, lab, fontsize=12.5, color=c, va='top')
        ax.set_ylim(0, 10)
        ax.set_yticks([])
        ax.grid(False)
        ax.spines['left'].set_visible(False)
    axs[0].annotate('one electron =\none small pulse', xy=(260, 0.75), xytext=(430, 4.2), fontsize=12, color=GREY,
                    arrowprops=dict(arrowstyle='-|>', color=GREY, lw=1.1))
    axs[0].text(330, 6.8, 'their sum = the muon pulse', fontsize=12, color=NAVY)
    axs[1].set_xlabel('time [ns]  (0 = first electron arrives)')
    axs[1].set_xlim(-50, 750)
    fig.tight_layout(h_pad=0.6)
    save(fig, 'gm_sum.png')


fig_gm_sum()


# ================================================================ 16. additions of 1 Dec 2026
# efficiency vs local drift gap and the 4 mm floor (stage 61), how the new-board number is made (stage 60),
# method 3 (micro-TPC) in numbers (stage 48 with wet-gas diffusion)
import json  # noqa: E402

D61 = '/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/gap_floor_20261201/'
D60 = '/local/home/ak271430/Documents/PostDocSaclay/data/Cosmic_Bench/Analysis/det2/vmm_design_20261129/'
M48 = R + '48_deform_microtpc_dt0.85/'
VMM_FIXED = 0.2 + 0.12 + 0.11 + 0.2 + 1.6      # stand-side points after the read-out fixes (stage 60 stand_total)


def fig_eff_vs_gap():
    A = list(csv.DictReader(open(D61 + 'eff_vs_gap.csv')))
    f = lambda k: np.array([float(r[k]) for r in A])
    J = json.load(open(D61 + 'results.json'))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13.4, 4.9), gridspec_kw=dict(width_ratios=[1.65, 1]))
    ax.axvspan(3.2, 4.0, color=TEAL, alpha=0.09, lw=0)
    ax.axvline(4.0, color=GREY, ls='--', lw=1.2)
    for key, c, lab in [('dream', NAVY, 'DREAM threshold (2.5 % of a typical signal)'),
                        ('vmm', RED, 'VMM threshold (14 % of a typical signal)')]:
        cur = J['fit'][key]['curve']
        x = np.array([q['gap'] for q in cur])
        ax.fill_between(x, 100 - np.array([q['hi'] for q in cur]), 100 - np.array([q['lo'] for q in cur]), color=c,
                        alpha=0.18, lw=0)
        ax.plot(x, 100 - np.array([q['p'] for q in cur]), color=c, lw=2.2)
        ax.errorbar(f('gap'), 100 - f(key), yerr=f('e_' + key), fmt='o', color=c, ms=6.5, elinewidth=1.3, label=lab)
    ax.text(3.27, 99.3, 'thinner\nthan 4 mm', color=TEAL, fontsize=12.5, va='top')
    ax.set_xlim(3.2, 7.7)
    ax.set_ylim(84, 100)
    ax.set_xlabel('local drift gap [mm]')
    ax.set_ylabel('efficiency [%]')
    ax.legend(frameon=False, loc='lower right', fontsize=12)
    ax.text(7.65, 84.4 + 3.6, 'dots: measured\nline: same gain everywhere', ha='right', fontsize=11.5, color=GREY)
    # right: how much of the chamber sits at each gap (stage-49 pads)
    x, y, gap, lnG = read_pads()
    gt = gap[np.isfinite(gap)] * 1.11
    bins = np.arange(3.2, 8.01, 0.2)
    h, e = np.histogram(gt, bins)
    h = 100 * h / len(gt)
    ax2.bar(e[:-1], h, width=0.19, align='edge', color=[TEAL if b < 4.0 - 1e-6 else PALE for b in e[:-1]])
    ax2.axvline(4.0, color=GREY, ls='--', lw=1.2)
    thin = 100 * np.mean(gt < 4.0)
    ax2.text(3.25, h.max() * 0.98, f'{thin:.0f} % of the pads\nbelow 4 mm', color=TEAL, fontsize=12.5, va='top')
    ax2.text(6.0, h.max() * 0.35, 'ridge', color=GREY, fontsize=12.5)
    ax2.set_xlabel('local drift gap [mm]')
    ax2.set_ylabel('share of the pads [%]')
    ax2.set_title('How much of det2 has each gap', fontsize=13.5)
    ax2.set_xlim(3.2, 8.0)
    ax2.grid(axis='x', visible=False)
    fig.tight_layout(w_pad=3)
    save(fig, 'eff_vs_gap.png')
    return J


def fig_gap_floor(J):
    t = J['pads']['thin']
    F = J['fit']
    panels = [('signal size\n[× chamber median]', t['signal'], '{:.2f}', TEAL),
              ('time resolution\n[ns]', t['sigma_t'], '{:.1f}', AMBER),
              ('muons lost, DREAM\n[%]', [F['dream']['model_thin'], F['dream']['floor_thin']], '{:.1f}', NAVY),
              ('muons lost, VMM\nthreshold [%]', [F['vmm']['model_thin'], F['vmm']['floor_thin']], '{:.1f}', RED)]
    fig, axs = plt.subplots(1, 4, figsize=(13.4, 4.0))
    for ax, (ttl, v, fmt, c) in zip(axs, panels):
        ax.bar([0, 1], v, color=[PALE, c], width=0.62)
        for i, vv in enumerate(v):
            ax.text(i, vv * 1.02, fmt.format(vv), ha='center', va='bottom', fontsize=13.5, fontweight='bold' if i else 'normal')
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f'today\n{t["gap"][0]:.1f} mm', f'if ≥ 4 mm\n{t["gap"][1]:.1f} mm'], fontsize=12.5)
        ax.set_title(ttl, fontsize=13.5)
        ax.set_ylim(0, max(v) * 1.22)
        ax.grid(axis='x', visible=False)
    fig.tight_layout(w_pad=2.2)
    save(fig, 'gap_floor.png')


def fig_newboard_steps():
    J = json.load(open(D60 + 'results.json'))
    rng = lambda vals: (min(vals), max(vals))
    out = {}
    for d, p in [(0.5, 3.0), (0.8, 4.11), (0.5, 4.11)]:
        v = [r['chamber'] for var in ('part', 'tail') for r in J['design_' + var]['pillar_grid']
             if r['gap'] == 4.4 and r['diam'] == d and r['pitch'] == p]
        out[(d, p)] = rng([100 - 100 * c - VMM_FIXED for c in v])
    none = rng([100 - 100 * r['chamber'] - VMM_FIXED for var in ('part', 'tail') for r in J['design_' + var]['gap_scan']
                if r['pillars'] == 'none' and r['gap'] == 4.4])
    today = 100 - 100 * J['design_part']['today']['chamber'] - VMM_FIXED
    new = rng([100 - 100 * r['total'] for var in ('part', 'tail') for r in J['design_' + var]['roadmap']
               if r['step'].startswith('new board')])
    bars = [('det2 today\n0.8 mm,\n3 mm apart', (today, today), NAVY),
            ('only smaller\n0.5 mm,\n3 mm apart', out[(0.5, 3.0)], PALE),
            ('only further\napart: 0.8 mm,\n4.11 mm apart', out[(0.8, 4.11)], PALE),
            ('new board\n0.5 mm,\n4.11 mm apart', new, GREEN),
            ('no small\npillars at all\n(limit)', none, LIGHT)]
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    for i, (lab, (lo, hi), c) in enumerate(bars):
        ax.bar(i, (lo + hi) / 2 - 84, bottom=84, color=c, width=0.62, ec=GREY if c == LIGHT else c,
               ls='--' if c == LIGHT else '-')
        if hi - lo > 0.05:
            ax.plot([i, i], [lo, hi], color=DARK, lw=2)
            for yy in (lo, hi):
                ax.plot([i - 0.08, i + 0.08], [yy, yy], color=DARK, lw=2)
            ax.text(i, hi + 0.3, f'{lo:.1f}–{hi:.1f}', ha='center', fontsize=12.5, fontweight='bold')
        else:
            ax.text(i, hi + 0.3, f'{hi:.1f}', ha='center', fontsize=12.5, fontweight='bold')
    ax.set_xticks(range(len(bars)))
    ax.set_xticklabels([b[0] for b in bars], fontsize=11.5)
    ax.set_ylim(84, 97)
    ax.set_ylabel('VMM stand efficiency [%]\n(after the read-out fixes)')
    ax.grid(axis='x', visible=False)
    save(fig, 'newboard_steps.png')
    return today, out, new, none


def fig_newboard_lattice():
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.6))
    S = 12.0
    for ax, (ttl, p, dpil, col, n_cm2, cov) in zip(axs, [('det2 today: 0.8 mm every 3 mm', 3.0, 0.8, RED, 12.8, 6.5),
                                                         ('new board: 0.5 mm every 4.11 mm', 4.11, 0.5, GREEN, 6.8, 1.3)]):
        blank(ax)
        ax.add_patch(Rectangle((0, 0), S, S, fill=False, ec='#C8A24A', lw=3))
        for x, y in hexlat(p, 0.7, 0.9, S):
            if 0.3 < x < S - 0.3 and 0.3 < y < S - 0.3:
                ax.add_patch(Circle((x, y), dpil / 2, color=col))
        ax.set_title(ttl, fontsize=13.5)
        ax.text(S / 2, -1.1, f'{n_cm2:.1f} pillars per cm², {cov} % of the area', ha='center', fontsize=12.5, color=DARK)
        ax.set_xlim(-0.5, S + 0.5)
        ax.set_ylim(-2.0, S + 0.3)
    fig.text(0.5, 0.12, 'one 12 x 12 mm pad, drawn to scale', ha='center', fontsize=11.5, color=GREY)
    save(fig, 'newboard_lattice.png')


def fig_model_checks():
    J = json.load(open(D60 + 'results.json'))
    Vp, Vt = J['model_part']['validation'], J['model_tail']['validation']
    fig, axs = plt.subplots(1, 3, figsize=(13.4, 4.3))
    ax = axs[0]
    xs = [r['x'] for r in Vp['loss_vs_x']]
    ax.plot(np.array(xs) * 100, [r['data'] for r in Vp['loss_vs_x']], 'o', color=DARK, ms=7, label='det2 data', zorder=3)
    for V, c, lab in [(Vp, TEAL, 'simulation (A)'), (Vt, AMBER, 'simulation (B)')]:
        ax.plot(np.array(xs) * 100, [r['mc'] for r in V['loss_vs_x']], '-', color=c, lw=2, label=lab)
    ax.axvline(14, color=RED, ls=':', lw=1.3)
    ax.text(14.5, 2.0, 'VMM', color=RED, fontsize=12)
    ax.set_xlabel('threshold [% of a typical signal]')
    ax.set_ylabel('muons lost [%]')
    ax.set_title('all muons, any threshold', fontsize=13.5)
    ax.legend(frameon=False, fontsize=11.5, loc='upper left')
    ax.set_ylim(0, 21)
    # gap zones and gain thirds at the VMM threshold
    for ax, key, labs, ttl in [(axs[1], 'gap_classes', ['3.7', '4.4', '5.3', '7.1'], 'drift-gap zones [mm]'),
                               (axs[2], 'gain_classes', ['low', 'middle', 'high'], 'gain thirds')]:
        d = [r['d0.14'] for r in Vp[key]]
        mp = [r['m0.14'] for r in Vp[key]]
        mt = [r['m0.14'] for r in Vt[key]]
        xx = np.arange(len(d))
        w = 0.26
        ax.bar(xx - w, d, w, color=DARK, label='det2 data')
        ax.bar(xx, mp, w, color=TEAL, label='simulation (A)')
        ax.bar(xx + w, mt, w, color=AMBER, label='simulation (B)')
        ax.set_xticks(xx)
        ax.set_xticklabels(labs)
        ax.set_title(f'at the VMM threshold: {ttl}', fontsize=13.5)
        ax.set_ylabel('muons lost [%]')
        ax.grid(axis='x', visible=False)
        ax.set_ylim(0, 13.5)
    axs[1].legend(frameon=False, fontsize=11.5, loc='upper right')
    fig.tight_layout(w_pad=2.0)
    save(fig, 'model_checks.png')
    d5 = J['model_part']['det5']
    return d5


def fig_mtpc_geom():
    fig, ax = plt.subplots(figsize=(6.6, 4.9))
    blank(ax)
    g = 4.0
    ax.add_patch(Rectangle((-3.4, g), 6.8, 0.12, color=NAVY))
    ax.text(3.45, g + 0.06, 'drift electrode', fontsize=11.5, va='center', color=NAVY)
    ax.plot([-3.4, 3.4], [0.3, 0.3], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
    ax.text(3.45, 0.3, 'mesh', fontsize=11.5, va='center')
    ax.add_patch(Rectangle((-3.35, 0), 3.3, 0.18, color='#C8A24A'))
    ax.add_patch(Rectangle((0.05, 0), 3.3, 0.18, color='#C8A24A'))
    ax.text(-1.7, -0.3, 'pad A', ha='center', va='top', fontsize=13, fontweight='bold')
    ax.text(1.7, -0.3, 'pad B', ha='center', va='top', fontsize=13, fontweight='bold')
    # track crossing the pad border at mid gap, slope s = dx/dz
    s = 0.45
    xt = lambda z: (z - (g + 0.3) / 2) * s
    ax.plot([xt(g + 0.7), xt(-0.3)], [g + 0.7, -0.3], color=DARK, lw=2.2)
    ax.text(xt(g + 0.7) + 0.12, g + 0.62, 'muon, slope s', fontsize=12)
    ax.axvline(0, ymin=0.08, ymax=0.88, color=GREY, lw=0.8, ls=':')
    for z in np.linspace(0.55, g - 0.2, 10):
        c = TEAL if xt(z) < 0 else RED
        ax.plot(xt(z), z, 'o', ms=5.5, color=c, zorder=3)
    # mean heights
    zb, za = 0.3 + 3 * (g - 0.3) / 4, 0.3 + (g - 0.3) / 4
    for z, c, lab in [(zb, RED, 'charge over B:\nmean height ¾ g'), (za, TEAL, 'charge over A:\nmean height ¼ g')]:
        ax.plot([-3.4, 3.4], [z, z], color=c, lw=1, ls='--', alpha=0.7)
        ax.text(-3.35, z + 0.08, lab, fontsize=11.5, color=c, va='bottom')
    ax.annotate('', xy=(2.9, 0.3), xytext=(2.9, g), arrowprops=dict(arrowstyle='<->', color=GREY, lw=1.2))
    ax.text(3.0, 2.0, 'gap g', fontsize=13, color=GREY, style='italic')
    ax.set_xlim(-3.6, 4.9)
    ax.set_ylim(-0.9, g + 1.0)
    save(fig, 'mtpc_geom.png')


def fig_mtpc_fit():
    cz = [r for r in csv.DictReader(open(M48 + 'curve_by_zone.csv')) if r['est'] == 't_pk']
    toy = list(csv.DictReader(open(M48 + 'toy_curves.csv')))
    dt = {r['zone']: float(r['T_d']) for r in csv.DictReader(open(M48 + 'drift_time_by_zone.csv')) if r['est'] == 't_pk'}
    zones = [('gap < 3.6 mm', 'gap 3.3 mm', TEAL, 'thin centre'), ('gap 3.6-4.4 mm', 'gap 4.0 mm (nominal)', NAVY, 'normal zone'),
             ('gap > 5.5 mm', 'gap 7.0 mm', RED, 'thick ridge')]
    fig, ax = plt.subplots(figsize=(7.2, 4.9))
    for zone, model, c, lab in zones:
        d = [r for r in cz if r['zone'] == zone and r['D'] not in ('', 'nan')]
        s = np.array([float(r['s']) for r in d])
        D = np.array([float(r['D']) for r in d])
        e = np.array([float(r['e']) for r in d])
        ax.errorbar(s, D, yerr=e, fmt='o', color=c, ms=6.5, elinewidth=1.2, label=f'{lab}: {dt[zone]:.0f} ns')
        m = [r for r in toy if r['model'] == model]
        sm = np.array([float(r['s']) for r in m])
        Dm = np.array([float(r['D_t_pk']) for r in m]) * dt[zone] / float(m[0]['T_d'])
        ax.plot(sm, Dm, '-', color=c, lw=1.8, alpha=0.8)
        ax.axhline(dt[zone] / 2, color=c, lw=1, ls=':', alpha=0.7)
    ax.text(0.005, 118 / 2 + 1.5, '½ T_d (no blur)', fontsize=11, color=NAVY)
    ax.set_xlabel('|track slope| along the pad pair (tracker)')
    ax.set_ylabel('D = half the late-minus-early\ntime difference [ns]')
    ax.set_xlim(0, 0.45)
    ax.set_ylim(0, 95)
    ax.legend(frameon=False, loc='lower right', fontsize=12, title='fitted drift time T_d', title_fontsize=12)
    save(fig, 'mtpc_fit.png')
    return dt


J61 = fig_eff_vs_gap()
fig_gap_floor(J61)
nb = fig_newboard_steps()
print('new board steps (stand eff after read-out fixes): today %.1f, smaller only %.1f-%.1f, further apart %.1f-%.1f, '
      'new %.1f-%.1f, no pillars %.1f-%.1f' % (nb[0], *nb[1][(0.5, 3.0)], *nb[1][(0.8, 4.11)], *nb[2], *nb[3]))
fig_newboard_lattice()
print('det5 check', {k: v for k, v in fig_model_checks().items() if k in ('data', 'const_6.4', 'prop_6.4')})
fig_mtpc_geom()
print('micro-TPC drift times', fig_mtpc_fit())


# ================================================================ 17. the two simulations explained (1 Dec, second round)
def fig_sim_chain():
    """Drawing of the charge simulation of stage 60 (p2_charge_mc): one muon, step by step."""
    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    blank(ax)
    g = 4.0
    ax.add_patch(Rectangle((-4.2, g), 8.4, 0.12, color=NAVY))
    ax.text(4.3, g + 0.06, 'drift electrode', fontsize=11, va='center', color=NAVY)
    ax.plot([-4.2, 4.2], [0.45, 0.45], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
    ax.text(4.3, 0.45, 'mesh', fontsize=11, va='center')
    for xp in (-1.5, 1.5):                       # pillars 3 mm apart, with their dead zone
        ax.add_patch(Rectangle((xp - 0.42, 0.18), 0.84, 0.27, color=GREY))
        ax.add_patch(Rectangle((xp - 0.67, 0.45), 1.34, 0.32, color=RED, alpha=0.18, lw=0))
    ax.add_patch(Rectangle((-4.15, -0.05), 4.1, 0.2, color='#C8A24A'))
    ax.add_patch(Rectangle((0.05, -0.05), 4.1, 0.2, color='#C8A24A'))
    ax.text(-2.1, -0.25, 'pad', ha='center', va='top', fontsize=11.5)
    ax.text(2.1, -0.25, 'pad', ha='center', va='top', fontsize=11.5)
    s = 0.45
    xt = lambda z: 0.55 + (z - 2.2) * s
    ax.plot([xt(g + 0.7), xt(0.45)], [g + 0.7, 0.45], color=DARK, lw=2.2)
    rng = np.random.default_rng(3)
    zc = np.sort(rng.uniform(0.7, g - 0.15, 9))
    for z in zc:
        x0 = xt(z)
        ax.plot(x0, z, 'o', ms=7, color=AMBER, zorder=4)
        for k in range(3):
            xe = x0 + rng.normal() * 0.13 * np.sqrt(z)
            dead = abs(xe - 1.5) < 0.67 or abs(xe + 1.5) < 0.67
            ax.plot([x0, xe], [z, 0.5], color=RED if dead else TEAL, lw=0.8, alpha=0.75)
            ax.plot(xe, 0.5, 'x' if dead else 'v', ms=5, color=RED if dead else TEAL)

    def num(x, y, n, txt, c=DARK):
        ax.add_patch(Circle((x, y), 0.2, color=NAVY))
        ax.text(x, y, str(n), ha='center', va='center', color='white', fontsize=11, fontweight='bold')
        ax.text(x + 0.3, y, txt, va='center', fontsize=11.5, color=c)
    num(-4.0, 4.75, 1, 'muon: a few clusters of electrons')
    num(-4.0, 3.0, 2, 'electrons drift down\nand spread sideways')
    num(2.5, 2.3, 3, 'near a pillar:\nelectron lost', c=RED)
    num(-4.0, 1.35, 4, 'at the mesh: avalanche\nof random size')
    num(-4.0, -0.95, 5, 'pad signal = sum of all electrons,\nshaped like the electronics pulse')
    ax.set_xlim(-4.4, 5.6)
    ax.set_ylim(-1.5, 5.1)
    save(fig, 'sim_chain.png')


def fig_kappa():
    """kappa = D / (T_d / 2) of the pad-pair simulation (stage 48), wet and dry diffusion, nominal 4 mm gap."""
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for d, c, lab in [(R + '48_deform_microtpc_dt0.85/', NAVY, 'less sideways spread (wet gas, used)'),
                      (R + '48_deform_microtpc/', GREY, '18 % more sideways spread (dry gas)')]:
        m = [r for r in csv.DictReader(open(d + 'toy_curves.csv')) if r['model'] == 'gap 4.0 mm (nominal)']
        sv = np.array([float(r['s']) for r in m])
        k = np.array([float(r['D_t_pk']) for r in m]) / (float(m[0]['T_d']) / 2)
        ax.plot(sv, k, 'o-', color=c, lw=2, ms=6, label=lab)
    ax.axhline(1.0, color=GREY, ls='--', lw=1.2)
    ax.text(0.01, 1.02, 'no blur: D = ½ T_d', fontsize=11.5, color=GREY)
    ax.axvspan(0.28, 0.45, color=NAVY, alpha=0.07, lw=0)
    ax.text(0.29, 0.42, 'plateau used:\nκ ≈ 0.82–0.91', fontsize=12, color=NAVY)
    ax.set_xlim(0, 0.45)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel('|track slope| along the pad pair')
    ax.set_ylabel('κ = D / (½ T_d), simulated')
    ax.legend(frameon=False, loc='lower right', fontsize=11.5)
    save(fig, 'kappa.png')


fig_sim_chain()
fig_kappa()


# ================================================================ 18. click-by-click cartoons of the two simulations (1 Dec, third round)
# Every frame has the same canvas (no tight bbox) so the frames can be stacked on a slide and revealed one per click.
# The step list on the left shows all steps in every frame: done steps dark, the current one red, later ones pale.
PALEGREY = '#C9C9C9'


def _frame_save(fig, name):
    fig.savefig(OUT + name, dpi=200, facecolor='white')
    plt.close(fig)
    print('wrote', name)


def _steps(ax, steps, k, title):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.03, 0.96, title, fontsize=14, fontweight='bold', color=NAVY, va='top')
    y = 0.85
    for i, st in enumerate(steps, start=1):
        c = RED if i == k else (DARK if i < k else PALEGREY)
        ax.add_patch(Circle((0.07, y - 0.022), 0.03, color=c if i <= k else PALEGREY, transform=ax.transAxes))
        ax.text(0.07, y - 0.022, str(i), ha='center', va='center', color='white', fontsize=11, fontweight='bold')
        ax.text(0.14, y, st, fontsize=12, color=c, va='top', fontweight='bold' if i == k else 'normal', linespacing=1.1)
        y -= 0.046 * (st.count('\n') + 1) + 0.045


def _ser(t, tau=55.0):
    t = np.clip(t, 0, None)
    return (t / tau) ** 3 * np.exp(-t / tau) / (27 * np.exp(-3))


def fig_cartoon_charge():
    """p2_charge_mc, one muon, 6 steps -> cartoon_charge_1..6.png"""
    steps = ['A muon crosses the drift gap',
             'It leaves a few clusters of electrons\n(how many, and how big: random)',
             'Electrons drift down to the mesh\nand spread a little sideways',
             'Electrons that arrive close to a\npillar are lost (no avalanche)',
             'At the mesh each electron makes an\navalanche of random size',
             'Each pad adds up its small pulses:\nabove the threshold = muon seen']
    g, mesh = 4.0, 0.45
    pil = (-1.5, 1.5)
    rd = 0.67
    xt = lambda z: 0.55 + (z - 2.2) * 0.45
    rng = np.random.default_rng(3)
    zc = np.sort(rng.uniform(0.75, g - 0.15, 9))
    sizes = [1, 2, 1, 1, 3, 1, 2, 1, 1]
    el = []
    for z, n in zip(zc, sizes):
        for _ in range(n):
            xe = xt(z) + rng.normal() * 0.13 * np.sqrt(z)
            el.append((xt(z), z, xe, min(abs(xe - p) for p in pil) < rd, rng.gamma(1.7, 1 / 1.7)))
    for k in range(1, 7):
        fig = plt.figure(figsize=(12, 4.4))
        _steps(fig.add_axes([0.0, 0.0, 0.33, 1.0]), steps, k, 'Charge simulation: one muon')
        ax = fig.add_axes([0.34, 0.02, 0.42, 0.96])
        ax.set_axis_off()
        ax.add_patch(Rectangle((-4.2, g), 8.4, 0.12, color=NAVY))
        ax.text(-4.2, g + 0.3, 'drift electrode', fontsize=11, color=NAVY)
        ax.plot([-4.2, 4.2], [mesh, mesh], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
        ax.text(4.25, mesh, 'mesh', fontsize=11, va='center')
        for xp in pil:
            ax.add_patch(Rectangle((xp - 0.42, 0.18), 0.84, mesh - 0.18, color=GREY))
            ax.add_patch(Rectangle((xp - rd, mesh), 2 * rd, 0.3, color=RED, alpha=0.16, lw=0))
        ax.text(-1.5, -0.05, 'pillar', ha='center', va='top', fontsize=10.5, color=GREY)
        ax.add_patch(Rectangle((-4.15, -0.55), 4.1, 0.2, color='#C8A24A'))
        ax.add_patch(Rectangle((0.05, -0.55), 4.1, 0.2, color='#C8A24A'))
        ax.text(-2.1, -0.7, 'pad A', ha='center', va='top', fontsize=11.5, fontweight='bold')
        ax.text(2.1, -0.7, 'pad B', ha='center', va='top', fontsize=11.5, fontweight='bold')
        ax.plot([xt(g + 0.7), xt(mesh)], [g + 0.7, mesh], color=DARK, lw=2.4)
        if k == 1:
            ax.text(xt(g + 0.7) + 0.15, g + 0.6, 'muon', fontsize=12)
        if k >= 2:
            for z in zc:
                ax.plot(xt(z), z, 'o', ms=8, color=AMBER, zorder=4)
        if k >= 3:
            for x0, z, xe, dead, gn in el:
                c = RED if (dead and k >= 4) else TEAL
                ax.plot([x0, xe], [z, mesh + 0.05], color=c, lw=1.0, alpha=0.8)
                ax.plot(xe, mesh + 0.05, 'x' if (dead and k >= 4) else 'v', ms=6, color=c, mew=2)
        if k >= 4:
            ax.text(1.5, 1.25, 'lost', ha='center', fontsize=12, color=RED, fontweight='bold')
        if k >= 5:
            for x0, z, xe, dead, gn in el:
                if not dead:
                    w = 0.06 + 0.11 * gn
                    ax.add_patch(Polygon([(xe, mesh), (xe - w, 0.05), (xe + w, 0.05)], color=AMBER, alpha=0.9))
        ax.set_xlim(-4.4, 4.9)
        ax.set_ylim(-1.1, 5.0)
        if k >= 6:
            pa = fig.add_axes([0.80, 0.22, 0.18, 0.56])
            t = np.linspace(0, 700, 400)
            v = 4.0 / 118
            for side, c, lab in [(-1, TEAL, 'pad A'), (1, NAVY, 'pad B')]:
                y = sum(gn * _ser(t - (z - mesh) / v) for x0, z, xe, dead, gn in el if not dead and np.sign(xe) == side)
                pa.plot(t, y, color=c, lw=2.2, label=lab)
            pa.axhline(2.0, color=RED, ls='--', lw=1.4)
            pa.text(690, 2.15, 'threshold', color=RED, fontsize=10.5, ha='right')
            pa.set_xlabel('time [ns]', fontsize=11)
            pa.set_yticks([])
            pa.tick_params(labelsize=10)
            pa.set_title('pad signals', fontsize=12)
            pa.legend(frameon=False, fontsize=10.5, loc='upper right')
            pa.grid(False)
        _frame_save(fig, f'cartoon_charge_{k}.png')


def fig_cartoon_pair():
    """p2_deform_model.simulate_pair, one tilted muon across a pad border, 5 steps -> cartoon_pair_1..5.png"""
    steps = ['A tilted muon crosses the border\nbetween two pads',
             'Clusters of electrons along the track\n(numbers from Garfield for our gas)',
             'Electrons drift straight down, with a\nsmall sideways spread: right of the\nborder → pad B, left → pad A',
             'Each electron adds the same small\npulse (det2\'s average pulse); read\nevery 60 ns like DREAM',
             'Peak time of each pad → delay Δt.\nThe simulation knows the true drift\ntime, so it gives κ = D / (½ T_d)']
    g, mesh = 4.0, 0.45
    xt = lambda z: (z - (g + mesh) / 2) * 0.45
    rng = np.random.default_rng(7)
    zc = np.sort(rng.uniform(0.6, g - 0.1, 12))
    el = []
    for z in zc:
        for _ in range(int(rng.integers(1, 3))):
            el.append((xt(z), z, xt(z) + rng.normal() * 0.13 * np.sqrt(z)))
    v = 4.0 / 118
    t = np.linspace(0, 600, 500)
    ts = np.arange(0, 600, 60) + 17
    puls = {}
    for side in (-1, 1):
        f = lambda tt: sum(_ser(tt - 40 - (z - mesh) / v) for x0, z, xe in el if np.sign(xe) == side)
        puls[side] = (f(t), f(ts))
    for k in range(1, 6):
        fig = plt.figure(figsize=(12, 4.4))
        _steps(fig.add_axes([0.0, 0.0, 0.33, 1.0]), steps, k, 'Pad-pair simulation: one tilted muon')
        ax = fig.add_axes([0.34, 0.02, 0.40, 0.96])
        ax.set_axis_off()
        ax.add_patch(Rectangle((-3.2, g), 6.4, 0.12, color=NAVY))
        ax.text(-3.2, g + 0.3, 'drift electrode', fontsize=11, color=NAVY)
        ax.plot([-3.2, 3.2], [mesh, mesh], color=DARK, lw=1.2, ls=(0, (1.5, 1.2)))
        ax.text(3.25, mesh, 'mesh', fontsize=11, va='center')
        ax.add_patch(Rectangle((-3.15, 0.05), 3.1, 0.2, color='#C8A24A'))
        ax.add_patch(Rectangle((0.05, 0.05), 3.1, 0.2, color='#C8A24A'))
        ax.text(-1.6, -0.1, 'pad A', ha='center', va='top', fontsize=12, fontweight='bold', color=TEAL)
        ax.text(1.6, -0.1, 'pad B', ha='center', va='top', fontsize=12, fontweight='bold', color=RED)
        ax.plot([0, 0], [-0.1, g], color=GREY, lw=0.8, ls=':')
        ax.plot([xt(g + 0.6), xt(mesh - 0.1)], [g + 0.6, mesh - 0.1], color=DARK, lw=2.4)
        if k == 1:
            ax.text(xt(g + 0.6) + 0.15, g + 0.5, 'muon', fontsize=12)
        if k >= 2:
            for z in zc:
                ax.plot(xt(z), z, 'o', ms=7, color=AMBER, zorder=4)
        if k >= 3:
            for x0, z, xe in el:
                c = RED if xe > 0 else TEAL
                ax.plot([x0, xe], [z, mesh + 0.05], color=c, lw=1.0, alpha=0.85)
                ax.plot(xe, mesh + 0.05, 'v', ms=5.5, color=c)
            ax.text(-3.1, 2.9, 'from low in the gap:\nshort drift → early', fontsize=10.5, color=TEAL)
            ax.text(3.1, 3.4, 'from high in the gap:\nlong drift → late', fontsize=10.5, color=RED, ha='right')
        ax.set_xlim(-3.4, 3.9)
        ax.set_ylim(-0.8, 5.0)
        if k >= 4:
            pa = fig.add_axes([0.78, 0.22, 0.20, 0.56])
            for side, c, lab in [(-1, TEAL, 'pad A'), (1, RED, 'pad B')]:
                yc, ys = puls[side]
                pa.plot(t, yc, color=c, lw=1.6, alpha=0.6)
                pa.plot(ts, ys, 'o', color=c, ms=5, label=lab)
                if k >= 5:
                    tp = t[np.argmax(yc)]
                    pa.axvline(tp, color=c, ls='--', lw=1.2)
            if k >= 5:
                ta, tb = t[np.argmax(puls[-1][0])], t[np.argmax(puls[1][0])]
                ym = max(puls[1][0].max(), puls[-1][0].max())
                pa.annotate('', xy=(tb, ym * 1.08), xytext=(ta, ym * 1.08), arrowprops=dict(arrowstyle='<->', color=DARK))
                pa.text((ta + tb) / 2, ym * 1.13, 'Δt', ha='center', fontsize=12, fontweight='bold')
                pa.set_ylim(0, ym * 1.3)
            pa.set_xlabel('time [ns]', fontsize=11)
            pa.set_yticks([])
            pa.tick_params(labelsize=10)
            pa.set_title('pulses of the two pads', fontsize=12)
            pa.legend(frameon=False, fontsize=10.5, loc='upper right')
            pa.grid(False)
        _frame_save(fig, f'cartoon_pair_{k}.png')


fig_cartoon_charge()
fig_cartoon_pair()
