#!/usr/bin/env python3
"""How a DREAM muon pulse is built, and where the drift gap and the amplification gap enter (five-chamber deck).

Model = stage 54 (54_deform_ion_transit.py), parameters of its best shape fit on det2 at 430/730 V (shape_fits.csv:
semi-Gaussian 3-pole free, I = 150 ns, chi2 16 / 109): DREAM shaper peaking 167 ns (a 1.0, b 0.563, undershoot 3.6 %,
780 ns), jitter 14 ns.
  pulse(t) = N_prim(d) x G(g) x [ arrival(t; d) (x) SER(t; g) (x) shaper(t) ]
  arrival: electrons reach the mesh uniformly over T_d = d / v_d(dV / d), v_d of Ar/iC4H10 95/5 + 0.6 % water (Magboltz,
           gas_studies/water_scan), dV = 300 V. A track deposits N_prim ~ d (3 clusters per mm).
  SER:     one avalanche: prompt electron share 1 / ln G, ions crossing the amplification gap in I = 125 ns x (g / 150 um)^1.85
           (stage 54: transit ~ g^(1+p), p 0.85), current 1 - exp(-ln G (1 - t / I)).
  gain:    d ln G / d g = -0.035 per um (stage 57, Penning r ~ 0.4), ln G = 9 at 150 um, 430 V.
The model is tuned on det2's mean pulse (shaper, I); everything else is physics (Magboltz, gap scaling), not fitted to the
pulse changes it predicts. Predictions are compared with the measured changes of make_figs_pulses.py.
Out: pulse_model_steps.png, pulse_model_vs_data.png, pulse_model_numbers.txt
Usage: python make_figs_pulse_model.py FIGDIR
"""
import importlib.util
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'gas_studies', 'water_scan'))
spec = importlib.util.spec_from_file_location('s54', os.path.join(HERE, '..', '54_deform_ion_transit.py'))
s54 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s54)
import analyze_water as aw  # noqa: E402

OUT = sys.argv[1].rstrip('/') if len(sys.argv) > 1 else '.'
plt.rcParams.update({'font.size': 14, 'font.family': 'DejaVu Sans', 'axes.spines.top': False,
                     'axes.spines.right': False})
GRID = '#e6e6e6'
TF = s54.TF
H = s54.shaper(167.47, 'sk3', 1.0, 0.5634, 0.0357, 780.3)
SIG, T0 = 14.2, 150.0
DV, LNG0, G0, I0, P, DLNG = 300.0, 9.0, 150.0, 125.0, 0.85, -0.035
gas = aw.load_gases()
tabs = sorted([(f, gas[k]) for k, f in aw.FAMILIES['h2o'] if k in gas], key=lambda t: t[0])
GM = aw.GasModel.mix(tabs, 0.6)


def Td(d_mm):
    return (d_mm / 10) / GM.v(DV / (d_mm / 10))


def parts(d_mm=4.0, g_um=150.0):
    lnG = LNG0 + DLNG * (g_um - G0)
    I = I0 * (g_um / G0) ** (1 + P)
    T = Td(d_mm)
    arr = np.zeros(len(TF)); n = int(round(T)); arr[:n] = 1.0 / n
    ser = s54.ser(I, lnG)
    pulse = s54.response(I, lnG, H, Td=T, sig=SIG, bin10=False)
    amp = d_mm / 4.0 * np.exp(lnG - LNG0)                     # N_prim x G, relative to 4 mm / 150 um
    return dict(lnG=lnG, I=I, T=T, arr=arr, ser=ser, pulse=pulse, amp=amp)


def feats(y):
    t = TF + T0
    k = int(np.argmax(y)); y = y / y[k]
    t20 = np.interp(0.2, y[:k + 1], t[:k + 1]); t30 = np.interp(0.3, y[:k + 1], t[:k + 1])
    t50 = np.interp(0.5, y[:k + 1], t[:k + 1]); e50 = np.interp(0.5, y[k:][::-1], t[k:][::-1])
    return dict(t20=t20, rise=t[k] - t30, fwhm=e50 - t50, tpk=t[k])


NUM = []
# ------------------------------------------------------------------ figure 1: the building blocks
DG = [(3.4, '#257de0'), (4.0, '#5c5c5c'), (6.4, '#e50019')]
AG = [(135, '#e50019'), (150, '#5c5c5c'), (165, '#257de0')]
fig, ax = plt.subplots(2, 3, figsize=(19.5, 9.6))
t = TF + T0
for d, c in DG:
    p = parts(d, 150)
    ax[0, 0].plot(TF, p['arr'] / p['arr'].max() * d / 4.0, color=c, lw=2.4, label=f'{d} mm: T_d {p["T"]:.0f} ns, primaries x{d / 4:.2f}')
    ax[0, 2].plot(t, p['pulse'] / parts(4.0, 150)['pulse'].max() * p['amp'], color=c, lw=2.4, label=f'drift gap {d} mm')
for g, c in AG:
    p = parts(4.0, g)
    s = p['ser'].copy(); fe = s[0]; s[0] = 0
    ax[0, 1].plot(TF, s / s[1:].max(), color=c, lw=2.4,
                  label=f'{g} um: ions cross in {p["I"]:.0f} ns, gain x{np.exp(p["lnG"] - LNG0):.2f}')
    ax[1, 2].plot(t, p['pulse'] / parts(4.0, 150)['pulse'].max() * p['amp'], color=c, lw=2.4, label=f'amplification gap {g} um')
ax[1, 0].plot(TF, H, color='#3e4a83', lw=2.4, label='DREAM shaper, peaking 167 ns\n(fitted on det2 mean pulse)')
p4 = parts(4.0, 150)
y1 = s54.fconv(p4['arr'], s54.ser(p4['I'], p4['lnG']))
ax[1, 1].plot(TF, p4['arr'] / p4['arr'].max(), color='#9a9a9a', lw=1.8, label='1. electrons reach the mesh')
ax[1, 1].plot(TF, y1 / y1.max(), color='#f47230', lw=1.8, label='2. x avalanche ions = pad current')
ax[1, 1].plot(TF, p4['pulse'] / p4['pulse'].max(), color='#3e4a83', lw=2.6, label='3. x shaper = DREAM pulse')
ax[0, 0].set(xlim=(-20, 400), ylim=(0, 1.9), title='A  Drift gap: when the electrons arrive', xlabel='time after the muon [ns]',
             ylabel='electrons per ns (relative)')
ax[0, 1].set(xlim=(-10, 260), ylim=(0, 1.15), title='B  Amplification gap: ion current of one avalanche',
             xlabel='time after the avalanche [ns]', ylabel='pad current (relative)')
ax[1, 0].set(xlim=(0, 1000), title='C  Electronics: shaper response to a spike', xlabel='time [ns]', ylabel='relative')
ax[1, 1].set(xlim=(0, 1000), title='D  Convolution: A x B x C (4 mm, 150 um)', xlabel='time after the muon [ns]', ylabel='relative')
ax[0, 2].set(xlim=(150, 1300), title='E  Result, drift gap changed', xlabel='time after trigger [ns]', ylabel='amplitude (4 mm = 1)')
ax[1, 2].set(xlim=(150, 1300), title='F  Result, amplification gap changed', xlabel='time after trigger [ns]', ylabel='amplitude (150 um = 1)')
for a in ax.flat:
    a.grid(color=GRID); a.legend(frameon=False, fontsize=11.5, loc='upper right')
fig.tight_layout(); fig.savefig(f'{OUT}/pulse_model_steps.png', dpi=150); plt.close(fig)

for d in (3.4, 4.0, 4.4, 6.4):
    p = parts(d, 150); f = feats(p['pulse'])
    NUM.append(f'drift gap {d} mm: T_d {p["T"]:.0f} ns, amp x{p["amp"]:.2f}, t20 {f["t20"]:.0f}, rise {f["rise"]:.0f}, fwhm {f["fwhm"]:.0f}, peak {f["tpk"]:.0f}')
for g in (130, 140, 150, 160, 170):
    p = parts(4.0, g); f = feats(p['pulse'])
    NUM.append(f'amp gap {g} um: I {p["I"]:.0f} ns, ln G {p["lnG"]:.2f}, amp x{p["amp"]:.2f}, t20 {f["t20"]:.0f}, rise {f["rise"]:.0f}, fwhm {f["fwhm"]:.0f}, peak {f["tpk"]:.0f}')

# ------------------------------------------------------------------ figure 2: predicted vs measured changes
# measured (make_figs_pulses.py, medians, high minus low class)
MEAS = {'drift gap: det2 ridge vs nominal (x1.59)': dict(t20=22, rise=10, fwhm=9, amp=1402 / 1107),
        'amp. gap: det1 high vs low gain (d ln G 0.72)': dict(t20=-5, rise=-6, fwhm=-6, amp=909 / 483),
        'amp. gap: det2 high vs low gain (d ln G 0.70)': dict(t20=-1, rise=-3, fwhm=-4, amp=1225 / 785),
        'det5 high vs low gain (d ln G 0.34)': dict(t20=7, rise=3, fwhm=3, amp=464 / 367)}
fd = feats(parts(4.4 * 1.59, 150)['pulse']); f0 = feats(parts(4.4, 150)['pulse'])
dg = 0.72 / -DLNG
fa = feats(parts(4.0, 150 - dg / 2)['pulse']); fb = feats(parts(4.0, 150 + dg / 2)['pulse'])
dg2 = 0.70 / -DLNG
fa2 = feats(parts(4.0, 150 - dg2 / 2)['pulse']); fb2 = feats(parts(4.0, 150 + dg2 / 2)['pulse'])
dg5 = 0.34 / -DLNG
fa5 = feats(parts(6.5, 150 - dg5 / 2)['pulse']); fb5 = feats(parts(6.5, 150 + dg5 / 2)['pulse'])
PRED = {k: v for k, v in zip(MEAS, [{q: fd[q] - f0[q] for q in ('t20', 'rise', 'fwhm')},
                                    {q: fa[q] - fb[q] for q in ('t20', 'rise', 'fwhm')},
                                    {q: fa2[q] - fb2[q] for q in ('t20', 'rise', 'fwhm')},
                                    {q: fa5[q] - fb5[q] for q in ('t20', 'rise', 'fwhm')}])}
NUM.append(f'amp gap step for d ln G 0.72 / 0.70 / 0.34: {dg:.0f} / {dg2:.0f} / {dg5:.0f} um (if all of it were amplification gap)')
fig, ax = plt.subplots(1, 3, figsize=(19.5, 5.6), sharey=False)
labs = list(MEAS)
cols = ['#e50019', '#257de0', '#3e4a83', '#2e8b3e']
for j, q in enumerate(('t20', 'rise', 'fwhm')):
    for i, k in enumerate(labs):
        ax[j].bar(i - 0.18, MEAS[k][q], 0.36, color=cols[i], label='measured' if i == 0 else None)
        ax[j].bar(i + 0.18, PRED[k][q], 0.36, color='white', edgecolor=cols[i], hatch='//', lw=1.5,
                  label='model, all gap' if i == 0 else None)
        NUM.append(f'{k} | {q}: measured {MEAS[k][q]:+.0f}, model {PRED[k][q]:+.1f} ns')
    ax[j].axhline(0, color='#5c5c5c', lw=1)
    ax[j].set(xticks=range(4), xticklabels=['det2\ndrift gap', 'det1\ngain', 'det2\ngain', 'det5\ngain'],
              title={'t20': 'arrival (20 % of peak)', 'rise': 'rise (30 % to peak)', 'fwhm': 'width (FWHM)'}[q],
              ylabel='change [ns]' if j == 0 else None)
    ax[j].grid(color=GRID, axis='y'); ax[j].set_axisbelow(True)
ax[0].legend(frameon=False, fontsize=12, loc='upper right')
fig.tight_layout(); fig.savefig(f'{OUT}/pulse_model_vs_data.png', dpi=150); plt.close(fig)

with open(f'{OUT}/pulse_model_numbers.txt', 'w') as fh:
    fh.write('\n'.join(NUM) + '\n')
print('\n'.join(NUM))
