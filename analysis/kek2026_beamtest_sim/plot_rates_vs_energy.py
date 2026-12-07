#!/usr/bin/env python3
"""Per-energy figure of the beamtest campaign: trigger fraction and Run 16240-style hit rates (f applied, f = 1 for reference).
Usage: plot_rates_vs_energy.py CAMPAIGN [ANALYSIS_SUBDIR=analysis]  (reads run16240_style_rates.csv/.log there, writes rates_vs_energy.png)"""
import csv, glob, json, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

import re
C = Path(sys.argv[1]); A = C / (sys.argv[2] if len(sys.argv) > 2 else 'analysis')
FV = dict((int(m), float(v)) for m, v in re.findall(r'(\d+): np\.float64\(([\d.]+)\)', open(A / 'run16240_style_rates.log').readline()))
assert set(FV) == {3, 13, 5, 7}, FV
rows = list(csv.DictReader(open(A / 'run16240_style_rates.csv')))
E = sorted({float(r['energy_gev']) for r in rows})
get = lambda tag, k: np.array([float(next(r[k] for r in rows if float(r['energy_gev']) == e and r['f'] == tag)) for e in E])
n = np.array([float(next(r['events'] for r in rows if float(r['energy_gev']) == e)) for e in E])
trig = []
for e in E:
    g = t = 0
    for f in glob.glob(str(C / f'E{e:g}GeV/*/VALIDATION.json')):
        r = json.load(open(f))
        if r['status'] == 'PASS': g += r['generated']; t += r['T1T2']
    trig.append((t, g))
trig = np.array(trig, float)

INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 10})
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
err = lambda p, n: 100 * np.sqrt(p / 100 * (1 - p / 100) / n)

a = ax[0, 0]
p = 100 * trig[:, 0] / trig[:, 1]
a.errorbar(E, p, err(p, trig[:, 1]), color='#257de0', marker='o', ms=6, lw=2, capsize=0)
a.set_title('Trigger fraction\nT1·T2 coincidences / generated e⁻', loc='left', color=INK)
a.set_ylabel('%'); a.set_ylim(0, 100)

def rates(a, keys, cols, title, ylim, dy=None, legloc='lower left'):
    dy = dy or {}
    for k, c in zip(keys, cols):
        y = get('f_fit', k); y1 = get('f1', k)
        a.errorbar(E, y, err(y, n), color=c, marker='o', ms=6, lw=2, capsize=0, label=NAME.get(k, k))
        a.plot(E, y1, color=c, ls='--', lw=1.2, alpha=.7)
        a.annotate(f'{NAME.get(k, k)}  {y.mean():.1f}%', (E[-1], y[-1]), xytext=(8, dy.get(k, 0)), textcoords='offset points', va='center', color=INK, fontsize=9)
    a.set_title(title, loc='left', color=INK); a.set_ylabel('% of triggered events'); a.set_ylim(*ylim)
    a.plot([], [], color=INK2, lw=2, marker='o', label='f applied (Run 16240)'); a.plot([], [], color=INK2, ls='--', lw=1.2, label='f = 1')
    a.legend(fontsize=8, frameon=False, loc=legloc, ncol=2)

PL = ['H1X', 'H1Y', 'H2X', 'H2Y']
NAME = {'H1': 'H1 XY', 'H2': 'H2 XY', 'all_four': 'all four'}
rates(ax[0, 1], PL, ['#257de0', '#f47230', '#00b894', '#f2a600'],
      f'Plane hit rate   f: H1X=MID13 {FV[13]:g}, H1Y=MID3 {FV[3]:g}\n                         H2X=MID7 {FV[7]:g}, H2Y=MID5 {FV[5]:g}', (50, 102), dy={'H1X': 7, 'H1Y': -7})
rates(ax[1, 0], ['H1', 'H2', 'all_four'], ['#ee7fac', '#008a17', '#6a4ce2'], 'Coincidences\nH1 XY = H1X·H1Y,  H2 XY = H2X·H2Y,  all four planes', (40, 102), dy={'H2': 7, 'all_four': -7}, legloc='center left')

a = ax[1, 1]
w = 0.18; x = np.arange(len(E))
for j, (pl, cg, cl) in enumerate((('H2X', '#9dc8f7', '#00b894'), ('H2Y', '#9dc8f7', '#f2a600'))):
    gap, light = get('f_fit', f'{pl}_miss_gap'), get('f_fit', f'{pl}_miss_light')
    xx = x + (j - .5) * (w + .04)
    a.bar(xx, gap, w, color=cg, edgecolor='white', lw=1, label='no fibre core crossed (gap)' if j == 0 else None)
    a.bar(xx, light, w, bottom=gap, color=cl, edgecolor='white', lw=1, label=f'{pl}: core crossed, below threshold')
a.set_xticks(x); a.set_xticklabels([f'{e:g}' for e in E])
a.set_title('Why H2 planes miss (f applied)\nleft bar H2X, right bar H2Y', loc='left', color=INK)
a.set_ylabel('% of triggered events'); a.legend(fontsize=8, frameon=False, loc='upper right'); a.set_ylim(0, 48)
for a in ax.ravel():
    a.grid(axis='y', color=GRID, lw=.8); a.set_axisbelow(True); a.set_xlabel('beam energy [GeV]')
for a in (ax[0, 0], ax[0, 1], ax[1, 0]):
    a.set_xlim(0.3, 7.2)
fig.suptitle('KEK 2026 beamtest simulation  ·  e⁻ beam, Run 16240 hodoscope, 10 000 triggers / energy, G4_Galactic', x=0.01, ha='left', color=INK)
fig.tight_layout(); fig.savefig(A / 'rates_vs_energy.png', dpi=130)
print(A / 'rates_vs_energy.png')
