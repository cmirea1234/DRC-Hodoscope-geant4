#!/usr/bin/env python3
"""Figure for position_and_f_band.py output. Usage: plot_position_and_f_band.py CAMPAIGN/analysis"""
import csv, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

A = Path(sys.argv[1])
r = list(csv.DictReader(open(A / 'position_and_f_band.csv')))
E = np.array([float(x['energy_gev']) for x in r]); col = lambda k: np.array([float(x[k]) for x in r])
res = np.load(A / 'residuals.npz')
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 10})
PC = {'H1X': '#257de0', 'H1Y': '#f47230', 'H2X': '#00b894', 'H2Y': '#f2a600'}
fig, ax = plt.subplots(2, 2, figsize=(13, 9))

a = ax[0, 0]
for k, c in PC.items():
    y = col(f'{k}_res_sigma_mm'); a.plot(E, y, color=c, marker='o', ms=6, lw=2, label=k)
    a.annotate(f'{k} {y[-1]:.2f}', (E[-1], y[-1]), xytext=(8, {'H1X': -6, 'H1Y': 6, 'H2X': -7, 'H2Y': 3}[k]), textcoords='offset points', va='center', fontsize=9, color=INK)
for ax_, c, ls in (('x', '#6a4ce2', '--'), ('y', '#ee7fac', '--')):
    y = col(f'H1mH2_{ax_}_sigma_mm'); a.plot(E, y, color=c, ls=ls, marker='s', ms=5, lw=1.5, label=f'H1−H2 {ax_}')
    a.annotate(f'H1−H2 {ax_} {y[-1]:.2f}', (E[-1], y[-1]), xytext=(8, {'x': -8, 'y': 14}[ax_]), textcoords='offset points', va='center', fontsize=9, color=INK)
for v, t in ((1 / np.sqrt(12), 'pitch 1 mm / √12'), (0.5 / np.sqrt(12), '0.5 mm / √12')):
    a.axhline(v, color=INK2, lw=.8, ls=':'); a.text(0.35, v + .006, t, fontsize=8, color=INK2)
a.set_ylim(0, 0.6); a.set_xlim(0.3, 7.4); a.set_ylabel('residual σ (1.4826·MAD) [mm]')
a.set_title('Position residual vs true beam position (f applied)\nand H1 − H2 difference (measurable in the beam test)', loc='left', color=INK)
a.legend(fontsize=8, frameon=False, loc='lower left', ncol=3)

a = ax[0, 1]
bins = np.arange(-3, 3.01, 0.1)
for k, c in PC.items():
    for e, ls in (('0.5', '--'), ('5.8', '-')):
        v = res[f'{e}|{k}']; a.hist(v, bins, histtype='step', color=c, ls=ls, lw=1.5, density=True, label=f'{k} {e} GeV')
a.set_yscale('log'); a.set_xlabel('reconstructed − true [mm]'); a.set_ylabel('density')
a.set_title('Residual distributions  (solid 5.8 GeV, dashed 0.5 GeV)', loc='left', color=INK); a.legend(fontsize=7, frameon=False, ncol=2)

a = ax[1, 0]
for k, c in PC.items():
    a.plot(E, col(f'{k}_cluster_mean'), color=c, marker='o', ms=6, lw=2, label=f'{k}  ({100 * col(f"{k}_cluster_ge3").mean():.1f}% ≥ 3 ch)')
a.set_ylim(0.9, 2.2); a.set_xlim(0.3, 6.2); a.set_ylabel('mean hit channels per plane (hit planes)')
a.set_title('Cluster size  (H1: 2 staggered rows → ~2 ch,  H2: single row → ~1 ch)', loc='left', color=INK); a.legend(fontsize=8, frameon=False)

a = ax[1, 1]
for k, c in (('H1X', PC['H1X']), ('H1Y', PC['H1Y']), ('H2Y', PC['H2Y']), ('H2X', PC['H2X']), ('all_four', '#6a4ce2')):
    lo, mid, hi = col(f'{k}_f_lo'), col(f'{k}_f_fit'), col(f'{k}_f_hi')
    a.fill_between(E, lo, hi, color=c, alpha=.25, lw=0); a.plot(E, mid, color=c, lw=2, marker='o', ms=5)
    name = 'all four' if k == 'all_four' else k
    a.annotate(f'{name} {mid.mean():.1f} (+{(hi - mid).mean():.1f}/−{(mid - lo).mean():.1f})', (E[-1], mid[-1]), xytext=(8, {'H1X': 6, 'H1Y': -6}.get(k, 0)), textcoords='offset points', va='center', fontsize=9, color=INK)
a.set_ylim(40, 102); a.set_xlim(0.3, 8.6); a.set_ylabel('% of triggered events')
a.set_title('Hit rates with f uncertainty  (band: Run 16240 bootstrap 16–84 %)', loc='left', color=INK)
for a in ax.ravel():
    a.grid(axis='y', color=GRID, lw=.8); a.set_axisbelow(True)
for a in (ax[0, 0], ax[1, 0], ax[1, 1]): a.set_xlabel('beam energy [GeV]')
fig.suptitle('KEK 2026 beamtest simulation · position resolution and f uncertainty (Run 16240 signal treatment)', x=0.01, ha='left', color=INK)
fig.tight_layout(); fig.savefig(A / 'position_and_f_band.png', dpi=130); print(A / 'position_and_f_band.png')
