"""Effect of refitting f on the final Run 16240 geometry (step 67), and fibre start 20 vs 25 mm each with its own f.

Series: 20 mm with the old step-17 f (fitted on the 2026-11-13 geometry), 20 mm with the step-67 shift20 f,
25 mm with the step-67 shift25 f. Trigger fraction does not depend on f and is not repeated here.
Output: runs/beamtest_kek2026_e10k_shift25_20261204/analysis_frefit_shift25/compare_frefit.png
"""
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

R = Path(__file__).resolve().parents[2] / 'runs'
G20, G25 = 'beamtest_kek2026_e10k_galactic_20261203', 'beamtest_kek2026_e10k_shift25_20261204'
SERIES = [('20 mm, old f (step 17)', R / G20 / 'analysis', dict(color='#8a8a8a', marker='^', ls=':')),
          ('20 mm, refit f', R / G20 / 'analysis_frefit_shift20', dict(color='#257de0', marker='o', ls='-')),
          ('25 mm, refit f', R / G25 / 'analysis_frefit_shift25', dict(color='#f47230', marker='s', ls='--'))]

fig, ax = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
for lab, d, s in SERIES:
    a = np.genfromtxt(d / 'position_and_f_band.csv', delimiter=',', names=True, deletechars=''); E = a['energy_gev']
    ax[0, 0].fill_between(E, a['all_four_f_lo'], a['all_four_f_hi'], color=s['color'], alpha=.13, lw=0)
    ax[0, 0].plot(E, a['all_four_f_fit'], label=lab, **s)
    for k, p in [('H2X', ax[1, 0]), ('H2Y', ax[1, 0]), ('H1X', ax[0, 1]), ('H1Y', ax[0, 1])]:
        p.plot(E, a[f'{k}_f_fit'], color=s['color'], marker=s['marker'], ls=s['ls'], mfc='none' if k.endswith('Y') else s['color'], label=f'{lab}: {k}')
    for k, mfc in [('H1X', s['color']), ('H2X', 'none')]:
        ax[1, 1].plot(E, a[f'{k}_res_sigma_mm'], color=s['color'], marker=s['marker'], ls=s['ls'], mfc=mfc, label=f'{lab}: {k}')
for x, t, y in [(ax[0, 0], 'All-four-plane rate (band = f 16–84%)', '%'), (ax[0, 1], 'H1 plane rates', '%'),
                (ax[1, 0], 'H2 plane rates', '%'), (ax[1, 1], 'Position residual σ (MAD)', 'mm')]:
    x.set_title(t, loc='left'); x.set_ylabel(y); x.set_xlabel('Beam energy [GeV]'); x.grid(alpha=.25)
    x.legend(fontsize=7.5, frameon=False, loc='center left' if x is ax[1, 0] else 'best', ncol=1)
out = R / G25 / 'analysis_frefit_shift25' / 'compare_frefit.png'; fig.savefig(out, dpi=130); print(out)
