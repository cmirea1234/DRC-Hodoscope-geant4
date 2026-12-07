"""Overlay Gaussian-beam vs measured-WC-profile beamtest campaigns (Run 16240 f method)."""
import sys, json, glob
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parents[2]/'runs'
SUB = sys.argv[1] if len(sys.argv) > 1 else 'analysis'   # analysis subdir, e.g. analysis_frefit_shift20
CAMP = {'Gaussian beam': 'beamtest_kek2026_e10k_galactic_20261203', 'WC profile': 'beamtest_kek2026_e10k_wcprofile_20261204'}
STY = {'Gaussian beam': dict(color='#257de0', marker='o'), 'WC profile': dict(color='#f47230', marker='s', ls='--')}
def trig(c):
    d = {}
    for v in glob.glob(str(R/c/'*/*/VALIDATION.json')):
        j = json.load(open(v))
        if j.get('status') != 'PASS': continue
        e = float(json.load(open(v.replace('VALIDATION', 'STATUS')))['energy_gev'])
        g, t = d.get(e, (0, 0)); d[e] = (g+j['generated'], t+j['T1T2'])
    E = sorted(d); return np.array(E), np.array([100*d[e][1]/d[e][0] for e in E])
fig, ax = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
for lab, c in CAMP.items():
    s = STY[lab]; a = np.genfromtxt(R/c/SUB/'position_and_f_band.csv', delimiter=',', names=True); E = a['energy_gev']
    Et, tf = trig(c); ax[0, 0].plot(Et, tf, label=lab, **s)
    ax[0, 1].fill_between(E, a['all_four_f_lo'], a['all_four_f_hi'], color=s['color'], alpha=.15, lw=0)
    ax[0, 1].plot(E, a['all_four_f_fit'], label=f'{lab}: all four', **s)
    for k, m in [('H2X', s['marker']), ('H2Y', s['marker'])]:
        ax[1, 0].plot(E, a[f'{k}_f_fit'], color=s['color'], marker=m, ls=s.get('ls', '-'), mfc='none' if k == 'H2Y' else s['color'], label=f'{lab}: {k}')
    for k, mfc in [('H1X', s['color']), ('H2X', 'none')]:
        ax[1, 1].plot(E, a[f'{k}_res_sigma_mm'], color=s['color'], marker=s['marker'], ls=s.get('ls', '-'), mfc=mfc, label=f'{lab}: {k}')
for x, t, y in [(ax[0, 0], 'Trigger fraction (T1·T2 / generated)', '%'), (ax[0, 1], 'All-four-plane rate (f fit, band = f 16–84%)', '%'),
                (ax[1, 0], 'H2 plane rates (f fit)', '%'), (ax[1, 1], 'Position residual σ (MAD)', 'mm')]:
    x.set_title(t, loc='left'); x.set_ylabel(y); x.set_xlabel('Beam energy [GeV]'); x.grid(alpha=.25); x.legend(fontsize=8, frameon=False, loc='center left' if x is ax[1, 0] else 'best', **({'bbox_to_anchor': (0, 0.62 if SUB != 'analysis' else 0.5)} if x is ax[1, 0] else {}))
lo, hi = ax[0, 1].get_ylim(); mid = 0.5 * (lo + hi); ax[0, 1].set_ylim(mid - 10, mid + 10); ax[1, 0].set_ylim(55, 90)
out = R/CAMP['WC profile']/SUB/'compare_wc_vs_gauss.png'; fig.savefig(out, dpi=130); print(out)
