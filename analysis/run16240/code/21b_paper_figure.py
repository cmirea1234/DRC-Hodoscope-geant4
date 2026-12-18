"""Step 21b. Paper figure of the f scan: H1, H2, four planes (per trigger) and H2|H1, with data 68% bands and the
amplitude-based f ranges (step 17). Output: results/21_f_scan_and_efficiency/f_scan_paper.{png,pdf}"""
import csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from config import F_SUMMARY, RESULTS
D = RESULTS / '21_f_scan_and_efficiency'
s = json.loads((D / 'summary.json').read_text()); d = s['data_rates_pct_with_68']
fs = json.loads(F_SUMMARY.read_text())['f_per_plane']
rows = list(csv.DictReader(open(D / 'f_scan_rates.csv'))); f = np.array([float(r['f']) for r in rows])
col = dict(H1='#1f5fa8', H2='#c8501e', four='#2e8b57', H2_given_H1='#c8501e')
plt.rcParams.update({'font.size': 11, 'pdf.fonttype': 42})
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
amp = dict(H1=(min(fs['MID3']['boot_16_84'][0], fs['MID13']['boot_16_84'][0]), max(fs['MID3']['boot_16_84'][1], fs['MID13']['boot_16_84'][1])),
           H2=(min(fs['MID5']['boot_16_84'][0], fs['MID7']['boot_16_84'][0]), max(fs['MID5']['boot_16_84'][1], fs['MID7']['boot_16_84'][1])))
for ax, keys, ylab, tag in ((axs[0], ('H1', 'H2', 'four'), 'Coincidence fraction [%]', '(a)'),
                            (axs[1], ('H2_given_H1',), 'Conditional fraction [%]', '(b)')):
    for k in ('H1', 'H2'):
        ax.axvspan(*amp[k], color=col[k], alpha=0.10, lw=0)
    for k in keys:
        lab = {'H1': 'H1 (X–Y)', 'H2': 'H2 (X–Y)', 'four': 'All four planes', 'H2_given_H1': 'H2 | H1'}[k]
        ax.plot(f, [float(r[f'sim_{k}']) for r in rows], '-', color=col[k], lw=2, label=lab)
        ax.axhspan(d[k][1], d[k][2], color=col[k], alpha=0.25, lw=0)
        ax.axhline(d[k][0], color=col[k], ls='--', lw=1.2)
    ax.set_xlim(0, 1.0); ax.set_ylim(0, None); ax.set_xlabel('Effective light-yield factor $f$'); ax.set_ylabel(ylab)
    ax.text(0.02, 0.96, tag, transform=ax.transAxes, va='top', fontweight='bold')
    ax.plot([], [], 'k-', lw=2, label='Simulation'); ax.plot([], [], 'k--', lw=1.2, label='Data (band: 68%)')
    ax.legend(fontsize=8.5, frameon=False, **(dict(loc='upper left', bbox_to_anchor=(0.0, 0.90)) if tag == '(a)' else dict(loc='lower right')))
for ax in axs:
    yl = ax.get_ylim()[1]
    ax.text(np.mean(amp['H1']), yl * 0.97, 'H1 $f$\n(amplitude)', ha='center', va='top', fontsize=8, color=col['H1'])
    ax.text(np.mean(amp['H2']), yl * 0.97, 'H2 $f$\n(amplitude)', ha='center', va='top', fontsize=8, color=col['H2'])
fig.tight_layout()
for e in ('png', 'pdf'):
    fig.savefig(D / f'f_scan_paper.{e}', dpi=300, bbox_inches='tight', pad_inches=0.02)
print(amp)
