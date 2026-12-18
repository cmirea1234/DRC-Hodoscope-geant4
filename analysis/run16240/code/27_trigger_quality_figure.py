"""Step 27. Paper figure: triggers without a muon (style of steps 23-24).

(a) CH1 vs CH5 peak amplitude (linear axes, values beyond the range drawn at the edge) of all 1,599 hardware triggers, coloured by the hodoscope response (final criterion):
    no hit in any of the four planes / at least one plane. Dashed lines: offline PMT selection (peak > 60 ADC).
(b) fraction of triggers with no hodoscope hit vs CH1 peak amplitude: CH1 <= 60 ADC (rejected, CH5 > 60 ADC) and the
    selected triggers in CH1 bins; dashed line: simulation (f from amplitudes, step 19).
Output: results/27_trigger_quality_figure/trigger_quality.{pdf,png}, summary.json
"""
import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from config import RESULTS, TRIGGER_CSV
from simdata import calibration, load_data

OUT = RESULTS / '27_trigger_quality_figure'
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.size': 12, 'axes.labelsize': 12, 'legend.fontsize': 10.5, 'xtick.labelsize': 10.5, 'ytick.labelsize': 10.5,
                     'axes.titlesize': 12, 'axes.linewidth': 1.0, 'xtick.major.width': 1.0, 'ytick.major.width': 1.0, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'pdf.fonttype': 42})
T, USE, _ = calibration()
QS, pmt, R, noise = load_data(USE)
r = list(csv.DictReader(open(TRIGGER_CSV)))
f = lambda x: float(x) if x else np.nan
p1 = np.array([f(x['CH1_peak_adc']) for x in r]); p5 = np.array([f(x['CH5_peak_adc']) for x in r])
none = ~((QS > T[None]) & USE[None]).any(2).any(1)
SIM_NONE = json.loads((RESULTS / '19_trigger_acceptance/summary.json').read_text())['sim_totals_pct_no_timing']['none']


def wilson(k, n, z=1.0):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; w = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - w), 100 * (c + w)


fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
ax = axs[0]
x, y = np.clip(p1, -20, 880), np.clip(p5, 0, 710)
ax.scatter(x[~none], y[~none], s=6, c='#1f5fa8', alpha=.6, lw=0, label='Hodoscope hit', rasterized=True)
ax.scatter(x[none], y[none], s=6, c='#c8501e', alpha=.6, lw=0, label='No hodoscope hit', rasterized=True)
ax.axvline(60, color='k', ls='--', lw=1.1); ax.axhline(60, color='k', ls='--', lw=1.1)
ax.set_xlim(-30, 900); ax.set_ylim(0, 720)
ax.set_xlabel('Trigger PMT CH1 peak [ADC]'); ax.set_ylabel('Trigger PMT CH5 peak [ADC]')
ax.set_title('(a)', loc='left', fontweight='bold')
ax.legend(loc='upper right', markerscale=2.5, handletextpad=0.2)

ax = axs[1]
bins = [('≤ 60\n(rejected)', (~pmt) & ~(p1 > 60) & (p5 > 60))] + \
       [(lab, pmt & (p1 > lo) & (p1 <= hi)) for lab, lo, hi in (('60–120', 60, 120), ('120–200', 120, 200), ('200–300', 200, 300), ('> 300', 300, np.inf))]
rows = []
for j, (lab, m) in enumerate(bins):
    p, lo, hi = wilson(none[m].sum(), m.sum())
    ax.bar(j, p, 0.65, color='#9a9a9a' if j == 0 else '#202020')
    ax.errorbar(j, p, [[p - lo], [hi - p]], color='k', lw=1.1, capsize=3)
    ax.text(j, hi + 2, f'n = {m.sum():,}', ha='center', va='bottom', fontsize=9.5)
    rows.append(dict(bin=lab.replace('\n', ' '), n=int(m.sum()), no_hit_pct=round(p, 1), wilson68=[round(lo, 1), round(hi, 1)]))
ax.axhline(SIM_NONE, color='#c8501e', ls='--', lw=1.6, label=f'Simulation ({SIM_NONE:.1f}%)')
ax.legend(loc='upper right')
ax.set_xticks(range(len(bins))); ax.set_xticklabels([b for b, _ in bins], fontsize=9.5)
ax.set_xlabel('Trigger PMT CH1 peak [ADC]'); ax.set_ylabel('No hodoscope hit [%]'); ax.set_ylim(0, 112)
ax.set_title('(b)', loc='left', fontweight='bold')
fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(OUT / f'trigger_quality.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.02)
plt.close(fig)
summary = dict(hardware_triggers=len(r), selected=int(pmt.sum()), sim_no_hit_pct=SIM_NONE, bins=rows,
               no_hit_all=dict(hit=int((~none).sum()), none=int(none.sum())))
(OUT / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
print(json.dumps(summary, indent=1))
